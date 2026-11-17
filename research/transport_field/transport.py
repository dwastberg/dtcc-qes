"""Prototype A: a transported speed scale q ("available speed") on a solved dtcc-qes field.

Research prototype; nothing in src/ uses it. The model and every constant are stated here,
with their source, BEFORE any comparison with measurements (see PREDECLARED below).

Equation (steady, per unit mass; q in m/s is the speed scale of the neighbourhood-mean flow):

    a . grad(q) = div(nu_t grad(q)) - 1/2 C_D a_f |q| q - wall friction

  a      advecting velocity: the solved dtcc-qes velocity U* times the correction c (below),
         so the transport runs through the model's own final field (fixed point by Picard).
  nu_t   Prandtl mixing length: nu_t = l^2 |grad q|, l = min(kappa d, l_free(z)); d is the
         distance to the nearest surface (ground, roof or wall) and l_free(z) = u*_w / |dU_in/dz|
         is the mixing length the approach profile implies for a constant-stress layer with its
         own wall stress u*_w^2. The approach flow is then an equilibrium solution of the empty
         domain, with no source term. For a log profile l_free = kappa z.
  a_f    frontal area density [1/m] of the resolved buildings for this wind direction,
         placed at the leeward faces (head is lost in the separated wake, not at the
         stagnation face) and spread by a horizontal Gaussian of width `kernel`,
         per unit fluid volume.
  wall   log-law friction on the ground and on roofs (first cell).
  top    the constant stress u*_w^2 enters through the top face.

There is no interior source: 0 <= q <= max(U_in) holds (discrete maximum principle).

Turbulence (Params.turbulence, the default): a second transported scalar, the turbulent kinetic
energy k, with the standard one-equation (k-l) closure and no adjusted constant:

    a . grad(k) = div(nu_t grad(k)) + nu_t |grad q|^2 + 1/2 C_D a_f |q|^3 - C_mu^(3/4) k^(3/2) / l
    nu_t = C_mu^(1/4) l sqrt(k),   C_mu = 0.09

The mean-flow energy removed by form drag becomes turbulence (wake production), which raises
nu_t and with it the vertical supply of momentum into the canopy. The inflow value
k_in = u*_w^2 / sqrt(C_mu) makes the approach flow an equilibrium of both equations.
The scalar speed an omnidirectional anemometer reads is sqrt(|U|^2 + 2k).

Boundary values: q = U_in(z) wherever the advecting flow enters; zero gradient where it leaves
and at walls.

Coupling to the solved field ("mean matching"): with r = |U*| / U_in(z) and rbar its
neighbourhood mean (same Gaussian), the correction is c = (q / U_in(z)) / rbar and the final
speed is |U*| c. The momentum budget sets the neighbourhood mean; dtcc-qes keeps the pattern.
"""
from dataclasses import dataclass, replace
from time import perf_counter

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse.linalg import LinearOperator, bicgstab, spsolve_triangular

KAPPA = 0.4
C_MU = 0.09


@dataclass(frozen=True)
class Params:
    # PREDECLARED central values (set before the first comparison with measurements):
    # C_D = 2.0: sectional drag coefficient of building arrays referenced to the local mean
    #   canopy speed (Coceal & Belcher 2004, from Cheng & Castro 2002; Santiago & Martilli 2010
    #   give 1.85 for plan densities above 0.29). Range to report: 1.2 (ESDU cube, Macdonald
    #   2000, approach-speed reference) to 3.0.
    # kernel = 10 m: the near-wake scale of ordinary buildings, about min(H, W). Range 5-20 m.
    # mixing = 1.0: l = kappa d with no extra factor. Range 0.5-2.
    drag_coefficient: float | None = None
    kernel: float = 10.0
    mixing: float = 1.0
    turbulence: bool = True
    # Approach-flow stress u*^2 (sets the free mixing length, the top stress, the inflow k and the wall friction):
    # "tail": the wall law at the first layer with the profile's lower-tail roughness (the prototype's first form);
    # "fit":  the friction velocity of a log fit to the whole approach profile (dtcc_qes.profiles.friction_velocity,
    #         the value dtcc-qes uses for its inflow turbulence), with the ground/roof friction coefficient that
    #         returns that stress for the approach flow at the first layer.
    stress: str = "tail"
    # Drag form. "local": 1/2 C_D a_f |q| q with the local speed (canopy-model form, C_D = 2.0 above).
    # "approach": each windward face element removes 1/2 C_D q_w^2 per unit area, q_w being the speed
    #   scale at that face (the approach flow of that building); the deficit is released behind the
    #   leeward face on the same wind ray. C_D is then the bluff-body value referenced to the approach
    #   speed: 1.2 (surface-mounted cube; Macdonald, Griffiths & Hall 1998, Atmos. Environ. 32), range 1.0-1.4. `drag_coefficient` None picks
    #   the value that belongs to the form.
    drag_model: str = "local"
    coarsen: int = 2  # the transport grid is this many solved cells wide (q is a neighbourhood-scale field)
    picard: int = 10
    relax: float = 0.5
    self_consistent: bool = True
    clip: tuple = (0.1, 4.0)
    tolerance: float = 2e-3
    verbose: bool = False


class Geometry:
    """Direction-dependent static fields of one solved run."""

    def __init__(self, data, params: Params):
        self.fluid = ~np.asarray(data["solid"], dtype=bool)
        self.velocity = np.asarray(data["velocity"], dtype=np.float64)
        self.velocity[~self.fluid] = 0.0
        self.dx = float(data["resolution"])
        self.zf = np.asarray(data["z_faces"], dtype=np.float64)
        self.zc = np.asarray(data["z"], dtype=np.float64)
        self.dz = np.diff(self.zf)
        self.x, self.y = np.asarray(data["x"]), np.asarray(data["y"])
        inflow = np.asarray(data["inflow"], dtype=np.float64)
        self.inflow = np.hypot(inflow[:, 0], inflow[:, 1])
        top = inflow[-1] / np.hypot(*inflow[-1])
        self.wind = top  # unit vector of the flow direction
        self.z0 = float(data["roughness_length"])
        self.friction_velocity = float(data.get("friction_velocity", np.nan))
        self.reference_speed = float(data["reference_speed"])
        nz, ny, nx = self.fluid.shape
        solid = ~self.fluid
        # Distance to the nearest surface: below (ground or roof) and sideways (walls of the same layer).
        roof = (solid * self.dz[:, None, None]).sum(axis=0)
        below = np.maximum(self.zc[:, None, None] - roof[None], 0.5 * self.dz[:, None, None])
        side = np.full(self.fluid.shape, np.inf)
        for k in range(nz):
            if solid[k].any():
                side[k] = np.maximum(ndimage.distance_transform_edt(self.fluid[k]) * self.dx - 0.5 * self.dx,
                                     0.5 * self.dx)
        self.length = KAPPA * params.mixing * np.minimum(below, side)
        # Leeward-face frontal area per cell volume, then per unit fluid volume in the neighbourhood.
        raw = np.zeros(self.fluid.shape)
        wx, wy = self.wind
        if wx > 0:
            raw[:, :, 1:] += wx / self.dx * (solid[:, :, :-1] & self.fluid[:, :, 1:])
        elif wx < 0:
            raw[:, :, :-1] += -wx / self.dx * (solid[:, :, 1:] & self.fluid[:, :, :-1])
        if wy > 0:
            raw[:, 1:, :] += wy / self.dx * (solid[:, :-1, :] & self.fluid[:, 1:, :])
        elif wy < 0:
            raw[:, :-1, :] += -wy / self.dx * (solid[:, 1:, :] & self.fluid[:, :-1, :])
        self.frontal_raw = raw
        self.sigma = params.kernel / self.dx
        self.fluid_mean = self.smooth(self.fluid.astype(np.float64), mode="nearest")
        self.frontal = self.intrinsic(raw)
        speed = np.linalg.norm(self.velocity, axis=-1)
        self.ratio = speed / self.inflow[:, None, None]
        self.ratio_mean = np.maximum(self.intrinsic(self.ratio * self.fluid), 1e-3)
        self.fine = dict(fluid=self.fluid, x=self.x, y=self.y, dx=self.dx, ratio_mean=self.ratio_mean,
                         ratio=self.ratio, fluid_mean=self.fluid_mean, sigma=self.sigma)
        self.factor = max(1, params.coarsen)
        self.rays = self._rays(solid) if params.drag_model == "approach" else None
        if params.coarsen > 1:
            self._coarsen(params.coarsen)
        solid = ~self.fluid
        # Cells that sit on the ground or on a roof (log-law friction).
        floor = np.ones(self.fluid.shape, dtype=bool)
        floor[1:] = solid[:-1]
        self.floor = floor & self.fluid
        self.wall = (KAPPA / np.log((0.5 * self.dz + self.z0) / self.z0)) ** 2  # per layer
        self.index = np.full(self.fluid.shape, -1, dtype=np.int64)
        self.index[self.fluid] = np.arange(int(self.fluid.sum()))
        self.count = int(self.fluid.sum())
        # Unknown ordering along the wind, so a forward sweep marches downstream.
        xx = self.x[None, None, :] * wx + self.y[None, :, None] * wy + 0.0 * self.zc[:, None, None]
        self.order = np.argsort(xx[self.fluid], kind="stable")
        self._free_length(params)

    def _rays(self, solid):
        """Windward face elements and the leeward cell behind each, along the wind (fine grid)."""
        wx, wy = self.wind
        nz, ny, nx = solid.shape
        fluid = ~solid
        sources, targets, weights = [], [], []
        for axis, w in ((2, wx), (1, wy)):
            if abs(w) < 1e-9:
                continue
            step = 1 if w > 0 else -1
            windward = fluid & _shift(solid, axis, step, False)  # fluid cell with a solid on its downwind side
            k, j, i = np.nonzero(windward)
            x, y = i.astype(float), j.astype(float)
            if axis == 2:
                x = x + step
            else:
                y = y + step
            found = np.zeros(len(k), dtype=bool)
            tj, ti = np.zeros(len(k), dtype=np.int64), np.zeros(len(k), dtype=np.int64)
            active = np.ones(len(k), dtype=bool)
            for _ in range(2 * (nx + ny)):
                if not active.any():
                    break
                x[active] += 0.5 * wx
                y[active] += 0.5 * wy
                ci, cj = np.rint(x).astype(np.int64), np.rint(y).astype(np.int64)
                inside = (ci >= 0) & (ci < nx) & (cj >= 0) & (cj < ny)
                active &= inside
                hit = active & fluid[k, np.clip(cj, 0, ny - 1), np.clip(ci, 0, nx - 1)]
                tj[hit], ti[hit] = cj[hit], ci[hit]
                found |= hit
                active &= ~hit
            sources.append(np.stack([k[found], j[found], i[found]]))
            targets.append(np.stack([k[found], tj[found], ti[found]]))
            weights.append(np.full(int(found.sum()), abs(w) / self.dx))
        return dict(source=np.concatenate(sources, axis=1), target=np.concatenate(targets, axis=1),
                    weight=np.concatenate(weights), shape=solid.shape)

    def deficit(self, q, coefficient):
        """Momentum removal rate [m/s2] on the solve grid for the "approach" drag form."""
        r, f = self.rays, self.factor
        filled = q
        if not self.fluid.all():
            filled = q.copy()
            for layer in range(q.shape[0]):
                if not self.fluid[layer].all():
                    index = ndimage.distance_transform_edt(~self.fluid[layer], return_distances=False, return_indices=True)
                    filled[layer] = q[layer][tuple(index)]
        k, j, i = r["source"]
        jj = np.minimum(j // f, q.shape[1] - 1)
        ii = np.minimum(i // f, q.shape[2] - 1)
        approach = filled[k, jj, ii]
        raw = np.zeros(r["shape"])
        np.add.at(raw, tuple(r["target"]), 0.5 * coefficient * r["weight"] * approach ** 2)
        fine = self.fine
        smooth = ndimage.gaussian_filter(raw, sigma=(0.0, fine["sigma"], fine["sigma"]), mode="constant", truncate=3.0)
        smooth = np.where(fine["fluid"], smooth / np.maximum(fine["fluid_mean"], 1e-6), 0.0)
        if f == 1:
            return smooth
        nz, ny, nx = smooth.shape
        ny, nx = ny // f * f, nx // f * f

        def block(a):
            return a[:, :ny, :nx].reshape(nz, ny // f, f, nx // f, f).sum(axis=(2, 4))

        weight = np.maximum(block(fine["fluid"].astype(np.float64)), 1.0)
        return np.where(self.fluid, block(smooth) / weight, 0.0)

    def _coarsen(self, f):
        """Block-average the solve fields over f x f columns; a block is fluid when at least half of it is."""
        nz, ny, nx = self.fluid.shape
        ny, nx = ny // f * f, nx // f * f

        def block(a):
            a = a[:, :ny, :nx]
            return a.reshape(nz, ny // f, f, nx // f, f, *a.shape[3:]).sum(axis=(2, 4))

        weight = block(self.fluid.astype(np.float64))
        safe = np.maximum(weight, 1.0)
        fluid = weight >= 0.5 * f * f
        self.velocity = np.where(fluid[..., None], block(self.velocity) / safe[..., None], 0.0)
        self.frontal = np.where(fluid, block(self.frontal * self.fluid) / safe, 0.0)
        self.length = np.where(fluid, block(np.where(self.fluid, self.length, 0.0)) / safe, 0.0)
        self.ratio_mean = np.where(fluid, np.maximum(block(self.ratio_mean * self.fluid) / safe, 1e-3), 1.0)
        self.fluid = fluid
        self.x = self.x[:nx].reshape(-1, f).mean(axis=1)
        self.y = self.y[:ny].reshape(-1, f).mean(axis=1)
        self.dx = self.dx * f

    def smooth(self, field, mode="constant"):
        return ndimage.gaussian_filter(field, sigma=(0.0, self.sigma, self.sigma), mode=mode, truncate=3.0)

    def intrinsic(self, field):
        """Neighbourhood mean per unit fluid volume (``field`` is zero in solids)."""
        return np.where(self.fluid, self.smooth(field, mode="nearest") / np.maximum(self.fluid_mean, 1e-6), 0.0)

    def _free_length(self, params):
        """Limit the mixing length by the one the approach profile implies; set the wall and top stress."""
        u, zc = self.inflow, self.zc
        face_gradient = np.diff(u) / np.diff(zc)
        gradient = np.empty_like(u)
        gradient[1:-1] = 0.5 * (face_gradient[1:] + face_gradient[:-1])
        gradient[0], gradient[-1] = face_gradient[0], face_gradient[-1]
        if params.stress == "fit":
            self.wall_stress = self.friction_velocity ** 2
            self.wall = np.full_like(self.wall, self.wall_stress / u[0] ** 2)
        else:
            self.wall_stress = self.wall[0] * u[0] ** 2  # u*_w^2 of the approach flow
        with np.errstate(divide="ignore"):
            free = np.sqrt(self.wall_stress) / np.abs(gradient)
        self.free_length = free
        self.length = np.minimum(self.length, params.mixing * free[:, None, None])
        self.top_source = self.wall_stress / self.dz[-1]
        self.inflow_k = self.wall_stress / np.sqrt(C_MU)


def _shift(array, axis, step, fill):
    """array[index + step] along ``axis``, ``fill`` outside the domain."""
    out = np.full(array.shape, fill, dtype=array.dtype)
    source = [slice(None)] * array.ndim
    target = [slice(None)] * array.ndim
    if step > 0:
        source[axis], target[axis] = slice(step, None), slice(None, -step)
    else:
        source[axis], target[axis] = slice(None, step), slice(-step, None)
    out[tuple(target)] = array[tuple(source)]
    return out


def _gradient_magnitude(q, geometry):
    fluid, dx = geometry.fluid, geometry.dx
    total = np.zeros(q.shape)
    for axis in (0, 1, 2):
        if axis == 0:
            spacing = np.diff(geometry.zc)[:, None, None]
            forward = np.zeros(q.shape)
            forward[:-1] = (q[1:] - q[:-1]) / spacing
        else:
            forward = (_shift(q, axis, 1, 0.0) - q) / dx
        has_forward = fluid & _shift(fluid, axis, 1, False)
        forward = np.where(has_forward, forward, 0.0)
        backward = _shift(forward, axis, -1, 0.0)
        has_backward = _shift(has_forward, axis, -1, False)
        n = has_forward.astype(float) + has_backward
        total += ((forward + backward) / np.maximum(n, 1.0)) ** 2
    return np.sqrt(total)


def assemble(advect, nu, boundary, sink, source, geometry: Geometry):
    """Upwind advection-diffusion operator of one scalar.

    ``advect`` (nz, ny, nx, 3) m/s; ``nu`` cell diffusivity; ``boundary`` the value that enters with
    the flow, per layer; ``sink`` >= 0 a linear loss rate [1/s]; ``source`` >= 0 [unit/s].
    """
    g = geometry
    fluid, index, dx = g.fluid, g.index, g.dx
    nz = fluid.shape[0]
    inflow = np.broadcast_to(np.asarray(boundary, dtype=np.float64)[:, None, None], fluid.shape)
    diagonal = np.array(sink, dtype=np.float64, copy=True)
    rhs = np.array(source, dtype=np.float64, copy=True)
    rows, cols, values = [], [], []
    zc = g.zc
    for axis, component in ((2, 0), (1, 1), (0, 2)):
        for step in (-1, 1):
            neighbour = _shift(index, axis, step, -2)  # -1 solid, -2 outside
            # Advection: the neighbour at ``step`` is upwind when the flow comes from it.
            speed = np.maximum(-step * advect[..., component], 0.0)
            if axis == 0:
                centre_gap = np.empty(nz)
                if step > 0:
                    centre_gap[:-1], centre_gap[-1] = np.diff(zc), g.dz[-1]
                else:
                    centre_gap[1:], centre_gap[0] = np.diff(zc), g.dz[0]
                gap = np.broadcast_to(centre_gap[:, None, None], fluid.shape)
                diffusion_scale = 1.0 / (gap * g.dz[:, None, None])
            else:
                gap = dx
                diffusion_scale = np.full(fluid.shape, 1.0 / dx ** 2)
            coefficient = speed / gap
            inside = fluid & (neighbour >= 0)
            outside = fluid & (neighbour == -2)
            if axis == 0 and step < 0:
                outside = np.zeros_like(outside)  # the ground is a wall, not an inflow boundary
            nu_neighbour = _shift(nu, axis, step, 0.0)
            diffusion = np.where(inside, 0.5 * (nu + nu_neighbour) * diffusion_scale, 0.0)
            total = np.where(inside, coefficient, 0.0) + diffusion
            diagonal += total + np.where(outside, coefficient, 0.0)
            rhs += np.where(outside, coefficient * inflow, 0.0)
            keep = inside & (total > 0)
            rows.append(index[keep])
            cols.append(neighbour[keep])
            values.append(-total[keep])
    diagonal[fluid & (diagonal <= 0)] = 1.0  # a sealed cell: value 0
    rows.append(index[fluid])
    cols.append(index[fluid])
    values.append(diagonal[fluid])
    matrix = sparse.coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
                               shape=(g.count, g.count)).tocsr()
    return matrix, rhs[fluid]


def solve_linear(matrix, rhs, start, order=None, tolerance=1e-5, maxiter=3000):
    """Jacobi-preconditioned BiCGSTAB, checked by its true residual.

    BiCGSTAB can report convergence on a wrong answer for these non-normal upwind
    matrices. If the true residual is above 100 x tolerance, the system is solved
    again with downstream-ordered symmetric Gauss-Seidel sweeps as preconditioner
    (exact for pure advection; slower in SciPy).
    """
    iterations = [0]

    def count(_):
        iterations[0] += 1

    scale = max(np.linalg.norm(rhs), 1e-30)
    solution, info = bicgstab(matrix, rhs, x0=start, rtol=tolerance, maxiter=maxiter,
                              M=sparse.diags(1.0 / matrix.diagonal()), callback=count)
    residual = np.linalg.norm(matrix @ solution - rhs) / scale
    method = "jacobi"
    if not np.isfinite(residual) or residual > 100 * tolerance:
        method = "gauss-seidel"
        order = np.arange(matrix.shape[0]) if order is None else order
        permuted = matrix[order][:, order].tocsr()
        lower, upper = sparse.tril(permuted, format="csr"), sparse.triu(permuted, format="csr")
        diagonal = permuted.diagonal()

        def sweep(v):
            return spsolve_triangular(upper, diagonal * spsolve_triangular(lower, v, lower=True), lower=False)

        ordered, info = bicgstab(permuted, rhs[order], x0=start[order], rtol=tolerance, maxiter=300,
                                 M=LinearOperator(permuted.shape, matvec=sweep), callback=count)
        solution = np.empty_like(ordered)
        solution[order] = ordered
        residual = np.linalg.norm(matrix @ solution - rhs) / scale
    return solution, dict(info=int(info), iterations=iterations[0], residual=float(residual), method=method)


def solve(data, params: Params = Params(), geometry: Geometry | None = None):
    """Return q, k, the correction c and diagnostics for one solved run (a dict of cached arrays)."""
    started = perf_counter()
    g = Geometry(data, params) if geometry is None else geometry
    fluid = g.fluid
    inflow = np.broadcast_to(g.inflow[:, None, None], fluid.shape)
    q = np.where(fluid, inflow, 0.0).astype(np.float64)
    k = np.where(fluid, g.inflow_k, 0.0)
    correction = np.ones(fluid.shape)
    floor = 1e-4 * g.reference_speed * g.dx
    length = np.maximum(g.length, 1e-3)
    wall = np.where(g.floor, (g.wall / g.dz)[:, None, None], 0.0)
    top = np.zeros(fluid.shape)
    top[-1] = g.top_source
    coefficient = params.drag_coefficient
    if coefficient is None:
        coefficient = 1.2 if params.drag_model == "approach" else 2.0
    history = []
    removal = None
    picard = params.picard * (2 if params.drag_model == "approach" else 1)
    for iteration in range(picard):
        gradient = _gradient_magnitude(q, g)
        if params.turbulence:
            nu = C_MU ** 0.25 * g.length * np.sqrt(k) + floor
        else:
            nu = g.length ** 2 * gradient + floor
        advect = g.velocity * correction[..., None]
        if params.drag_model == "approach":
            latest = g.deficit(q, coefficient)  # m/s2, fixed by the approach speed of each building
            removal = latest if removal is None else params.relax * latest + (1 - params.relax) * removal
            drag = removal / np.maximum(np.abs(q), 0.02 * g.reference_speed)
        else:
            drag = 0.5 * coefficient * g.frontal * np.abs(q)
        matrix, rhs = assemble(advect, nu, g.inflow, drag + wall * np.abs(q), top, g)
        values, info = solve_linear(matrix, rhs, q[fluid], g.order)
        new = np.zeros(fluid.shape)
        new[fluid] = np.clip(values, 0.0, g.inflow.max())  # the bounds of the maximum principle
        difference = np.abs(new - q)[fluid] / g.reference_speed
        change = float(difference.max())
        detail = dict(q_max=change, q_p99=float(np.percentile(difference, 99)),
                      q_ground=float(np.abs(new - q)[1][fluid[1]].max() / g.reference_speed))
        q = np.where(fluid, params.relax * new + (1 - params.relax) * q, 0.0) if iteration else new
        if params.turbulence:
            production = nu * _gradient_magnitude(q, g) ** 2 + drag * q ** 2
            loss = C_MU ** 0.75 * np.sqrt(k) / length
            matrix, rhs = assemble(advect, nu, np.full(len(g.zc), g.inflow_k), loss, production, g)
            values, info_k = solve_linear(matrix, rhs, k[fluid], g.order)
            new = np.zeros(fluid.shape)
            new[fluid] = np.maximum(values, 0.0)
            difference = np.abs(np.sqrt(2 * new) - np.sqrt(2 * k))[fluid] / g.reference_speed
            detail.update(k_max=float(difference.max()), k_p99=float(np.percentile(difference, 99)))
            change = max(change, float(difference.max()))
            k = np.where(fluid, params.relax * new + (1 - params.relax) * k, 0.0)
            info = dict(info, k_iterations=info_k["iterations"], k_residual=info_k["residual"])
        if params.self_consistent:
            correction = np.clip(np.where(fluid, (q / inflow) / g.ratio_mean, 1.0), *params.clip)
        history.append(dict(change=change, **info, **detail))
        if params.verbose:
            print(f"   picard {iteration}: change {change:.4f}, " + " ".join(f"{a} {b:.4f}" for a, b in detail.items()), flush=True)
        if iteration and change < params.tolerance:
            break
    final = np.clip(np.where(fluid, (q / inflow) / g.ratio_mean, 1.0), *params.clip)
    return dict(q=q, k=k, correction=final, geometry=g, history=history, seconds=perf_counter() - started)


def sample_plane(field, geometry, points):
    """Fluid-weighted trilinear value of ``field`` at (x, y, z) points (linear between layer centres)."""
    g = geometry
    points = np.asarray(points, dtype=np.float64)
    out = np.full(len(points), np.nan)
    nz = len(g.zc)
    for n, (px, py, pz) in enumerate(points):
        upper = int(np.clip(np.searchsorted(g.zc, pz), 1, nz - 1))
        lower = upper - 1
        tz = float(np.clip((pz - g.zc[lower]) / (g.zc[upper] - g.zc[lower]), 0.0, 1.0))
        fx, fy = (px - g.x[0]) / g.dx, (py - g.y[0]) / g.dx
        i0, j0 = int(np.floor(fx)), int(np.floor(fy))
        tx, ty = fx - i0, fy - j0
        total = weight = 0.0
        for k, wz in ((lower, 1 - tz), (upper, tz)):
            if wz <= 0:
                continue
            for dj, wy in ((0, 1 - ty), (1, ty)):
                for di, wx in ((0, 1 - tx), (1, tx)):
                    j, i = j0 + dj, i0 + di
                    if 0 <= j < g.fluid.shape[1] and 0 <= i < g.fluid.shape[2] and g.fluid[k, j, i]:
                        total += wx * wy * wz * field[k, j, i]
                        weight += wx * wy * wz
        if weight > 1e-9:
            out[n] = total / weight
    return out


def probe_values(result, points):
    """q / U_ref, the neighbourhood-mean ratio rbar and the correction c at probe points."""
    g = result["geometry"]
    points = np.asarray(points, dtype=np.float64)
    q = sample_plane(result["q"], g, points)
    fine = _Plane(g.fine, g.zc)
    rbar = sample_plane(g.fine["ratio_mean"], fine, points)
    inflow = np.interp(points[:, 2], g.zc, g.inflow)
    k = sample_plane(result["k"], g, points)
    return dict(q=q / g.reference_speed, k=k / g.reference_speed ** 2, inflow=inflow / g.reference_speed, ratio_mean=rbar,
                correction=np.clip((q / inflow) / rbar, 0.1, 4.0))


class _Plane:
    def __init__(self, fine, zc):
        self.fluid, self.x, self.y, self.dx, self.zc = fine["fluid"], fine["x"], fine["y"], fine["dx"], zc


def empty_domain(shape=(30, 40, 60), resolution=2.0, direction=270.0, z0=0.03, speed=5.0, height=10.0):
    """A synthetic empty domain with a log inflow, for the equilibrium check."""
    nz, ny, nx = shape
    faces = np.concatenate([[0.0, 1.0], 1.0 + 2.0 * np.arange(1, nz)])
    zc = 0.5 * (faces[1:] + faces[:-1])
    u = speed * np.log((zc + z0) / z0) / np.log((height + z0) / z0)
    angle = np.deg2rad(direction)
    vector = np.array([-np.sin(angle), -np.cos(angle)])
    velocity = np.zeros((nz, ny, nx, 3), dtype=np.float32)
    velocity[..., 0] = u[:, None, None] * vector[0]
    velocity[..., 1] = u[:, None, None] * vector[1]
    return dict(velocity=velocity, solid=np.zeros(shape, dtype=bool), resolution=resolution, z_faces=faces, z=zc,
                x=resolution * (np.arange(nx) + 0.5), y=resolution * (np.arange(ny) + 0.5),
                inflow=u[:, None] * vector[None], roughness_length=z0, reference_speed=speed)


if __name__ == "__main__":
    data = empty_domain()
    result = solve(data, replace(Params(), verbose=True))
    g = result["geometry"]
    error = np.max(np.abs(result["q"] - g.inflow[:, None, None])) / g.reference_speed
    print(f"empty domain: max |q - U_in| / U_ref = {error:.2e}, {result['seconds']:.1f} s")
