"""Physical wind arrays, plane/probe sampling and DTCC grid conversion."""

from dataclasses import dataclass, field
from copy import deepcopy
from itertools import product
import json
from numbers import Real

import numpy as np
from dtcc_core.model import Bounds, Field, Transform, VolumeGrid
from . import _qes
from ._grid import nearest_index, uniform_faces
from ._statistics import (
    _stress_validity, _velocity_magnitude, _streamwise_std, _streamwise_std_and_ti,
    _turbulence_intensity, _physical_k,
)
from ._validation import finite_float, is_increasing

__all__ = ["WindResult", "WindSample", "WindPointSample", "SamplingSupport", "SolveDiagnostics",
           "ConvergenceError", "TurbulenceFields", "WakeFields", "MixingLengthField"]

WIND_BASIS = ("execution", "legacy_converged")
"""Solver qualification keys that turbulence output inherits from its mean wind."""


def _solid(flags):
    """QES classifications 0 (building) and 2 (terrain); wake/cavity flags describe air."""
    return (flags == 0) | (flags == 2)


def _speedup(speed, reference):
    """speed / reference; NaN where a calm or missing reference leaves it undefined."""
    return speed / reference if reference is not None and reference > 0 else np.full_like(speed, np.nan)


def _no_turbulence(owner):
    return ValueError(f"{owner} has no turbulence; run with turbulence=Turbulence()")


def _dtcc_order(values):
    """(z, y, x[, component]) values as an owned copy in DTCC's y, x, z-fastest cell order."""
    arr = np.asarray(values)
    if arr.ndim >= 3 and arr.flags.c_contiguous:
        nz, ny, nx = arr.shape[:3]
        trailing = arr.shape[3:]
        c = int(np.prod(trailing)) if trailing else 1
        out_shape = (ny * nx * nz, *trailing)
        if arr.dtype == np.float32:
            out = np.empty(out_shape, dtype=np.float32)
            _qes._transpose_zyx_to_yxz_f32(arr, out, nz, ny, nx, c)
            return out
        if arr.dtype == np.float64:
            out = np.empty(out_shape, dtype=np.float64)
            _qes._transpose_zyx_to_yxz_f64(arr, out, nz, ny, nx, c)
            return out
        if arr.dtype == np.int32:
            out = np.empty(out_shape, dtype=np.int32)
            _qes._transpose_zyx_to_yxz_i32(arr, out, nz, ny, nx, c)
            return out
        if arr.dtype == np.uint8:
            out = np.empty(out_shape, dtype=np.uint8)
            _qes._transpose_zyx_to_yxz_u8(arr, out, nz, ny, nx, c)
            return out
        if arr.dtype == np.bool_:
            out = np.empty(out_shape, dtype=np.bool_)
            _qes._transpose_zyx_to_yxz_u8(arr.view(np.uint8), out.view(np.uint8), nz, ny, nx, c)
            return out
    return arr.transpose(1, 2, 0, *range(3, arr.ndim)).reshape(-1, *arr.shape[3:]).copy()


def _dtcc_order_masked_nan(values, mask):
    """Fuse np.where(mask, values, np.nan) directly into the tiled y, x, z-fastest transpose."""
    arr = np.asarray(values)
    msk = np.asarray(mask, dtype=bool)
    if arr.ndim >= 3 and arr.shape[:3] == msk.shape and arr.flags.c_contiguous:
        nz, ny, nx = arr.shape[:3]
        trailing = arr.shape[3:]
        c = int(np.prod(trailing)) if trailing else 1
        out_shape = (ny * nx * nz, *trailing)
        msk_u8 = np.ascontiguousarray(msk, dtype=bool).view(np.uint8)
        if arr.dtype == np.float32:
            out = np.empty(out_shape, dtype=np.float32)
            _qes._transpose_zyx_to_yxz_masked_nan_f32(arr, msk_u8, out, nz, ny, nx, c)
            return out
        if arr.dtype == np.float64:
            out = np.empty(out_shape, dtype=np.float64)
            _qes._transpose_zyx_to_yxz_masked_nan_f64(arr, msk_u8, out, nz, ny, nx, c)
            return out
    expanded = msk.reshape(*msk.shape, *([1] * (arr.ndim - msk.ndim)))
    return _dtcc_order(np.where(expanded, arr, np.nan))


def _qualification(metadata, diagnostics):
    """Fresh public views of existing evidence; never a second live record."""
    solver = metadata.get("solver") or {}
    spec, record = solver.get("spec", {}), solver.get("record")
    stop = solver.get("stop_estimate")
    mode = "bounded" if spec.get("max_solve_seconds") is not None else "legacy"
    termination = record["termination_reason"] if record is not None else (
        stop["termination"] if stop is not None else
        "legacy_tolerance" if diagnostics.converged else "iteration_limit")
    # The velocity rule's converged flag reports its estimate; legacy_converged
    # keeps the multiplier-change meaning for every rule.
    change = diagnostics.max_lagrange_multiplier_change
    legacy_converged = diagnostics.converged if stop is None else bool(
        stop["termination"] == "exact_solution"
        or (diagnostics.iterations > 0 and np.isfinite(change) and change <= diagnostics.tolerance))
    relaxation = solver.get("relaxation") if spec.get("relaxation") == "grid" else spec.get("relaxation")
    # Specs omit the method at its former default, SOR.
    method = (record["method"] if record is not None else "mgcg" if spec.get("method") == "mgcg"
              else _qes._sor_method_id(relaxation or 0))
    solver_view = dict(mode=mode, method=method,
        execution=termination if termination in ("iteration_limit", "time_limit") else "completed",
        termination_reason=termination, legacy_converged=legacy_converged)
    if stop is not None:
        solver_view["stop_rule"] = stop["rule"]
    profile, turbulence = metadata.get("profile") or {}, metadata.get("turbulence")
    grid = metadata.get("domain", {}).get("vertical_grid", {})
    return deepcopy(dict(solver=solver_view,
        profile=dict(kind=profile.get("kind"), experimental=profile.get("experimental"),
                     caveats=profile.get("caveats", [])),
        turbulence=None if turbulence is None else dict(status="screening",
            mixing_length=turbulence.get("mixing_length"), numerics_version=turbulence.get("numerics_version"),
            caveats=turbulence.get("caveats", []), wind_basis={key:solver_view[key] for key in WIND_BASIS}),
        vertical_grid=dict(mode=grid.get("mode", "uniform"),
                           policy_status=grid.get("policy_status", "fixed"))))


@dataclass(frozen=True)
class MixingLengthField:
    """Owned geometry mixing length, independent of a wind/turbulence solve.

    ``values`` is float32 in metres on physical (z,y,x) cell centres, finite
    and nonnegative wherever the bool ``fluid`` mask is true, NaN in solids.
    All boundary strips and the highest physical layer are included; ghosts
    are excluded. Axes and z_faces are local metres; add ``origin`` to recover
    the source frame. Arrays and metadata may be edited without changing the
    prepared model or other exports, and remain usable after model.close().

    ``wall_distance`` includes the model's 3H–3.6H height transition: values
    are the scaled closure length, not an unscaled nearest-wall distance.
    """
    values: np.ndarray
    fluid: np.ndarray
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    z_faces: np.ndarray
    origin: tuple[float, float, float]
    crs: str | None
    resolution: float
    method: str
    metadata: dict


@dataclass(frozen=True)
class TurbulenceFields:
    """Owned raw float32 turbulence and independent bool masks on (z,y,x).

    Stress order is xx,xy,xz,yy,yz,zz in m²/s²; tke is QES's separately
    scaled kinetic energy, co_eps is C0*epsilon (m²/s³), and mixing_length is
    in metres. Uncomputed float entries are NaN; use
    ``PreparedWindModel.mixing_length()`` for full-domain geometry lengths.
    stress_valid is a snapshot;
    derived properties reclassify edited tensors. Scalars describe the solve.
    """
    stress: np.ndarray
    tke: np.ndarray
    co_eps: np.ndarray
    mixing_length: np.ndarray
    computed: np.ndarray
    capped: np.ndarray
    stress_valid: np.ndarray
    friction_velocity: float
    reference_speed: float
    reference_height: float
    roughness_length: float
    displacement_height: float


@dataclass(frozen=True)
class WakeFields:
    """Wake fields, float32 on (z, y, x) physical cells: the spreading wake of wake code 3, or, with
    wake code 2 and ``tall_buildings=1``, a zero deficit and the tall-building zone's turbulence.

    ``deficit`` is D = max over buildings of the far-wake shape G, in [0, 1]:
    the fraction of the background horizontal wind each building's far wake
    removes (averaged from the four horizontal faces of each cell; cavities keep
    their own values). ``tke`` is the wake turbulence k_w = 0.08 max_b U_H,b² G_b
    in m²/s², with U_H,b the sheltered roof-level speed of building b (averaged
    from the two u faces). Both are defined on every cell, including solid ones.
    """
    deficit: np.ndarray
    tke: np.ndarray


def _inflow_tke(metadata, heights, inflow_tke):
    """Inflow TKE in m²/s² at ``heights`` (metres above flat ground), float64.

    None selects the run's default (metadata["wake"]["inflow_tke"]["value"],
    5.5 u*²). A number is constant; a callable maps heights to values; a pair
    (heights, values) is interpolated linearly in log height and held constant
    beyond its ends.
    """
    z = np.asarray(heights, dtype=np.float64)
    if inflow_tke is None:
        value = ((metadata.get("wake") or {}).get("inflow_tke") or {}).get("value")
        if value is None:
            raise ValueError("Result has no default inflow TKE; pass inflow_tke")
        values = np.full(z.shape, float(value))
    elif callable(inflow_tke):
        values = np.broadcast_to(np.asarray(inflow_tke(z), dtype=np.float64), z.shape).copy()
    elif isinstance(inflow_tke, Real) and not isinstance(inflow_tke, (bool, np.bool_)):
        values = np.full(z.shape, float(inflow_tke))
    else:
        try:
            table_z, table_k = (np.asarray(a, dtype=np.float64) for a in inflow_tke)
        except (TypeError, ValueError) as error:
            raise ValueError("inflow_tke must be None, a number, a callable or a (heights, values) pair") from error
        if table_z.shape != table_k.shape or not is_increasing(table_z) or table_z[0] <= 0:
            raise ValueError("inflow_tke heights must be finite, positive and increasing, one value each")
        values = np.interp(np.log(np.maximum(z, 1e-12)), np.log(table_z), table_k)
    if not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError("inflow_tke must be finite and nonnegative")
    return values


def _scalar_speed(velocity, deficit, tke, inflow):
    """sqrt(|u|² + 2 k) with k = k_inflow (1 - D)² + k_w, in float64."""
    k = inflow * (1.0 - deficit) ** 2 + tke
    with np.errstate(invalid="ignore", over="ignore"):
        return np.sqrt(np.sum(np.square(velocity), axis=-1) + 2.0 * k)


@dataclass(frozen=True)
class SolveDiagnostics:
    """Convergence uses multiplier change; divergence metrics are in s^-1.

    With ``Solver(stop="velocity")``, ``converged`` instead means the estimated
    remaining velocity error reached its tolerance or the rounding floor
    (``result.solver["stop_estimate"]``); ``qualification["solver"]
    ["legacy_converged"]`` keeps the multiplier-change meaning. Precision-floor
    stops include sustained stagnation near that floor; ``floor_trigger`` names
    the trigger (``"residual"`` for ``method="mgcg"``, whose zero-RHS solves report
    ``exact_solution`` with zero iterations). They do not certify that the
    requested velocity tolerance was met.
    Divergence excludes prescribed lateral cells and the highest physical layer.
    The last solved band has an uncorrected upper face and is reported separately.
    Metrics are None when no fluid cells were assessed in the respective region.
    """
    iterations: int
    max_lagrange_multiplier_change: float
    tolerance: float
    converged: bool
    max_divergence: float | None = None
    rms_divergence: float | None = None
    top_band_max_divergence: float | None = None
    divergence_cell_count: int | None = None
    top_band_cell_count: int | None = None
    precision: str = "float32"


class ConvergenceError(RuntimeError):
    def __init__(self, diagnostics, record=None, stop_estimate=None):
        self.diagnostics = diagnostics
        self.record = record
        self.stop_estimate = stop_estimate
        if stop_estimate is not None and stop_estimate["rule"] == "velocity":
            last = stop_estimate["estimate"][-1] if stop_estimate["estimate"] else None
            reason = (f"remaining-velocity estimate {'unavailable' if last is None else format(last, 'g')} "
                      f"> tolerance {stop_estimate['tolerance']:g} of the reference speed")
        else:
            reason = (f"maximum Lagrange multiplier change {diagnostics.max_lagrange_multiplier_change:g} "
                      f"> tolerance {diagnostics.tolerance:g}")
            if stop_estimate is not None and stop_estimate["termination"] == "precision_floor":
                # More iterations cannot help at the arithmetic floor (method="mgcg").
                reason += (f" at the precision_floor of {diagnostics.precision} arithmetic; use "
                           f"precision=\"float64\" or a larger tolerance")
        super().__init__(f"Wind solve did not converge after {diagnostics.iterations} iterations: {reason}"
                         + (f" (termination: {record['termination_reason']})" if record else ""))


class _SampleStatistics:
    """Derived values recheck mutable tensors and retain contributor validity."""

    def _usable(self):
        """Valid samples whose stress contributors were valid when sampled."""
        if self.stress is None:
            raise _no_turbulence("Sample")
        contributors = self._stress_contributors_valid
        if contributors is None:
            contributors = self.stress_valid if self.stress_valid is not None else True
        return self.valid & contributors

    @property
    def physical_k(self):
        """Half the final covariance trace in m²/s²; unusable samples are NaN.

        Retains source-contributor invalidity, rechecks edited tensors, and
        accepts calm zero. Tolerance-accepted negative energy clamps to zero.
        """
        return _physical_k(self.stress, self._usable())

    @property
    def streamwise_std(self):
        return _streamwise_std(self.stress,self.velocity,self._usable())

    @property
    def turbulence_intensity(self):
        return _turbulence_intensity(self.streamwise_std,self.velocity)



@dataclass(frozen=True)
class WindSample(_SampleStatistics):
    """Owned horizontal sample at native x/y centres, in the result's frame.

    ``velocity`` is float64 (y, x, component), in m/s. Invalid vectors and
    speeds are NaN; ``valid`` is a (y, x) boolean mask. Heights are metres above
    flat ground. Linear samples outside the centre range have no sampled height.
    Widen x/y to float64 before adding ``origin`` for global coordinates;
    add origin[2] to sampled height for global elevation.
    Arrays remain editable and do not share storage with the source result.
    Optional stress is float64 (y,x,6) in xx,xy,xz,yy,yz,zz order.
    stress_valid is a sampling-time snapshot; statistics recheck current
    tensors and retain evidence of invalid contributing cells.
    With wake code 3, ``wake_deficit``, ``wake_tke`` and ``scalar_speed``
    (sqrt(|u|² + 2k), m/s) are sampled with the same contributors and weights.
    """
    velocity: np.ndarray
    valid: np.ndarray
    x: np.ndarray
    y: np.ndarray
    requested_height: float
    sampled_height: float | None
    method: str
    origin: tuple[float, float, float]
    crs: str | None
    stress: np.ndarray | None = None
    stress_valid: np.ndarray | None = None
    # Preserve invalid-contributor evidence independently of editable tensors
    # and their public validity snapshot. Rechecking an interpolant alone can
    # conceal a materially indefinite contributor.
    _stress_contributors_valid: np.ndarray | None = field(default=None,repr=False,compare=False,kw_only=True)
    # Wake code 3 only, float64 on the sample's (y, x) points; NaN where invalid.
    wake_deficit: np.ndarray | None = field(default=None, kw_only=True)
    wake_tke: np.ndarray | None = field(default=None, kw_only=True)
    scalar_speed: np.ndarray | None = field(default=None, kw_only=True)

    @property
    def speed(self):
        """Magnitude of the sampled mean velocity vector, in m/s."""
        return np.linalg.norm(self.velocity, axis=-1)



@dataclass(frozen=True)
class SamplingSupport:
    """Sampling-time evidence, independent of editable sample values and masks.

    Geometric support requires an in-range stencil with no positive solid
    weight. Computed/source/interpolant masks are independent; they are None
    when turbulence was not requested. Contributor indices use physical i,j,k
    order, with -1 and zero weight in inactive slots. Coordinates use the
    sample's frame. Details allocate at most eight slots per requested point.
    """
    geometric: np.ndarray
    solid_weight: np.ndarray
    computed: np.ndarray | None
    contributors_valid: np.ndarray | None
    interpolant_valid: np.ndarray | None
    reasons: tuple[tuple[str, ...], ...]
    contributors: dict | None = None

    def to_dict(self):
        """JSON-compatible owned summary, including details only if requested."""
        def plain(value):
            if isinstance(value, np.ndarray):return plain(value.tolist())
            if isinstance(value, dict):return {k:plain(v) for k,v in value.items()}
            if isinstance(value, (tuple,list)):return [plain(v) for v in value]
            if isinstance(value,float) and not np.isfinite(value):return None
            return value
        return plain(dict(schema_version=1, geometric=self.geometric, solid_weight=self.solid_weight,
            computed=self.computed, contributors_valid=self.contributors_valid,
            interpolant_valid=self.interpolant_valid, reasons=self.reasons, contributors=self.contributors))


@dataclass(frozen=True)
class WindPointSample(_SampleStatistics):
    """Owned probe arrays in input order, with coordinates in ``frame``.

    ``points`` and ``sampled_points`` are float64 (n,3), in metres. The latter
    contains selected centres for nearest sampling, requested positions for
    linear sampling, and NaN where geometric support is unavailable.
    ``velocity`` is float64 (n,3), in m/s; invalid vectors are NaN and ``valid``
    is a separate (n,) bool mask. Coordinates retain geometric support even
    when contributing cells are solid or have nonfinite velocity.
    Optional float64 ``stress`` is (n,6), ordered xx,xy,xz,yy,yz,zz in m²/s².
    Its validity and derived statistics follow the rules of ``WindSample``,
    as do the wake code 3 fields ``wake_deficit``, ``wake_tke`` and ``scalar_speed``.
    All arrays are editable and independent of the input points and result.
    """
    points: np.ndarray
    sampled_points: np.ndarray
    velocity: np.ndarray
    valid: np.ndarray
    method: str
    frame: str
    origin: tuple[float, float, float]
    crs: str | None
    stress: np.ndarray | None = None
    stress_valid: np.ndarray | None = None
    _stress_contributors_valid: np.ndarray | None = field(default=None, repr=False, compare=False, kw_only=True)
    support: SamplingSupport | None = field(default=None, kw_only=True)
    # Wake code 3 only, float64 (n,); NaN where invalid.
    wake_deficit: np.ndarray | None = field(default=None, kw_only=True)
    wake_tke: np.ndarray | None = field(default=None, kw_only=True)
    scalar_speed: np.ndarray | None = field(default=None, kw_only=True)

    @property
    def speed(self):
        """Magnitude of the sampled mean velocity vector, in m/s."""
        return _velocity_magnitude(self.velocity)



def _requested_points(points):
    """An owned finite float64 (n, 3) copy of the probe coordinates."""
    try:
        requested = np.asarray(points)
        if requested.ndim != 2 or requested.shape[1] != 3 or requested.dtype.kind not in "iuf":
            raise ValueError
        requested = np.array(requested, dtype=np.float64, copy=True)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError("points must be a finite numeric array with shape (n, 3)") from error
    if not np.isfinite(requested).all():
        raise ValueError("points must be a finite numeric array with shape (n, 3)")
    return requested


def _stencil(axes, requested, method):
    """Per axis the lower and upper centre index and the upper weight, plus the sampled coordinates."""
    lows, highs, weights = [], [], []
    sampled = np.empty_like(requested)
    for dim, axis in enumerate(axes):
        values = requested[:, dim]
        insertion = np.searchsorted(axis, values)
        lo = np.clip(insertion - 1, 0, len(axis) - 1)
        hi = np.clip(insertion, 0, len(axis) - 1)
        if method == "nearest":
            selected = np.where(values - axis[lo] <= axis[hi] - values, lo, hi)
            lo = hi = selected
            sampled[:, dim] = axis[selected]
            weight = np.zeros(len(requested), dtype=np.float64)
        else:
            lo = np.where(values == axis[hi], hi, lo)
            weight = np.divide(values - axis[lo], axis[hi] - axis[lo],
                               out=np.zeros(len(requested)), where=hi != lo)
            sampled[:, dim] = values
        lows.append(lo)
        highs.append(hi)
        weights.append(weight)
    return lows, highs, weights, sampled


def _corners(lows, highs, weights, supported):
    """Yield (slot, rows, weights of those rows, (x, y, z) indices) for the stencil corners in use."""
    for slot, corner in enumerate(product((0, 1), repeat=3)):
        active = supported.copy()
        weight = np.ones(len(supported), dtype=np.float64)
        indices = []
        for dim, high in enumerate(corner):
            indices.append(highs[dim] if high else lows[dim])
            if high:
                active &= highs[dim] != lows[dim]
            weight *= weights[dim] if high else 1 - weights[dim]
        rows = np.flatnonzero(active & (weight>0))
        if not len(rows):
            continue
        yield slot, rows, weight[rows], tuple(index[rows] for index in indices)


class _SupportRecorder:
    """Collects the evidence of SamplingSupport while the stencil corners are summed."""

    def __init__(self, count, turbulence, contributors):
        self.solid_weight = np.zeros(count)
        self.nonfinite_velocity = np.zeros(count, bool)
        self.nonfinite_stress = np.zeros(count, bool)
        self.invalid_source = np.zeros(count, bool)
        self.details = None
        if contributors:
            self.details = dict(indices=np.full((count, 8, 3), -1, dtype=np.int64),
                points=np.full((count, 8, 3), np.nan), weights=np.zeros((count, 8)),
                solid=np.zeros((count, 8), bool),
                computed=np.zeros((count, 8), bool) if turbulence else None,
                covariance_valid=np.zeros((count, 8), bool) if turbulence else None)

    def velocity(self, slot, rows, weight, cells, axes, solid, values):
        self.solid_weight[rows] += weight * solid
        self.nonfinite_velocity[rows] |= ~np.isfinite(values).all(axis=-1)
        if self.details is not None:
            self.details["indices"][rows, slot] = np.column_stack(cells)
            self.details["points"][rows, slot] = np.column_stack([axis[c] for axis, c in zip(axes, cells)])
            self.details["weights"][rows, slot] = weight
            self.details["solid"][rows, slot] = solid

    def stress(self, slot, rows, computed, cell_valid, values):
        self.nonfinite_stress[rows] |= ~np.isfinite(values).all(axis=-1)
        self.invalid_source[rows] |= computed & ~cell_valid
        if self.details is not None:
            self.details["computed"][rows, slot] = computed
            self.details["covariance_valid"][rows, slot] = cell_valid

    def finish(self, in_domain, supported, turbulence):
        """The SamplingSupport; ``turbulence`` is (covered, contributors, interpolant_valid) or None."""
        reasons = dict(outside_domain=~in_domain, outside_center_range=in_domain & ~supported,
            positive_solid_weight=self.solid_weight > 0, nonfinite_velocity=self.nonfinite_velocity)
        if turbulence is not None:
            covered, contributors, interpolant_valid = turbulence
            reasons.update(uncomputed_contributor=supported & ~covered,
                invalid_contributor_covariance=self.invalid_source,
                invalid_interpolant=covered & ~interpolant_valid, nonfinite_stress=self.nonfinite_stress)
        self.solid_weight[~supported] = np.nan
        return SamplingSupport(supported & (self.solid_weight == 0), self.solid_weight,
            *((None,) * 3 if turbulence is None else (mask.copy() for mask in turbulence)),
            tuple(tuple(name for name, mask in reasons.items() if mask[i]) for i in range(len(supported))), self.details)


@dataclass(frozen=True)
class WindResult:
    """Owned arrays in the local frame; global coordinates add ``origin``.

    Velocity is float32 (z, y, x, component), in m/s, with components u/v/w.
    Axes are physical cell centres, without ghost layers. ``solid_mask`` marks
    QES classifications 0 (building) and 2 (terrain), excluding wake/cavity
    classifications, which describe air. Arrays and metadata remain editable.
    ``wake`` holds the spreading-wake fields of wake code 3, else None.
    """
    velocity: np.ndarray
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    cell_flags: np.ndarray
    origin: tuple[float, float, float]
    crs: str | None
    resolution: float
    diagnostics: SolveDiagnostics
    metadata: dict
    z_faces: np.ndarray | None = None
    turbulence: TurbulenceFields | None = None
    wake: WakeFields | None = None

    @property
    def solver(self):
        """Authoritative solver specification, raw record and environment."""
        return self.metadata.get("solver")

    @property
    def qualification(self):
        """Derived numerical/model scope, independent of field validity masks.

        Every access returns a fresh dictionary. Native acceptance never implies
        turbulence/gust qualification or replaces legacy convergence evidence.
        """
        return _qualification(self.metadata, self.diagnostics)

    def quality_report(self, sample=None):
        """Immutable scalar evidence, optionally including existing sample support.

        No full-field access or resampling. See :class:`quality.QualityReport`.
        """
        from .quality import quality_report
        return quality_report(self, sample=sample)

    @property
    def speed(self):
        """Magnitude of mean velocity in float64, in m/s."""
        return _velocity_magnitude(self.velocity)

    def scalar_speed(self, inflow_tke=None):
        """Scalar speed sqrt(|u|² + 2k) in float64 m/s on (z, y, x); NaN in solid cells.

        Requires wake fields: wake code 3, or wake code 2 with ``tall_buildings=1``
        (then D = 0 and k_w is the tall-building zone's turbulence). k = k_inflow(z)
        (1 - D)² + k_w: the inflow turbulence, reduced inside far wakes, plus the
        wake turbulence. By default
        k_inflow = 5.5 u*², with u* fitted to the inflow profile
        (``metadata["wake"]["inflow_tke"]``). ``inflow_tke`` overrides it: a
        number (m²/s²), a callable of height, or a (heights, values) pair
        interpolated in log height. This is what an omnidirectional (scalar)
        anemometer reads, not the mean vector's magnitude.
        """
        if self.wake is None:
            raise ValueError("Result has no wake fields; run with the default Parameterizations, wake=3, or wake=2 with tall_buildings=1")
        inflow = _inflow_tke(self.metadata, np.asarray(self.z, dtype=np.float64), inflow_tke)[:, None, None]
        speed = _scalar_speed(self.velocity.astype(np.float64), self.wake.deficit.astype(np.float64),
                              self.wake.tke.astype(np.float64), inflow)
        speed[self.solid_mask] = np.nan
        return speed

    @property
    def reference_speed(self):
        """Speed used to normalize this background shape, or None if unavailable."""
        reference = (self.metadata.get("profile") or {}).get("reference")
        if reference is not None:
            return reference["speed"]
        return None

    @property
    def reference_direction(self):
        """Declared meteorological direction, or None for a calm reference."""
        reference = (self.metadata.get("profile") or {}).get("reference")
        return reference.get("direction") if reference is not None and reference["speed"] > 0 else None

    @property
    def speedup(self):
        """Mean speed / declared reference speed; NaN for calm/missing reference."""
        return _speedup(self.speed, self.reference_speed)

    @property
    def streamwise_std(self):
        if self.turbulence is None:
            raise _no_turbulence("Result")
        return _streamwise_std(self.turbulence.stress,self.velocity,
                               self.turbulence.computed & ~self.solid_mask)

    @property
    def physical_k(self):
        """Half the final covariance trace in m²/s² on computed valid fluid.

        Distinct from QES internal ``turbulence.tke`` before anisotropy scaling.
        Rechecks mutable tensors; unavailable/invalid cells are NaN. Calm zero
        is valid; tolerance-accepted negative energy clamps to zero.
        """
        if self.turbulence is None:
            raise _no_turbulence("Result")
        return _physical_k(self.turbulence.stress, self.turbulence.computed & ~self.solid_mask)

    @property
    def turbulence_intensity(self):
        return _turbulence_intensity(self.streamwise_std,self.velocity)

    @property
    def dz(self):
        """Effective physical layer heights from the returned face coordinates."""
        if self.z_faces is not None:
            return np.diff(self.z_faces)
        return np.diff(uniform_faces(len(self.z), self.resolution))

    @property
    def vertical_uniform(self):
        """Whether solver layer thicknesses are equal (before coordinate rounding)."""
        record = self.metadata.get("domain", {}).get("vertical_grid", {})
        if "uniform" in record:
            return record["uniform"]
        return self.z_faces is None or bool(np.all(self.dz == self.dz[0]))

    @property
    def solid_mask(self):
        return _solid(self.cell_flags)

    def sample(self, height, method="nearest", *, inflow_tke=None) -> WindSample:
        """Sample a horizontal plane at a height above flat ground.

        Nearest selects one centre (lower index on ties), clipping to endpoint
        centres within the physical domain. Linear interpolates components
        between centres, then computes speed; exact centres use only that cell.
        Linear sampling outside the centre range returns invalid values without
        extrapolation. Every contributing cell must be fluid with finite
        velocity. Flags 0/2 are solid; air parameterization flags remain valid.
        Requested heights are compared in float64, without snapping to float32.
        Optional stresses use the same contributors. Uncomputed stresses are
        NaN; invalid computed tensors remain available and disqualify derived
        statistics even when their interpolated tensor is positive semidefinite.
        With wake code 3 the deficit, wake turbulence and scalar speed are
        sampled too; ``inflow_tke`` is as for :meth:`scalar_speed`.
        """
        if inflow_tke is not None and self.wake is None:
            raise ValueError("inflow_tke requires wake fields; run with Parameterizations(wake=3)")
        if not isinstance(method, str) or method not in ("nearest", "linear"):
            raise ValueError("method must be 'nearest' or 'linear'")
        requested = finite_float(height, "height must be a finite number")
        # Widen the stored coordinates, not the request: NumPy's weak scalar
        # promotion would otherwise round a Python float to a float32 centre.
        centres = np.asarray(self.z, dtype=np.float64)
        if not is_increasing(centres):
            raise ValueError("z must contain finite, strictly increasing cell centres")
        shape = (len(centres), len(self.y), len(self.x))
        self._check_field_shapes(shape)
        faces = uniform_faces(len(centres), self.resolution) if self.z_faces is None else np.asarray(self.z_faces)
        top = float(faces[-1])
        if not np.isfinite(top) or not 0 <= requested <= top:
            raise ValueError("height must be inside the physical domain above flat ground")

        upper = int(np.searchsorted(centres, requested))
        sampled = None
        indices = None
        if method == "nearest":
            selected = int(nearest_index(centres, requested))
            indices = (selected, selected)
            sampled = float(centres[selected])
        elif upper < len(centres) and requested == centres[upper]:
            indices = (upper, upper)
            sampled = requested
        elif 0 < upper < len(centres):
            indices = (upper-1, upper)
            sampled = requested

        plane_shape = shape[1:]
        if indices is None:
            velocity = np.full(plane_shape + (3,), np.nan, dtype=np.float64)
            valid = np.zeros(plane_shape, dtype=bool)
        else:
            lo, hi = indices
            velocity = self.velocity[lo].astype(np.float64, copy=True)
            valid = ~_solid(self.cell_flags[lo]) & np.isfinite(velocity).all(axis=-1)
            if hi != lo:
                other = self.velocity[hi].astype(np.float64)
                valid &= ~_solid(self.cell_flags[hi]) & np.isfinite(other).all(axis=-1)
                weight = (requested - centres[lo]) / (centres[hi] - centres[lo])
                with np.errstate(invalid="ignore", over="ignore"):
                    velocity += weight * (other - velocity)
                valid &= np.isfinite(velocity).all(axis=-1)
            velocity[~valid] = np.nan
        stress = stress_valid = contributors = None
        if self.turbulence is not None:
            fields = self.turbulence
            if fields.stress.shape != (*shape,6) or fields.computed.shape != shape:
                raise ValueError("Turbulence stress and coverage must match the result's coordinate axes")
            stress = np.full((*plane_shape,6),np.nan,dtype=np.float64)
            contributors = np.zeros(plane_shape,dtype=bool)
            if indices is not None:
                lo,hi = indices
                covered = fields.computed[lo].copy()
                stress = fields.stress[lo].astype(np.float64,copy=True)
                contributors = _stress_validity(stress)[0] & covered
                if hi != lo:
                    other = fields.stress[hi].astype(np.float64)
                    covered &= fields.computed[hi]
                    contributors &= _stress_validity(other)[0] & covered
                    with np.errstate(invalid="ignore",over="ignore"):
                        stress += weight*(other-stress)
                stress[~covered] = np.nan
            stress_valid = contributors & _stress_validity(stress)[0]
        wake = {}
        if self.wake is not None:
            if self.wake.deficit.shape != shape or self.wake.tke.shape != shape:
                raise ValueError("Wake fields must match the result's coordinate axes")
            deficit = np.full(plane_shape, np.nan)
            tke = np.full(plane_shape, np.nan)
            if indices is not None:
                lo, hi = indices
                deficit = self.wake.deficit[lo].astype(np.float64)
                tke = self.wake.tke[lo].astype(np.float64)
                if hi != lo:
                    deficit += weight * (self.wake.deficit[hi].astype(np.float64) - deficit)
                    tke += weight * (self.wake.tke[hi].astype(np.float64) - tke)
                deficit[~valid] = np.nan
                tke[~valid] = np.nan
            inflow = _inflow_tke(self.metadata, np.full(plane_shape, requested), inflow_tke)
            wake = dict(wake_deficit=deficit, wake_tke=tke,
                        scalar_speed=_scalar_speed(velocity, deficit, tke, inflow))
        return WindSample(velocity, valid, np.array(self.x, copy=True), np.array(self.y, copy=True),
                          requested, sampled, method, self.origin, self.crs,stress,stress_valid,
                          _stress_contributors_valid=contributors, **wake)

    def _check_field_shapes(self, shape):
        if self.velocity.shape != (*shape, 3) or self.cell_flags.shape != shape:
            raise ValueError("Velocity and cell flags must match the result's coordinate axes")

    def _sampling_frame(self, frame):
        """Float64 centre axes (x, y, z) and the domain's lower and upper corners in the requested frame."""
        axes = [np.asarray(axis, dtype=np.float64) for axis in (self.x, self.y, self.z)]
        for name, axis in zip("xyz", axes):
            if not is_increasing(axis):
                raise ValueError(f"{name} must contain finite, strictly increasing cell centres")
        shape = tuple(len(axis) for axis in reversed(axes))
        self._check_field_shapes(shape)
        spacing = finite_float(self.resolution, "resolution must be finite and positive")
        if spacing <= 0:
            raise ValueError("resolution must be finite and positive")
        if self.z_faces is None:
            top = float(uniform_faces(len(self.z), self.resolution)[-1])
        else:
            faces = np.asarray(self.z_faces, dtype=np.float64)
            if faces.shape != (len(self.z) + 1,) or not is_increasing(faces) or faces[0] != 0:
                raise ValueError("z_faces must contain increasing physical faces starting at zero")
            top = float(faces[-1])
        lower = np.array([axes[0][0] - spacing/2, axes[1][0] - spacing/2, 0])
        # Centre coordinates are rounded individually in native float32.
        # Count * spacing recovers physical extents without accumulating the
        # final centre's rounding error at the outer horizontal faces.
        upper = lower + np.array([len(self.x)*spacing, len(self.y)*spacing, top])
        if frame == "global":
            try:
                origin = np.asarray(self.origin, dtype=np.float64)
            except (TypeError, ValueError, OverflowError) as error:
                raise ValueError("origin must contain three finite coordinates for global sampling") from error
            if origin.shape != (3,) or not np.isfinite(origin).all():
                raise ValueError("origin must contain three finite coordinates for global sampling")
            with np.errstate(over="ignore", invalid="ignore"):
                axes = [axis + offset for axis, offset in zip(axes, origin)]
                lower, upper = lower + origin, upper + origin
            if (not np.isfinite(lower).all() or not np.isfinite(upper).all() or np.any(upper <= lower)
                    or any(not np.isfinite(axis).all() or np.any(axis[1:] <= axis[:-1]) for axis in axes)):
                raise ValueError("global coordinate precision must preserve finite, distinct cell centres and faces")
        return axes, lower, upper

    def sample_points(self, points, method="nearest", *, frame="local", diagnostics=False,
                      include_contributors=False, inflow_tke=None) -> WindPointSample:
        """Sample finite probe coordinates supplied as an (n,3) numeric array.

        Coordinates are local metres by default: z is height above flat ground.
        ``frame='global'`` translates centres and domain faces by ``origin``
        (including ground elevation). Comparisons and interpolation use float64
        in the requested frame, so represented global centres remain exact.
        A global frame must distinguish adjacent centres in float64. Returned
        point coordinates stay in the requested frame; no CRS reprojection is
        performed.

        Nearest chooses a centre on each axis, breaking ties toward the lower
        index and clipping within physical boundary faces. Linear performs
        trilinear component interpolation on the stored centres, including
        nonuniform z; exact centres use only that cell on the relevant axis.
        Points outside the physical domain, or outside the centre range with
        linear sampling, yield NaN vectors and false validity without raising.
        Every contributing cell must be fluid (flags other than 0/2) with finite
        velocity. Optional stresses follow ``sample``'s independent coverage
        and contributor validity rules. Work/storage scale with probe count,
        without copying or masking the full wind volume.

        ``diagnostics=True`` attaches independent geometric, computed, source
        covariance and interpolant evidence in ``sample.support``. Reason codes
        can coexist. ``include_contributors=True`` additionally records the
        positive-weight cells, coordinates and masks, and requires diagnostics.
        These options never change interpolation, values or validity policy.
        With wake code 3 the deficit, wake turbulence and scalar speed are
        sampled with the same weights; ``inflow_tke`` is as for
        :meth:`scalar_speed`, evaluated at the points' heights above ground.
        """
        if inflow_tke is not None and self.wake is None:
            raise ValueError("inflow_tke requires wake fields; run with Parameterizations(wake=3)")
        if not isinstance(diagnostics,bool) or not isinstance(include_contributors,bool):
            raise ValueError("diagnostics and include_contributors must be booleans")
        if include_contributors and not diagnostics:
            raise ValueError("include_contributors requires diagnostics=True")
        if not isinstance(method, str) or method not in ("nearest", "linear"):
            raise ValueError("method must be 'nearest' or 'linear'")
        if not isinstance(frame, str) or frame not in ("local", "global"):
            raise ValueError("frame must be 'local' or 'global'")
        requested = _requested_points(points)
        axes, lower, upper = self._sampling_frame(frame)
        shape = tuple(len(axis) for axis in reversed(axes))
        supported = in_domain = ((requested >= lower) & (requested <= upper)).all(axis=1)
        if method == "linear":
            supported = supported & np.logical_and.reduce(
                [(requested[:, dim] >= axis[0]) & (requested[:, dim] <= axis[-1]) for dim, axis in enumerate(axes)])
        lows, highs, weights, sampled = _stencil(axes, requested, method)
        sampled[~supported] = np.nan

        velocity = np.zeros((len(requested), 3), dtype=np.float64)
        valid = supported.copy()
        fields = self.turbulence
        stress = stress_valid = contributors = support = None
        recorder = _SupportRecorder(len(requested), fields is not None, include_contributors) if diagnostics else None
        if fields is not None:
            if fields.stress.shape != (*shape, 6) or fields.computed.shape != shape:
                raise ValueError("Turbulence stress and coverage must match the result's coordinate axes")
            stress = np.zeros((len(requested), 6), dtype=np.float64)
            covered = supported.copy()
            contributors = supported.copy()
        wake_fields = self.wake
        if wake_fields is not None:
            if wake_fields.deficit.shape != shape or wake_fields.tke.shape != shape:
                raise ValueError("Wake fields must match the result's coordinate axes")
            deficit = np.zeros(len(requested), dtype=np.float64)
            tke = np.zeros(len(requested), dtype=np.float64)
        for slot, rows, weight, cells in _corners(lows, highs, weights, supported):
            index = cells[::-1]
            values = np.asarray(self.velocity[index], dtype=np.float64)
            solid = _solid(self.cell_flags[index])
            valid[rows] &= ~solid & np.isfinite(values).all(axis=-1)
            if recorder is not None:
                recorder.velocity(slot, rows, weight, cells, axes, solid, values)
            with np.errstate(invalid="ignore", over="ignore"):
                velocity[rows] += weight[:, None] * values
            if wake_fields is not None:
                deficit[rows] += weight * wake_fields.deficit[index]
                tke[rows] += weight * wake_fields.tke[index]
            if fields is not None:
                values = np.asarray(fields.stress[index], dtype=np.float64)
                covered[rows] &= fields.computed[index]
                cell_valid=_stress_validity(values)[0]
                contributors[rows] &= fields.computed[index] & cell_valid
                if recorder is not None:
                    recorder.stress(slot, rows, fields.computed[index], cell_valid, values)
                with np.errstate(invalid="ignore", over="ignore"):
                    stress[rows] += weight[:, None] * values
        valid &= np.isfinite(velocity).all(axis=-1)
        velocity[~valid] = np.nan
        wake = {}
        if wake_fields is not None:
            deficit[~valid] = np.nan
            tke[~valid] = np.nan
            ground = requested[:, 2] - (float(self.origin[2]) if frame == "global" else 0.0)
            inflow = _inflow_tke(self.metadata, np.maximum(ground, 0.0), inflow_tke)
            wake = dict(wake_deficit=deficit, wake_tke=tke, scalar_speed=_scalar_speed(velocity, deficit, tke, inflow))
        if fields is not None:
            stress[~covered] = np.nan
            interpolant_valid = _stress_validity(stress)[0]
            stress_valid = contributors & interpolant_valid
        if recorder is not None:
            support = recorder.finish(in_domain, supported,
                None if fields is None else (covered, contributors, interpolant_valid))
        return WindPointSample(requested, sampled, velocity, valid, method, frame, self.origin, self.crs,
                               stress, stress_valid, _stress_contributors_valid=contributors,support=support, **wake)

    def to_dtcc(self, *, include_speedup=False, include_physical_k=False):
        """Return independent cell fields in DTCC's y, x, z-fastest order.

        This matches VolumeGrid.coordinates()'s current meshgrid ``xy`` order.
        Grid bounds are local; its Transform carries origin and CRS. Cell
        ordering is isolated here so a future DTCC convention can replace it.
        Optional turbulence exports raw stress/TKE, streamwise statistics and
        a freshly classified uint8 covariance-validity mask. Uncomputed floats
        are NaN. Invalid raw tensors are retained; their derived statistics and
        statistics with undefined mean direction are NaN. Field descriptions
        carry the model provenance and unvalidated-gust screening limitation.
        ``include_physical_k`` adds half the final covariance trace on computed,
        currently valid fluid cells, including calm zero (m²/s²).
        """
        if not self.vertical_uniform:
            raise ValueError("Nonuniform vertical layers cannot be represented by a uniform VolumeGrid; "
                             "use result.sample(height, method='linear') or the native arrays and z_faces")
        if include_physical_k and self.turbulence is None:
            raise _no_turbulence("Result")
        nz, ny, nx, _ = self.velocity.shape
        transform = Transform(srs=self.crs or "")
        transform.set_translation(*self.origin)
        grid = VolumeGrid(width=nx, height=ny, depth=nz, transform=transform)
        grid.bounds = Bounds(xmin=0, ymin=0, zmin=0, xmax=nx * self.resolution,
                             ymax=ny * self.resolution,
                             zmax=float(self.z_faces[-1]) if self.z_faces is not None else nz * self.resolution)
        velocity = _dtcc_order(self.velocity)
        speed = _velocity_magnitude(velocity)
        flags = _dtcc_order(self.cell_flags)
        qualification = self.qualification
        qualification_json = json.dumps(qualification, sort_keys=True, allow_nan=False)
        grid.add_field(Field(name="velocity", unit="m/s", values=velocity, dim=3, association="cell",
                             description="Wind velocity (u, v, w); cell order y, x, z fastest; qualification=" + qualification_json))
        grid.add_field(Field(name="speed", unit="m/s", values=speed,
                             association="cell", description="Wind speed magnitude"))
        grid.add_field(Field(name="cell_flags", unit="1", values=flags, association="cell",
                             description="QES cell classification; 0 building, 2 terrain"))
        if include_speedup:
            grid.add_field(Field(name="speedup", unit="1", values=_speedup(speed, self.reference_speed),
                                 association="cell", description="Mean speed / declared profile reference; undefined for calm reference"))
        if self.wake is not None:
            grid.add_field(Field(name="wake_deficit", unit="1", association="cell",
                                 values=_dtcc_order(self.wake.deficit),
                                 description="Spreading-wake deficit D (wake code 3): fraction of the background "
                                             "horizontal wind removed by far wakes; cell order y, x, z fastest"))
            grid.add_field(Field(name="wake_tke", unit="m^2/s^2", association="cell",
                                 values=_dtcc_order(self.wake.tke),
                                 description="Wake turbulence k_w = 0.08 max_b U_H,b^2 G_b (wake code 3); "
                                             "cell order y, x, z fastest"))
        if self.turbulence is not None:
            fields = self.turbulence
            computed = fields.computed
            # Snapshot current tensors, independently of the editable native
            # validity snapshot. Covariance validity does not require a mean
            # direction and is independent of capping.
            validity = _stress_validity(fields.stress)
            computed_fluid = computed & ~self.solid_mask
            metadata = self.metadata.get("turbulence", {})
            revision = self.metadata.get("versions", {}).get("qes", {}).get("revision", "unspecified")
            provenance = ("QES-Turb algebraic mixing-length screening model; "
                f"numerics_version={metadata.get('numerics_version', 'unspecified')}; "
                f"mixing_length={metadata.get('mixing_length', 'unspecified')}; QES revision={revision}; "
                "not validated for pedestrian gusts; wind_basis=" +
                json.dumps(qualification["turbulence"]["wind_basis"] if qualification["turbulence"] is not None else
                    {key: qualification["solver"][key] for key in WIND_BASIS},
                    sort_keys=True, allow_nan=False))

            def _add_turb(name, unit, dim, values, description):
                grid.add_field(Field(name=name, unit=unit, dim=dim, values=values, association="cell",
                                     description=f"{description}; cell order y, x, z fastest. {provenance}"))

            _add_turb("stress", "m^2/s^2", 6, _dtcc_order_masked_nan(fields.stress, computed),
                      "Raw stress (xx, xy, xz, yy, yz, zz); invalid computed tensors retained; uncomputed NaN")
            _add_turb("tke", "m^2/s^2", 1, _dtcc_order_masked_nan(fields.tke, computed),
                      "QES TKE before stress anisotropy scaling, not half the stress trace; uncomputed NaN")
            std, intensity = _streamwise_std_and_ti(
                fields.stress, self.velocity, computed_fluid, validity=validity, include_ti=True
            )
            _add_turb("streamwise_std", "m/s", 1, _dtcc_order(std),
                      "Standard deviation projected along the current 3D mean direction; uncomputed, invalid stress "
                      "and undefined direction NaN; roundoff-sized negative variance clamped to zero")
            del std
            _add_turb("turbulence_intensity", "1", 1, _dtcc_order(intensity),
                      "Streamwise standard deviation / mean speed; uncomputed, invalid stress and undefined direction NaN")
            del intensity
            valid = validity[0] & computed
            _add_turb("stress_valid", "1", 1, _dtcc_order(valid.view(np.uint8)),
                      "Current covariance validity, encoded 0/1; finite lambda_min >= "
                      "-32 * eps(float32) * max(abs(eigenvalues)); finite zero valid; uncomputed 0; "
                      "independent of capping and mean direction")
            del valid
            if include_physical_k:
                pk = _physical_k(fields.stress, computed_fluid, validity=validity)
                _add_turb("physical_k", "m^2/s^2", 1, _dtcc_order(pk),
                          "Half the final covariance trace; computed, currently valid fluid cells only; "
                          "unusable NaN; calm zero valid; roundoff-sized negative energy clamped to zero")
                del pk
        return grid
