"""Offline sampling, statistics and horizontal wind maps. Requires no solver."""

import csv

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from case import case_id, save_npz


def grid_axis(low, high, spacing):
    edges = np.linspace(low, high, int(np.ceil((high - low) / spacing)) + 1)
    return (edges[1:] + edges[:-1]) / 2


def sample_qes(volume, x, y, heights, components=2):
    axes = tuple(volume[key] for key in ("z", "y", "x"))
    velocity = volume["velocity"]
    uv = velocity[..., :components]
    usable = volume["fluid"] & np.isfinite(velocity).all(axis=-1)
    options = dict(bounds_error=False, fill_value=np.nan)
    field = RegularGridInterpolator(axes, np.where(usable[..., None], uv, 0), **options)
    # Any positive contribution from a solid invalidates the probe. Test the
    # interpolated invalid weight against zero, including exact centre hits.
    invalid_weight = RegularGridInterpolator(axes, (~usable).astype(np.float32), **options)
    points = np.stack(np.meshgrid(heights, y, x, indexing="ij"), axis=-1)
    sampled = field(points)
    sampled[invalid_weight(points) != 0] = np.nan
    return sampled


def sample_sim(volume, x, y, heights, ground, components=2):
    """Probe only the original fluid tetrahedra, preserving building voids."""
    vertices, cells = volume["vertices"], volume["cells"]
    velocity = volume["velocity"][:, :components]
    corners = vertices[cells]
    lower, upper = corners.min(axis=1), corners.max(axis=1)
    sampled = np.full((len(heights), len(y), len(x), components), np.nan)
    for plane, height in zip(sampled, heights):
        z = ground + height
        active = np.flatnonzero((lower[:, 2] <= z) & (upper[:, 2] >= z))
        for index in active:
            # Search only the rectangular patch covered by this tetrahedron.
            x0, x1 = x.searchsorted(lower[index, 0]), x.searchsorted(upper[index, 0], side="right")
            y0, y1 = y.searchsorted(lower[index, 1]), y.searchsorted(upper[index, 1], side="right")
            if x0 == x1 or y0 == y1:
                continue
            xx, yy = np.meshgrid(x[x0:x1], y[y0:y1])
            origin = corners[index, 0]
            offsets = np.stack(
                (xx - origin[0], yy - origin[1], np.full_like(xx, z - origin[2])), axis=-1
            )
            basis = corners[index, 1:] - origin
            weights = np.linalg.solve(basis.T, offsets.reshape(-1, 3).T).T
            weights = np.column_stack((1 - weights.sum(axis=1), weights))
            inside = np.all(weights >= -1.0e-10, axis=1)
            patch = plane[y0:y1, x0:x1]
            patch[inside.reshape(xx.shape)] = weights[inside] @ velocity[cells[index]]
    return sampled


def direction_from(uv):
    """Meteorological degrees clockwise from grid north, for non-calm vectors."""
    return np.degrees(np.arctan2(-uv[..., 0], -uv[..., 1])) % 360.0


def compare_plane(qes, sim, calm, area):
    qs, ss = np.linalg.norm(qes, axis=-1), np.linalg.norm(sim, axis=-1)
    qvalid, svalid = np.isfinite(qs), np.isfinite(ss)
    shared = qvalid & svalid
    moving = shared & (qs >= calm) & (ss >= calm) & (qs > 0) & (ss > 0)
    delta = np.where(shared, qs - ss, np.nan)
    rotation = (direction_from(qes) - direction_from(sim) + 180.0) % 360.0 - 180.0
    rotation = np.where(moving, rotation, np.nan)
    coverage = qvalid.astype(np.uint8) + 2 * svalid.astype(np.uint8)
    angles = np.abs(rotation[moving])
    summary = dict(
        shared_points=int(shared.sum()),
        shared_area_m2=area * shared.sum(),
        shared_fraction=shared.mean(),
        direction_points=int(moving.sum()),
        direction_fraction_of_shared=moving.sum() / shared.sum() if shared.any() else np.nan,
        speed_bias_m_s=delta[shared].mean() if shared.any() else np.nan,
        speed_mae_m_s=np.abs(delta[shared]).mean() if shared.any() else np.nan,
        median_abs_direction_deg=np.median(angles) if angles.size else np.nan,
        p90_abs_direction_deg=np.percentile(angles, 90) if angles.size else np.nan,
    )
    return delta, rotation, coverage, summary


def plot_page(pdf, case, x, y, height, qes, sim, delta, rotation, coverage, calm):
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.figure import Figure
    from matplotlib.ticker import ScalarFormatter

    xmin, ymin, xmax, ymax = case["roi"]
    fig = Figure(figsize=(14, 8), layout="constrained")
    axes = fig.subplots(2, 3)
    fig.suptitle(f"Horizontal wind at {height:g} m above flat ground")
    extent = (xmin, xmax, ymin, ymax)
    speeds = [np.linalg.norm(uv, axis=-1) for uv in (qes, sim)]
    vmax = max(0.1, *(speed.max(where=np.isfinite(speed), initial=0.0) for speed in speeds))
    for ax, uv, speed, name in zip(axes[0, :2], (qes, sim), speeds, ("QES", "dtcc-sim")):
        img = ax.imshow(speed, origin="lower", extent=extent, vmin=0, vmax=vmax, interpolation="nearest")
        stride = max(1, int(np.ceil(max(len(y), len(x)) / 18)))
        section = np.s_[::stride, ::stride]
        vectors = np.where(((speed >= calm) & (speed > 0))[..., None], uv, np.nan)[section]
        ax.quiver(
            x[::stride],
            y[::stride],
            vectors[..., 0],
            vectors[..., 1],
            angles="xy",
            scale_units="inches",
            scale=vmax * 4,
            color="white",
            pivot="middle",
        )
        ax.set_title(f"{name} speed and flow direction")
        fig.colorbar(img, ax=ax, label="m/s")
    diffmax = max(0.01, np.abs(delta).max(where=np.isfinite(delta), initial=0.0))
    for ax, values, vmax, label, unit in (
        (axes[0, 2], delta, diffmax, "Speed difference, QES − dtcc-sim", "m/s"),
        (axes[1, 0], rotation, 180, "Direction difference, QES − dtcc-sim", "degrees clockwise"),
    ):
        img = ax.imshow(
            values,
            origin="lower",
            extent=extent,
            vmin=-vmax,
            vmax=vmax,
            cmap="RdBu_r",
            interpolation="nearest",
        )
        ax.set_title(label)
        fig.colorbar(img, ax=ax, label=unit)
    cmap = ListedColormap(["#dedede", "#da8900", "#6586b9", "#2a725c"])
    img = axes[1, 1].imshow(
        coverage,
        origin="lower",
        extent=extent,
        cmap=cmap,
        norm=BoundaryNorm(np.arange(5) - 0.5, 4),
        interpolation="nearest",
    )
    axes[1, 1].set_title("Valid sampling support")
    bar = fig.colorbar(img, ax=axes[1, 1], ticks=range(4))
    bar.set_ticklabels(["Neither", "QES only", "Sim only", "Both"])
    axes[1, 2].remove()
    for ax in axes.flat[:-1]:
        for solid in case["buildings"]:
            if solid["height"] >= height:
                for ring in solid["rings"]:
                    closed = np.array([*ring, ring[0]])
                    ax.plot(*closed.T, color="black", linewidth=0.4, alpha=0.65)
        ax.set(xlim=(xmin, xmax), ylim=(ymin, ymax), xlabel="Easting (m)", ylabel="Northing (m)")
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(ScalarFormatter(useOffset=True))
            axis.get_major_formatter().set_scientific(False)
    pdf.savefig(fig)


def write_report(case, directory, heights, spacing, calm):
    from matplotlib.backends.backend_pdf import PdfPages

    heights = np.asarray(heights, dtype=float)
    depth = case["domain"][5] - case["domain"][2]
    if not np.all(np.isfinite(heights) & (heights > 0) & (heights < depth)):
        raise ValueError(f"Heights must lie between ground and the {depth:g} m domain top.")
    if not np.isfinite(spacing) or spacing <= 0 or not np.isfinite(calm) or calm < 0:
        raise ValueError("Spacing must be positive and the calm threshold nonnegative (both finite).")
    xmin, ymin, xmax, ymax = case["roi"]
    x, y = grid_axis(xmin, xmax, spacing), grid_axis(ymin, ymax, spacing)
    area = (xmax - xmin) * (ymax - ymin) / (len(x) * len(y))
    samples = []
    for model in ("qes", "sim"):
        path = directory / f"{model}.npz"
        if not path.is_file():
            raise FileNotFoundError(f"Missing {path}. Run the {model} command first.")
        with np.load(path, allow_pickle=False) as volume:
            if str(volume["case_id"]) != case_id(case):
                raise ValueError(f"{path} came from a different case. Regenerate it.")
            if model == "qes":
                samples.append(sample_qes(volume, x, y, heights))
            else:
                samples.append(sample_sim(volume, x, y, heights, case["domain"][2]))
    rows, differences, rotations, masks = [], [], [], []
    with PdfPages(directory / "planes.pdf") as pdf:
        for h, q, s in zip(heights, *samples):
            delta, angle, coverage, stats = compare_plane(q, s, calm, area)
            plot_page(pdf, case, x, y, h, q, s, delta, angle, coverage, calm)
            rows.append(dict(height_m=h, **stats))
            differences.append(delta)
            rotations.append(angle)
            masks.append(coverage)
    with (directory / "summary.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    save_npz(
        directory / "planes.npz",
        case_id=case_id(case),
        heights=heights,
        x=x,
        y=y,
        qes_uv=samples[0],
        sim_uv=samples[1],
        delta_speed=differences,
        delta_direction_deg=rotations,
        coverage=masks,
        calm_m_s=calm,
    )
