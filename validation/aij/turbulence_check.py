"""P1a: QES-Turb k in undisturbed cells of the stored building runs."""

import numpy as np
import shapely

from . import compare, inflow, tables

HEIGHT = 2.0
WALL_DISTANCE = 25.0
FETCH_LIMIT = 1000.0


def approach_ratios(arrays, polygons, direction, table):
    """Selected cell ratios, with simulation and table each using their own U_ref².

    Coordinates in the stored plane are global. Keep cells at least 25 m from
    every footprint whose upwind ray has no building within 1000 m. Pool these
    cell ratios across directions before taking the per-state median.
    """
    if not np.isclose(float(arrays["sampled_height"]), HEIGHT, rtol=0, atol=1e-9):
        raise ValueError("The approach turbulence check requires the 2 m plane")
    uref = float(arrays["reference_speed"])
    if not np.isfinite(uref) or uref <= 0:
        raise ValueError("The stored reference speed must be finite and positive")
    x, y = np.meshgrid(arrays["x"], arrays["y"])
    k = np.asarray(arrays["k"], dtype=np.float64)
    if k.shape != x.shape or np.shape(arrays["valid"]) != x.shape:
        raise ValueError("Plane coordinates, k and validity have incompatible shapes")
    xy = np.column_stack([x.ravel(), y.ravel()])
    valid = np.asarray(arrays["valid"], dtype=bool).ravel() & np.isfinite(k.ravel()) & (k.ravel() >= 0)
    candidates = np.flatnonzero(valid)
    if len(polygons):
        tree = shapely.STRtree(polygons)
        points = shapely.points(xy[candidates])
        distance = shapely.distance(points, tree.geometries[tree.nearest(points)])
        candidates = candidates[distance >= WALL_DISTANCE]
    fetch = compare.upwind_fetch(xy[candidates], [direction], polygons, limit=FETCH_LIMIT)[:, 0]
    selected = candidates[fetch == FETCH_LIMIT]
    table_uref = inflow.reference_speed(inflow.measured_profile(table, direction))
    table_k = float(np.interp(np.log(HEIGHT), np.log(table.heights), table.k))
    if not np.isfinite(table_k) or table_k <= 0:
        raise ValueError("The interpolated inflow k must be finite and positive")
    return (k.ravel()[selected] / uref ** 2) / (table_k / table_uref ** 2)


def report_lines(by_resolution, runs):
    """One Flow features line per case/state, including the coarser grid check."""
    lines = []
    for case, state in (("D", "-"), ("E", "before"), ("E", "after")):
        table = tables.load_inflow_d() if case == "D" else tables.load_inflow_e()
        polygons = compare._footprint_polygons(case, state)
        grids = []
        for resolution, records in sorted(by_resolution.items()):
            ratios, directions = [], 0
            for (c, s, _), record in records.items():
                if (c, s) != (case, state):
                    continue
                with np.load(runs / case / f"{record['key']}.npz") as arrays:
                    ratio = approach_ratios(arrays, polygons, record["spec"]["direction"], table)
                ratios.append(ratio)
                directions += 1
            if ratios:
                pooled = np.concatenate(ratios)
                value = f"{np.median(pooled):.3f}" if pooled.size else "n/a"
                grids.append(f"{resolution:g} m {value} (n={pooled.size}, {directions} directions)")
        if grids:
            label = case if state == "-" else f"{case} {state}"
            lines.append(f"{label}  undisturbed approach k ratio (QES-Turb / inflow table, each / U_ref², "
                         f"at {HEIGHT:g} m): " + "; ".join(grids))
    return lines
