"""Trace the southeast gaps in the saved flat-ground demo at 10 m."""

import csv
import json
from itertools import product

import numpy as np
from dtcc_qes import wind

from case import ROOT, case_id, flat_city
from solvers import qes_profile

PROBE = (320020, 6397842)
# Approximate centres of the four long buildings in west-to-east order.
CENTRES = [(319964, 6397821), (319997, 6397833), (320033, 6397846), (320070, 6397853)]
RUNS = {
    "default": {},
    "no canyon": dict(street_canyon=0),
    "no upwind cavity": dict(upwind_cavity=0),
    "no sidewall": dict(sidewall=0),
    "no rooftop": dict(rooftop=0),
    "no diffusion": dict(edge_diffusion=0),
    "no district background": dict(district_background=False),
    "no tall buildings": dict(tall_buildings=0),
    "canyon end fade": dict(canyon_end_fade=True),
    "wake and canyon": dict(
        wake=2,
        upwind_cavity=0,
        rooftop=0,
        street_canyon=1,
        sidewall=0,
        tall_buildings=0,
        district_background=False,
        edge_diffusion=0,
    ),
    "wake alone": dict(
        wake=2,
        upwind_cavity=0,
        rooftop=0,
        street_canyon=0,
        sidewall=0,
        tall_buildings=0,
        district_background=False,
        edge_diffusion=0,
    ),
    "projection alone": dict(wake=0, upwind_cavity=0, rooftop=0, street_canyon=0, sidewall=0),
}


def gap_ids(case, x, y):
    """Bracket probes between facing walls along the approximate row axis."""
    from shapely.geometry import Polygon, Point
    from shapely import contains_xy

    buildings = [Polygon(b["rings"][0]) for b in case["buildings"]]
    blocks = [next(b for b in buildings if b.contains(Point(c))) for c in CENTRES]
    # Rotate to a common frame with the row along the first axis. Use each
    # pair's convex hull within their shared length, trimming 2 m at both ends.
    # Shared fluid coverage below excludes the building interiors.
    rotation = np.array([[3.0, -1.0], [1.0, 3.0]]) / np.sqrt(10)
    xy = np.stack((x, y), axis=-1) @ rotation
    rotated = [Polygon(np.asarray(b.exterior.coords) @ rotation) for b in blocks]
    ids = np.zeros(x.shape, dtype=int)
    for k, (left, right) in enumerate(zip(rotated, rotated[1:]), 1):
        region = left.union(right).convex_hull
        low = max(b.bounds[1] for b in (left, right)) + 2.0
        high = min(b.bounds[3] for b in (left, right)) - 2.0
        inside = contains_xy(region, xy[..., 0], xy[..., 1]) & (xy[..., 1] >= low) & (xy[..., 1] <= high)
        ids[inside] = k
    return ids


def trace(case, points, settings):
    # All report coordinates and the 10 m target are grid faces. Equal
    # weights on the eight adjacent centres reproduce the report sampling.
    relative = points - case["domain"][:3]
    assert np.array_equal(relative, relative.astype(int))
    corners = relative[:, None, :].astype(int) + np.array(list(product([-1, 0], repeat=3)))
    cells, inverse = np.unique(corners.reshape(-1, 3), axis=0, return_inverse=True)
    solver = wind.Solver(raise_on_failure=True)
    with wind.prepare(
        flat_city(case),
        qes_profile(case),
        resolution=1.0,
        bounds=tuple(case["domain"]),
        terrain=case["domain"][2],
        footprints=wind.Footprints(fallback="tallest"),
        height_policy="allow_estimated",
        solver=solver,
        parameterizations=wind.Parameterizations(**settings),
    ) as model:
        condition = wind._native_condition(model._prepared.domain["profile"])
        raw = model._runner._solve_experiment(
            condition, wind._native_solver(solver), cells=cells.tolist()
        )
        if not raw["diagnostics"]["converged"]:
            raise RuntimeError(f"Unconverged solve for {settings}")
        e = raw["experiment"]
        indices = inverse.reshape(-1, 8)
        flags = e["stage_flags"][:, indices]
        assert not np.isin(flags[-1], [0, 2]).any()
        uv = e["stage_velocity"][:, indices, :2].mean(axis=2, dtype=float)
        return e["stages"], uv, flags


def compare(runs, filename):
    directory = ROOT / "output"
    case = json.loads((directory / "case.json").read_text())
    with np.load(directory / "planes.npz") as planes:
        assert str(planes["case_id"]) == case_id(case)
        h = planes["heights"].tolist().index(10.0)
        x, y = np.meshgrid(planes["x"], planes["y"])
        gaps = gap_ids(case, x, y)
        use = (gaps > 0) & (planes["coverage"][h] == 3)
        groups = gaps[use]
        points = np.column_stack((x[use], y[use], np.full(use.sum(), 10.0)))
        (probe,) = np.flatnonzero(np.all(points[:, :2] == PROBE, axis=1))
        sim = planes["sim_uv"][h][use]
        saved = planes["qes_uv"][h][use]

    print("Probe", PROBE, "at 10 m. West fraction uses all shared probes, including calm.")
    rows = []

    def record(run, stage, v):
        row = dict(
            run=run,
            stage=stage,
            probe_u=v[probe, 0],
            probe_v=v[probe, 1],
            mean_u=v[:, 0].mean(),
            mean_v=v[:, 1].mean(),
            west_pct=100 * np.mean(v[:, 0] < 0),
            vector_rmse=np.sqrt(np.mean(np.sum((v - sim) ** 2, axis=1))),
        )
        for k in range(1, 4):
            row[f"gap{k}_west_pct"] = 100 * np.mean(v[groups == k, 0] < 0)
        rows.append(row)
        print(run, stage, *[f"{a:.3f}" for a in list(row.values())[2:]], flush=True)

    print("Gap counts west to east", np.bincount(groups)[1:])
    record("dtcc-sim", "export", sim)
    for run, settings in runs:
        stages, uv, flags = trace(case, points, settings)
        if run == "default":
            np.testing.assert_allclose(uv[-1], saved, atol=1.0e-6, rtol=0.0)
            for stage, values, codes in zip(stages, uv, flags):
                print(
                    stage,
                    np.unique(codes[probe], return_counts=True),
                    np.unique(codes, return_counts=True),
                )
                record(run, stage, values)
        else:
            record(run, "canyon", uv[stages.index("canyon")])
            record(run, stages[-1], uv[-1])
    with (directory / filename).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    compare(RUNS.items(), "gap-attribution.csv")
