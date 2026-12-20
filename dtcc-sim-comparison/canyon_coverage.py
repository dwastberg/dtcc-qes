"""Phase 5, step 1: where the production canyon search applies a canyon, per wind direction.

``demo``: for the flat demo's three southeast gaps and all 16 comfort directions, record:
- the share of fluid cells below the lower roof that carry the canyon flag (6);
- the upwind block's wake length Lr, which bounds the search along the wind;
- the perpendicular gap width W and the along-wind distance W / |cos(obliquity)|;
- how often the upwind block's search ended in each rejection.

``aij``: for every AIJ case and direction at 2 m, and Case D at 1 m, whether each probe
sits in a canyon cell or within 2 m of one at its level. Phase 2 uses the Case D rows.

Runs the installed production build; no experimental extension. Canyon flags are set
before the solve, so they do not depend on convergence. From the repository root:

    .venv/bin/python dtcc-sim-comparison/canyon_coverage.py demo
    .venv/bin/python dtcc-sim-comparison/canyon_coverage.py aij --validation-dir .worktrees/openfoam-slope/validation
"""

import argparse
from collections import Counter
import csv
from itertools import groupby
import json
import math
from pathlib import Path
import sys

import numpy as np

import reference_cases as rc
from case import ROOT, flat_city
from gap_attribution import CENTRES, gap_ids
from solvers import qes_profile

CANYON = 6
DIRECTIONS = tuple(22.5 * k for k in range(16))
PEDESTRIAN = 3.0  # m; upper edge of the pedestrian band
OUT = ROOT / "output" / "canyon-coverage"
SEARCH = "legacy"  # --canyon-search; street_axis_v1 is phase 5 (flags only, no wake-length trace)


def suffix():
    return "" if SEARCH == "legacy" else f"-{SEARCH}"


def parameterizations(base=None):
    from dataclasses import replace
    from dtcc_qes import wind
    return replace(base or wind.Parameterizations(), canyon_search=SEARCH)


def blocks(model, case):
    """QES building index, world polygon and height of each gap block, west to east.

    QES footprints use their own local frame, so blocks are matched by source ID
    and measured on the case polygons.
    """
    from shapely.geometry import Point, Polygon

    polygons = [Polygon(b["rings"][0]) for b in case["buildings"]]
    solids = model._prepared.footprints.solids
    found = []
    for centre in CENTRES:
        source = next(k for k, polygon in enumerate(polygons) if polygon.contains(Point(centre)))
        index = next(i for i, s in enumerate(solids) if f"solid-{source}" in s.source_ids)
        found.append(dict(index=index, polygon=polygons[source], height=float(solids[index].height)))
    return found


def wake_lengths(model, case, indices):
    """Lr and the incident direction per traced building, from the canyon decision trace."""
    from dtcc_qes import wind

    solver = wind.Solver(max_solve_seconds=600, checkpoint_interval=50,
                         monitor=wind.MonitorSpec((130, 230, 30, 110), heights=(1.75, 5, 10)))
    condition = wind._native_condition(model._prepared.domain["profile"])
    lengths = {}
    for index in indices:
        raw = model._runner._solve_trace(
            condition,
            wind._native_solver(solver),
            cells=[(1, 1, 1)],
            control=solver._native((0, 0, 0), case["crs"]),
            building_frames=False,
            canyon_buildings=[index],
            maximum_decisions=100000,
        )
        trace = raw["trace"]
        for event, actor, values in zip(trace["canyon_events"], trace["canyon_actors"], trace["canyon_values"]):
            if event == "incident" and int(actor) == index:
                lengths[index] = dict(lr=float(values[6]), incident_rad=float(values[5]))
        codes = Counter(e for e, a in zip(trace["canyon_events"], trace["canyon_actors"]) if int(a) == index)
        outcomes = {c: n for c, n in codes.items() if c.endswith("_reject") or c in ("qualified", "search_bounds")}
        lengths.setdefault(index, {})["outcomes"] = ";".join(f"{c}={n}" for c, n in sorted(outcomes.items()))
    return lengths


def demo():
    from dtcc_qes import wind

    base = json.loads((ROOT / "output" / "case.json").read_text())
    rows = []
    for direction in DIRECTIONS:
        case = rc.demo_case(base, direction)
        # One preparation per direction, so the trace sees this direction's inflow.
        with wind.prepare(
            flat_city(case),
            qes_profile(case),
            resolution=1.0,
            bounds=tuple(case["domain"]),
            terrain=case["domain"][2],
            footprints=wind.Footprints(fallback="tallest"),
            height_policy="allow_estimated",
            solver=wind.Solver(raise_on_failure=True),
            turbulence=wind.Turbulence(),
            parameterizations=parameterizations(),
        ) as model:
            gap_blocks = blocks(model, case)
            origin = np.asarray(model._prepared.origin, float)
            result = model.run(qes_profile(case))
            if not result.diagnostics.converged:
                raise RuntimeError(f"Unconverged at {direction}")
            # The read-only trace refuses research settings; Lr only explains the legacy search.
            lengths = wake_lengths(model, case, [b["index"] for b in gap_blocks]) if SEARCH == "legacy" else {}
        widths = [a["polygon"].distance(b["polygon"]) for a, b in zip(gap_blocks, gap_blocks[1:])]
        roofs = [min(a["height"], b["height"]) for a, b in zip(gap_blocks, gap_blocks[1:])]
        x = result.x + origin[0]
        y = result.y + origin[1]
        xx, yy = np.meshgrid(x, y)
        gaps = gap_ids(case, xx, yy)
        canyon = np.asarray(result.cell_flags) == CANYON
        fluid = ~np.asarray(result.solid_mask)
        total = int(canyon.sum())
        obliquity = rc.obliquity(direction)
        toward = np.radians((direction + 180.0) % 360.0)
        flow = np.array([np.sin(toward), np.cos(toward)])
        normal_component = float(flow @ np.asarray(rc.DEMO_NORMAL))
        for k in (1, 2, 3):
            mask = gaps == k

            def share(levels):
                cells = fluid[levels][:, mask]
                return float(canyon[levels][:, mask][cells].mean()) if cells.any() else np.nan

            upwind = gap_blocks[k - 1] if normal_component > 0 else gap_blocks[k]
            lr = lengths.get(upwind["index"], {}).get("lr", np.nan)
            cosine = abs(np.cos(np.radians(obliquity)))
            along = widths[k - 1] / cosine if cosine > 1e-6 else np.inf
            rows.append(dict(
                direction=direction, obliquity_deg=round(obliquity, 1), gap=k,
                width_m=round(widths[k - 1], 2), roof_m=round(roofs[k - 1], 2),
                along_wind_distance_m=round(along, 2), upwind_block=upwind["index"],
                lr_m=round(lr, 2), reaches=bool(lr >= along),
                search_outcomes=lengths.get(upwind["index"], {}).get("outcomes", ""),
                canyon_share_below_roof=round(share(result.z < roofs[k - 1]), 3),
                canyon_share_pedestrian=round(share(result.z < PEDESTRIAN), 3),
                canyon_cells_domain=total,
            ))
        print(direction, [(r["gap"], r["canyon_share_below_roof"], r["lr_m"], r["along_wind_distance_m"])
                          for r in rows[-3:]], total, flush=True)
    write(OUT / f"demo{suffix()}.csv", rows)


def aij():
    from dtcc_qes import wind
    from aij import runner
    import sign_check as sign

    probe_rows, summary_rows = [], []
    for dx, specs in sign.plans("full"):
        for (case_name, _), group in groupby(specs, key=lambda s: (s.case, s.state)):
            if dx < 2 and case_name != "D":
                continue
            model = None
            try:
                for spec in group:
                    args = runner.inputs(spec)
                    run = dict(args["run"])
                    run["parameterizations"] = parameterizations(run["parameterizations"])
                    args = dict(args, run=run)
                    if model is None:
                        model = wind.prepare(args["city"], args["profile"], **args["run"])
                    result = model.run(args["profile"])
                    flags = np.asarray(result.cell_flags)
                    origin = np.asarray(result.origin, float)
                    axes = (result.x + origin[0], result.y + origin[1], result.z + origin[2])
                    xyz = np.asarray(args["probes"].xyz, float)
                    i, j, k = (np.abs(axis[None, :] - xyz[:, [d]]).argmin(1) for d, axis in enumerate(axes))
                    reach = max(1, math.ceil(2.0 / dx))
                    canyon = flags == CANYON
                    inside = canyon[k, j, i]
                    near = np.array([
                        canyon[kk, max(jj - reach, 0):jj + reach + 1, max(ii - reach, 0):ii + reach + 1].any()
                        for ii, jj, kk in zip(i, j, k)
                    ])
                    common = dict(dx=dx, case=spec.case, state=spec.state, label=spec.label, direction=spec.direction)
                    for probe, a, b in zip(args["probes"].ids, inside, near):
                        probe_rows.append(dict(common, probe=probe, in_canyon=bool(a), within_2m=bool(b)))
                    summary_rows.append(dict(common, probes=len(xyz), in_canyon=int(inside.sum()),
                                             within_2m=int(near.sum()), canyon_cells_domain=int(canyon.sum())))
                    print(dx, spec.case, spec.state, spec.label, int(inside.sum()), int(near.sum()), len(xyz), flush=True)
                    del result
            finally:
                if model is not None:
                    model.close()
    write(OUT / f"aij-probes{suffix()}.csv", probe_rows)
    write(OUT / f"aij-summary{suffix()}.csv", summary_rows)


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print("Saved", path)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("task", choices=("demo", "aij"))
    parser.add_argument("--validation-dir", type=Path, default=ROOT.parent / "validation")
    parser.add_argument("--canyon-search", choices=("legacy", "street_axis_v1"), default="legacy")
    args = parser.parse_args()
    global SEARCH
    SEARCH = args.canyon_search
    sys.path.insert(0, str(args.validation_dir.resolve()))
    demo() if args.task == "demo" else aij()


if __name__ == "__main__":
    main()
