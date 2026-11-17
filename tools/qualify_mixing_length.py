"""Compare prepared-geometry export cost and simulation parity in two builds.

Run --record in separate processes with each build on PYTHONPATH, then compare
the records. Repeats include one discarded warmup. Use an otherwise idle host;
these timings are measurements, not a performance acceptance threshold.
"""

import argparse
from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
import statistics
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))


def digest(values):
    a = np.ascontiguousarray(values)
    return dict(shape=list(a.shape), dtype=str(a.dtype), sha256=hashlib.sha256(a.tobytes()).hexdigest())


def cases():
    from dtcc_qes import wind
    from fixtures.cases import FLAT, ONE_BUILDING, Building, Grid
    from fixtures.cities import city_case

    def block(index, x, y, width, depth, height):
        return Building(index, ((x, y), (x, y+depth), (x+width, y+depth), (x+width, y)), height)

    edge = replace(ONE_BUILDING, grid=Grid(20, 20, 20, 2), buildings=(block(0, 4, 16, 8, 8, 10),))
    canopy = replace(ONE_BUILDING, grid=Grid(200, 200, 30, 2), buildings=tuple(
        block(j*6+i, 50+i*(100/3), 50+j*(100/3), 20, 20, 10) for j in range(6) for i in range(6)))
    for name, spec in (("empty", FLAT), ("edge", edge), ("stretched", edge), ("canopy", canopy)):
        source, condition, options, _ = city_case(spec)
        if name == "stretched":
            options.update(bounds=(0, 0, 0, 40, 40, 56),
                           vertical_grid=wind.VerticalGrid.from_faces(np.r_[np.arange(0, 14, 2), 16, 22, 32, 40, 48, 56]))
        if name == "canopy":
            options["footprints"] = wind.Footprints(min_detail=.1, exposed_faces=True)
        yield name, source, condition["profile"], options


def record(path, repeats):
    from dtcc_qes import _qes, wind

    has_export = hasattr(_qes.WindRunner, "mixing_length")
    rows = {}
    for name, source, profile, options in cases():
        timings = {k: [] for k in ("wind_only_prepare", "turbulence_prepare", "turbulence_one_step")}
        if has_export:
            timings.update({k: [] for k in ("geometry_prepare", "geometry_first_export", "geometry_cached_export")})
        for iteration in range(repeats+1):
            with wind.prepare(source, profile, **options) as model:
                prep = model.preparation_timings["total_seconds"]
                if iteration:
                    timings["wind_only_prepare"].append(prep)
                if has_export:
                    first = model.mixing_length()
                    again = model.mixing_length()
                    assert not first.metadata["geometry_reused"] and again.metadata["geometry_reused"]
                    np.testing.assert_array_equal(first.values, again.values)
                    if iteration:
                        timings["geometry_prepare"].append(prep)
                        timings["geometry_first_export"].append(first.metadata["timings"]["total_seconds"])
                        timings["geometry_cached_export"].append(again.metadata["timings"]["total_seconds"])
            with wind.prepare(source, profile, **options, turbulence=wind.Turbulence("wall_distance"),
                              solver=wind.Solver(stop="fixed", max_iterations=1, precision="float64")) as model:
                prep = model.preparation_timings["total_seconds"]
                start = time.perf_counter()
                result = model.run(profile)
                solve = time.perf_counter()-start
                if iteration:
                    timings["turbulence_prepare"].append(prep)
                    timings["turbulence_one_step"].append(solve)
                if has_export:
                    reused = model.mixing_length()
                    assert reused.metadata["geometry_reused"]
                    np.testing.assert_array_equal(first.values, reused.values)
            if iteration == repeats:
                t = result.turbulence
                row = dict(timings_seconds=timings,
                           median_seconds={k: statistics.median(v) for k, v in timings.items()},
                           simulation={k: digest(getattr(result, k)) for k in ("velocity", "cell_flags", "x", "y", "z", "z_faces")},
                           turbulence={k: digest(getattr(t, k)) for k in ("stress", "tke", "co_eps", "mixing_length", "computed", "capped", "stress_valid")},
                           diagnostics=asdict(result.diagnostics))
                if has_export:
                    fluid = ~np.isin(result.cell_flags, (0, 2))
                    np.testing.assert_array_equal(first.fluid, fluid)
                    np.testing.assert_array_equal(first.values[t.computed], t.mixing_length[t.computed])
                    assert np.isfinite(first.values[fluid]).all() and np.all(first.values[fluid] >= 0)
                    assert np.isnan(first.values[~fluid]).all()
                    row["export"] = dict(fluid_cells=int(fluid.sum()),
                        additional_cells=int((fluid & ~t.computed).sum()),
                        complete=True, exact_interior_parity=True, values=digest(first.values))
                rows[name] = row
        print(f"Measured {name}", flush=True)
    result = dict(schema="mixing-length-qualification-v1", native_identity=_qes.solver_policy_revision,
                  module_sha256=hashlib.sha256(Path(_qes.__file__).read_bytes()).hexdigest(),
                  openmp=_qes.openmp_enabled, repeats=repeats, has_export=has_export, rows=rows)
    with path.open("x") as stream:
        json.dump(result, stream, indent=2)


def compare(before, after, output):
    baseline, candidate = (json.loads(p.read_text()) for p in (before, after))
    assert candidate["has_export"]
    assert baseline["rows"].keys() == candidate["rows"].keys()
    rows = {}
    for name, previous in baseline["rows"].items():
        current = candidate["rows"][name]
        for field in ("simulation", "turbulence", "diagnostics"):
            assert previous[field] == current[field], (name, field)
        old, new = previous["median_seconds"], current["median_seconds"]
        rows[name] = dict(simulation_exact_parity=True, export=current["export"],
            baseline_medians=old, candidate_medians=new,
            old_prepare_plus_one_step=old["turbulence_prepare"]+old["turbulence_one_step"],
            new_prepare_plus_export=new["geometry_prepare"]+new["geometry_first_export"])
    with output.open("x") as stream:
        json.dump(dict(passed=True, baseline=str(before), candidate=str(after), rows=rows,
                       timing_scope="single-host sequential measurements; medians of separate phases; no performance threshold"), stream, indent=2)
    print(f"Exact simulation parity and full-domain support passed: {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--record", type=Path)
    mode.add_argument("--compare", nargs=2, type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--repeats", type=int, default=7)
    args = parser.parse_args()
    if args.record:
        if args.repeats < 1:
            parser.error("repeats must be positive")
        record(args.record, args.repeats)
    else:
        if args.output is None:
            parser.error("--compare needs --output")
        compare(*args.compare, args.output)
