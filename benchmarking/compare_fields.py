"""Compare the wind fields of solver settings against a tightly converged reference.

The default solves (SOR and MGCG, each with the default velocity stop rule) are
compared with a float64 MGCG solve run to its arithmetic floor, the best
available approximation to the exact solution of the same discrete problem.
The building models, grid and inflow are identical, so every difference is
solver error.

    python benchmarking/compare_fields.py                          # mixed_downtown, 2 m and 1 m
    python benchmarking/compare_fields.py --case tower --resolution 2

Per arm and resolution it reports, over fluid cells and on the 1.75 m pedestrian
plane: the vector difference |Δu| from the reference relative to the inflow
speed (rms, p95, p99, max), the speed difference, and the difference from
the other arm. Results go to results/<UTC>_fields_<case>.json.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import RESULTS, host, utc_stamp  # noqa: E402
from cases import build_city  # noqa: E402

PEDESTRIAN = 1.75  # m


def arms():
    from dtcc_qes import wind
    return {
        "sor": wind.Solver(),
        "mgcg": wind.Solver(method="mgcg"),
        # Reference: float64 MGCG, multiplier rule far below reach, so it ends at the
        # arithmetic floor (8 eps ||b||, docs/solver-control.md).
        "reference": wind.Solver(method="mgcg", precision="float64", stop="multiplier_change",
                                 tolerance=1e-14, max_iterations=500),
    }


def solve(city, bounds, resolution, solver, speed):
    from dtcc_qes import wind
    start = time.perf_counter()
    result = wind.run(city, speed=speed, direction=270.0, resolution=resolution, bounds=bounds,
                      terrain="flat", max_cells=200_000_000, solver=solver)
    seconds = time.perf_counter() - start
    fluid = ~result.solid_mask
    plane = result.sample(PEDESTRIAN, method="linear")
    native = result.metadata["timings"]["native"]
    info = dict(wall_seconds=seconds, sweeps_seconds=native["sweeps_seconds"],
                iterations=int(result.diagnostics.iterations), converged=bool(result.diagnostics.converged),
                max_divergence=float(result.diagnostics.max_divergence),
                rms_divergence=float(result.diagnostics.rms_divergence),
                termination=result.qualification["solver"].get("termination_reason"))
    return dict(volume=result.velocity.astype(np.float64), fluid=fluid,
                plane=plane.velocity.astype(np.float64), plane_valid=np.asarray(plane.valid, bool), info=info)


def stats(values):
    values = values[np.isfinite(values)]
    if values.size == 0:
        return None
    return dict(rms=float(np.sqrt(np.mean(values ** 2))), p95=float(np.percentile(values, 95)),
                p99=float(np.percentile(values, 99)), max=float(values.max()), n=int(values.size))


def difference(a, b, speed):
    """Vector and speed differences of a from b, relative to the inflow speed."""
    out = {}
    for where, field, mask in (("volume", "volume", a["fluid"] & b["fluid"]),
                               ("pedestrian", "plane", a["plane_valid"] & b["plane_valid"])):
        ua, ub = a[field][mask], b[field][mask]
        out[where] = dict(vector=stats(np.linalg.norm(ua - ub, axis=-1) / speed),
                          speed=stats(np.abs(np.linalg.norm(ua, axis=-1) - np.linalg.norm(ub, axis=-1)) / speed))
    return out


def fmt(entry):
    return "-" if entry is None else f"rms {entry['rms']:.2e}  p95 {entry['p95']:.2e}  p99 {entry['p99']:.2e}  max {entry['max']:.2e}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", default="mixed_downtown")
    parser.add_argument("--resolution", type=float, action="append", help="repeatable (default: 2 and 1)")
    parser.add_argument("--speed", type=float, default=5.0)
    args = parser.parse_args()
    resolutions = args.resolution or [2.0, 1.0]

    import logging
    from dtcc_qes._logging import logger
    logger().setLevel(logging.ERROR)
    city, bounds = build_city(args.case)
    record = dict(schema="dtcc-qes-field-comparison-v1", case=args.case, speed=args.speed,
                  pedestrian_height=PEDESTRIAN, host=host(), resolutions={})
    output = RESULTS / f"{utc_stamp()}_fields_{args.case}.json"
    RESULTS.mkdir(exist_ok=True)

    for resolution in resolutions:
        solved = {}
        for name, solver in arms().items():
            print(f"{args.case} {resolution:g} m {name} ...", end="", flush=True)
            solved[name] = solve(city, bounds, resolution, solver, args.speed)
            i = solved[name]["info"]
            print(f" {i['iterations']} it, sweeps {i['sweeps_seconds']:.2f} s, max div {i['max_divergence']:.2e}, "
                  f"{i['termination']}", flush=True)
        entry = dict(info={k: v["info"] for k, v in solved.items()},
                     vs_reference={k: difference(solved[k], solved["reference"], args.speed) for k in ("sor", "mgcg")},
                     mgcg_vs_sor=difference(solved["mgcg"], solved["sor"], args.speed))
        record["resolutions"][f"{resolution:g}"] = entry
        output.write_text(json.dumps(record, indent=1))
        print(f"\n{resolution:g} m, differences relative to the inflow speed {args.speed:g} m/s:")
        rows = [(f"sor vs reference", entry["vs_reference"]["sor"]), (f"mgcg vs reference", entry["vs_reference"]["mgcg"]),
                ("mgcg vs sor", entry["mgcg_vs_sor"])]
        for label, diff in rows:
            for where in ("volume", "pedestrian"):
                print(f"  {label:18s} {where:10s} |Δu| {fmt(diff[where]['vector'])}")
                print(f"  {'':18s} {'':10s} Δ|u| {fmt(diff[where]['speed'])}")
        print()
    print(f"wrote {output}")


if __name__ == "__main__":
    main()
