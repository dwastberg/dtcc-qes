"""AIJ parity of the integrated canyon package with the prototype (plan phase 1, step 4).

Runs every AIJ record of the prototype's velocity-2m and velocity-d campaigns with the installed
(integrated) build, for the four settings combinations, and compares the probe velocities with
the prototype's records in output/smooth-vortex/runs. From dtcc-sim-comparison/:

    ../.venv/bin/python integrated_aij.py --validation-dir ../.worktrees/openfoam-slope/validation
"""

import argparse
import csv
from dataclasses import replace
from itertools import groupby
import json
import os
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = HERE / "output" / "smooth-vortex" / "runs"
OUT = HERE / "output" / "integrated-aij.csv"
# Prototype run folder -> (along_street_projection, canyon_vortex)
COMBINATIONS = {
    "original-100": ("legacy", "legacy"),
    "signed-100": ("signed", "legacy"),
    "original-skew25-1x": ("legacy", "closed_loop_v1"),
    "signed-skew25-1x": ("signed", "closed_loop_v1"),
}


def velocities(values):
    return np.array([[np.nan if v is None else v for v in row] for row in values], dtype=float)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--validation-dir", type=Path, default=HERE.parent / "validation")
    parser.add_argument("--modes", nargs="+", default=["velocity-2m", "velocity-d"])
    args = parser.parse_args()
    if "QES_CURL" in os.environ or "GAP_SIGNED_ALONG" in os.environ:
        raise RuntimeError("Clear the prototype environment variables first")
    sys.path.insert(0, str(args.validation_dir.resolve()))
    from aij import runner, sampling
    from dtcc_qes import wind
    import sign_check as sign

    rows = []
    for mode in args.modes:
        for dx, specs in sign.plans(mode):
            for _, group in groupby(specs, key=lambda s: (s.case, s.state)):
                group = list(group)
                for folder, (along, vortex) in COMBINATIONS.items():
                    model = None
                    try:
                        for spec in group:
                            path = RUNS / folder / f"{spec.key}.json"
                            if not path.is_file():
                                continue
                            prototype = json.loads(path.read_text())
                            inputs = runner.inputs(spec)
                            run = dict(inputs["run"])
                            run["parameterizations"] = replace(
                                run["parameterizations"], canyon_vortex=vortex, along_street_projection=along
                            )
                            if model is None:
                                model = wind.prepare(inputs["city"], inputs["profile"], **run)
                            result = model.run(inputs["profile"])
                            sample = sampling.probe_sample(result, inputs["probes"].xyz)["velocity"]
                            reference = velocities(prototype["probes"]["velocity"])
                            sample = np.asarray(sample, dtype=float)
                            if not np.array_equal(np.isfinite(sample), np.isfinite(reference)):
                                raise RuntimeError(f"{spec.name} {folder}: the sampled probes differ")
                            finite = np.isfinite(reference)
                            circulation = result.metadata.get("canyon_circulation", {})
                            loops = (prototype.get("curl") or {}).get("loops", "")
                            rows.append(dict(
                                mode=mode, dx=dx, case=spec.case, name=spec.name, combination=folder,
                                converged=result.diagnostics.converged,
                                max_abs=float(np.abs(sample - reference)[finite].max()) if finite.any() else 0.0,
                                identical=bool(np.array_equal(sample[finite], reference[finite])),
                                prototype_loops=loops, integrated_loops=circulation.get("loops", ""),
                                seconds=sum(circulation.get(k, 0.0) for k in
                                            ("filter_seconds", "limit_seconds", "accumulate_seconds")),
                            ))
                            print({k: rows[-1][k] for k in ("mode", "name", "combination", "max_abs",
                                                            "prototype_loops", "integrated_loops")}, flush=True)
                            del result
                    finally:
                        if model is not None:
                            model.close()
    with OUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    worst = max(rows, key=lambda r: r["max_abs"])
    loops = sum(str(r["prototype_loops"]) != "" and float(r["prototype_loops"]) != r["integrated_loops"] for r in rows)
    print(f"{len(rows)} records; {sum(r['identical'] for r in rows)} identical; "
          f"largest difference {worst['max_abs']:.3g} m/s ({worst['name']} {worst['combination']}); "
          f"{loops} loop-count mismatches. Saved {OUT}", flush=True)


if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    main()
