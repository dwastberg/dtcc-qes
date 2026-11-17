"""Record production stopping on the three audited cities without recalibration.

Run once per isolated package using PYTHONPATH (see compare_native_builds.stage_package).
Requires the preserved local research/momentum inputs and validation datasets.
This tool never writes those inputs; output must be a fresh directory.
"""

import argparse
from dataclasses import asdict
import gc
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--spectral", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    from dtcc_qes import _qes, wind
    assert Path(_qes.__file__).resolve().is_relative_to(args.package.resolve())
    sys.path.insert(0, str(ROOT / "research/momentum"))
    from audit_baselines import MANIFEST, population, records
    from run_covariance_pilot import TARGETS, digest, field_summary, save
    from aij import runner, sampling
    from aij.runspec import RunSpec

    manifest = json.loads(MANIFEST.read_text())
    assert digest(MANIFEST) == "e9f098cb3347fd2107d87523f0f7e255c704a6431ac6b19d6fb257dbfc1e009c"
    sources = list(records(manifest))
    summary = dict(module=str(_qes.__file__), module_sha256=digest(Path(_qes.__file__)),
                   native_identity=_qes.solver_policy_revision, rows=[])
    for target, key in TARGETS.items():
        (source, stored), = [(source, record) for res, model, source, record in sources
                            if (res, model, record["spec"]["case"], record["spec"]["state"], record["spec"]["label"]) == key]
        inputs = runner.inputs(RunSpec.from_dict(stored["spec"]))
        _, required = population(stored, manifest)
        with wind.prepare(inputs["city"], inputs["profile"], **inputs["run"]) as prepared:
            for precision in ("float32", "float64"):
                for stop in ("velocity", "multiplier_change", "fixed"):
                    settings = dict(precision=precision, stop=stop)
                    if stop == "fixed":
                        settings["max_iterations"] = 64
                    solver = wind.Solver(**settings)
                    name = f"{target}-{precision}-{stop}"
                    print(name, flush=True)
                    started = perf_counter()
                    result = prepared.run(inputs["profile"], solver=solver)
                    elapsed = perf_counter() - started
                    sample = sampling.probe_sample(result, inputs["probes"].xyz)
                    k = sample["speed"] / inputs["reference_speed"]
                    kt = np.sqrt(sample["speed"]**2 + 2*sample["k"]) / inputs["reference_speed"]
                    field = field_summary(result, args.spectral)
                    row = dict(name=name, source=source, solver=solver.to_dict(),
                               diagnostics=asdict(result.diagnostics), solve_seconds=elapsed,
                               ids=inputs["probes"].ids, required=required, K=k, K_T=kt,
                               method=sample["method"], sampled=sample["sampled"],
                               missing_K_T_ids=np.asarray(inputs["probes"].ids)[required & ~np.isfinite(kt)],
                               field=field, cap=result.metadata["turbulence"]["cap"])
                    save(args.output / f"{name}.json", row)
                    summary["rows"].append(dict(name=name, sha256=hashlib.sha256((args.output / f"{name}.json").read_bytes()).hexdigest()))
                    del result, sample, row
                    gc.collect()
    save(args.output / "summary.json", summary)


if __name__ == "__main__":
    main()
