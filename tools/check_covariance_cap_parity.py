"""Audit unchanged wind/closure inputs across the existing native case matrix.

Record each package in a separate process. Stress and limiter/validity outcomes
are intentionally separate; native manufactured checks qualify their changes.
"""

import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

from compare_native_builds import native_runs, public_runs


def digest(value):
    a = np.ascontiguousarray(value)
    return dict(shape=list(a.shape), dtype=str(a.dtype), sha256=hashlib.sha256(a.tobytes()).hexdigest())


def record(path):
    from dtcc_qes import _qes
    rows = {}
    for name, result in itertools.chain(public_runs(), native_runs()):
        row = dict(fields={key: digest(result[key]) for key in
                          ("velocity", "cell_flags", "x", "y", "z", "z_faces") if key in result},
                   diagnostics=result["diagnostics"])
        fields = result.get("turbulence")
        if fields is not None:
            computed = fields["computed"] if "computed" in fields else fields["state"] > 0
            bound = float(np.float32(20) * np.float32(fields["friction_velocity"]) * np.float32(fields["friction_velocity"]))
            uncapped = computed & (fields["tke"] < bound)
            row["closure_inputs"] = {key: digest(fields[key]) for key in ("tke", "co_eps", "mixing_length")}
            row["closure_inputs"].update(computed=digest(computed), uncapped_stress=digest(fields["stress"][uncapped]))
            row["stress"] = digest(fields["stress"])
            row["invalid"] = int(np.sum(computed & ~fields["stress_valid"]))
        rows[name] = row
    with path.open("x") as stream:
        json.dump(dict(module=_qes.__file__, identity=_qes.solver_policy_revision,
                       openmp=_qes.openmp_enabled, cases=len(rows), rows=rows), stream, indent=2)
    print(f"Recorded {len(rows)} cases: {path}")


def compare(paths, output):
    base, *others = [json.loads(path.read_text()) for path in paths]
    checks = []
    for path, candidate in zip(paths[1:], others, strict=True):
        assert candidate["rows"].keys() == base["rows"].keys()
        changes = []
        for name, before in base["rows"].items():
            after = candidate["rows"][name]
            for key in ("fields", "diagnostics", "closure_inputs"):
                assert before.get(key) == after.get(key), (path, name, key)
            if "stress" in before:
                if before["stress"] != after["stress"]:
                    changes.append(name)
                assert after["invalid"] <= before["invalid"], (path, name, "lost covariance validity")
        checks.append(dict(path=str(path), identity=candidate["identity"], cases=candidate["cases"],
                           changed_stress_cases=changes, unchanged_wind_and_closure_inputs=True))
    with output.open("x") as stream:
        json.dump(dict(passed=True, baseline=str(paths[0]), checks=checks), stream, indent=2)
    print(f"Unchanged wind/closure parity passed: {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--record", type=Path)
    group.add_argument("--compare", type=Path, nargs="+")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.record:
        record(args.record)
    else:
        if args.output is None or len(args.compare) < 2:
            parser.error("Comparison needs two or more records and --output")
        compare(args.compare, args.output)


if __name__ == "__main__":
    main()
