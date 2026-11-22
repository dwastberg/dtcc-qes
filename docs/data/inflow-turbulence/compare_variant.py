"""Compare the P1b variant runs with the baseline runs (TRANSPORT_FIELD_PLAN.md P1b acceptance).

    .venv/bin/python docs/data/inflow-turbulence/compare_variant.py BASELINE_RUNS VARIANT_RUNS [--out FILE]
    .venv/bin/python docs/data/inflow-turbulence/compare_variant.py BEFORE_RUNS AFTER_RUNS --identical

``--identical`` pairs runs of the same name (the default settings before and after the native edit) and
requires velocity and every stored k (probes, planes, k profile) to be bit-identical.

BASELINE_RUNS and VARIANT_RUNS are run caches (``<output-root>/runs`` or an archive's ``runs``). Runs are
paired by name: the variant name is the baseline name plus ``-turbinflow``. For every pair it checks:

- velocity bit-identical: the probe velocities and every stored plane velocity (QES-Turb is a
  post-processor, so the P1b options must not touch the wind);
- the k change: median k_variant / k_baseline at the probes.

The K_T = sqrt(|U|^2 + 2k)/U_ref scores against the measurements are in the two validation summaries
(``K_scalar`` rows), which run_full_validation.py writes for each output root.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "validation"))


def records(runs: Path) -> dict:
    out = {}
    for path in runs.glob("*/*.json"):
        record = json.loads(path.read_text())
        out[record["name"]] = (path, record)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("baseline", type=Path)
    ap.add_argument("variant", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--identical", action="store_true")
    args = ap.parse_args(argv)
    base, var = records(args.baseline), records(args.variant)
    lines, failures = [], 0
    lines.append(f"{'run':<58} {'velocity':<10} {'k ratio p50':>11} {'p10':>6} {'p90':>6}")
    for name in sorted(var):
        if not args.identical and not name.endswith("-turbinflow"):
            continue
        pair = base.get(name if args.identical else name.removesuffix("-turbinflow"))
        if pair is None:
            lines.append(f"{name:<58} no baseline run")
            failures += 1
            continue
        (bp, b), (vp, v) = pair, var[name]
        same = np.array_equal(np.array(b["probes"]["velocity"], float), np.array(v["probes"]["velocity"], float),
                              equal_nan=True)
        with np.load(bp.with_suffix(".npz")) as ba, np.load(vp.with_suffix(".npz")) as va:
            for key in ba.files:
                checked = key.endswith("velocity") or (args.identical and (key == "k" or key.startswith(("k_", "centre_k"))))
                if checked:
                    same &= key in va.files and np.array_equal(ba[key], va[key], equal_nan=True)
        if args.identical:
            same &= np.array_equal(np.array(b["probes"].get("k", []), float), np.array(v["probes"].get("k", []), float),
                                   equal_nan=True)
        failures += not same
        kb, kv = np.array(b["probes"].get("k", []), float), np.array(v["probes"].get("k", []), float)
        ok = np.isfinite(kb) & np.isfinite(kv) & (kb > 0)
        r = kv[ok] / kb[ok] if ok.any() else np.array([np.nan])
        lines.append(f"{name:<58} {'identical' if same else 'DIFFERS':<10} {np.median(r):>11.3f} "
                     f"{np.percentile(r, 10):>6.3f} {np.percentile(r, 90):>6.3f}")
    what = "velocity and k" if args.identical else "velocity"
    lines.append(f"{what} check over {sum(1 for l in lines[1:] if 'identical' in l or 'DIFFERS' in l)} runs: "
                 f"{'passed' if not failures else f'{failures} failures'}")
    text = "\n".join(lines)
    print(text)
    if args.out:
        args.out.write_text(text + "\n")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
