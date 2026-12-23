"""Compare two bench.py result files, config by config.

    python benchmarking/compare.py results/A.json results/B.json
    python benchmarking/compare.py A.json B.json --stat median --threshold 0.05

For each config present in both, prints B/A for every phase. A change is
flagged only when it exceeds both ``--threshold`` and the run-to-run spread
((max - min) / median of either side), so noise is not reported as a change.
Iteration counts are shown because a different initial field or stop rule
changes sweep time without changing the kernel; compare ms/sweep for the kernel.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import COMFORT_METRICS, METRICS, run_key  # noqa: E402


def spread(entry):
    return (entry["max"] - entry["min"]) / entry["median"] if entry["median"] else 0.0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--stat", default="min", choices=("min", "median"),
                        help="statistic to compare (default min: least sensitive to background load)")
    parser.add_argument("--threshold", type=float, default=0.03, help="relative change to report (default 3%%)")
    args = parser.parse_args()

    a, b = (json.loads(p.read_text()) for p in (args.baseline, args.candidate))
    for label, rec in (("A", a), ("B", b)):
        h = rec["host"]
        print(f"{label}: {rec['suite']} {rec.get('label') or ''} commit {str(h['git_commit'])[:10]}"
              f"{' (dirty)' if h['git_dirty'] else ''} {h['cpu']} package={rec.get('package')}")
    if a["host"]["cpu"] != b["host"]["cpu"]:
        print("warning: different CPUs; ratios mix hardware and code")

    runs_a = {run_key(r): r for r in a["runs"] if r.get("status") == "ok"}
    runs_b = {run_key(r): r for r in b["runs"] if r.get("status") == "ok"}
    common = [k for k in runs_a if k in runs_b]
    if not common:
        raise SystemExit("No configs in common")

    comfort = any(runs_a[k]["config"].get("mode") == "comfort" for k in common)
    metrics = [m for m in COMFORT_METRICS if m[0] not in ("workers", "worker_threads")] if comfort else METRICS
    print(f"\nratio B/A of the {args.stat}; * = beyond threshold and noise\n")
    width = max(len(k) for k in common)
    print("config".ljust(width) + "".join(h.rjust(12) for _, h, _, _ in metrics))
    for key in common:
        sa, sb = runs_a[key]["summary"], runs_b[key]["summary"]
        cells = []
        for metric, _, _, _ in metrics:
            if metric not in sa or metric not in sb or not sa[metric][args.stat]:
                cells.append("-".rjust(12))
                continue
            ratio = sb[metric][args.stat] / sa[metric][args.stat]
            noise = max(spread(sa[metric]), spread(sb[metric]))
            flag = "*" if abs(ratio - 1) > max(args.threshold, noise) and metric != "iterations" else " "
            cells.append(f"{ratio:.3f}{flag}".rjust(12))
        print(key.ljust(width) + "".join(cells))
    missing = sorted(set(runs_a) ^ set(runs_b))
    if missing:
        print(f"\nonly in one file: {', '.join(missing)}")


if __name__ == "__main__":
    main()
