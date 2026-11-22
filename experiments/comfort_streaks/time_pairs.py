"""Run the six alternating offline 1 m solves and evaluate the median wall-time gate."""
import argparse
import json
import os
from pathlib import Path
from statistics import median
import subprocess
import sys

if __package__:
    from .freeze_inputs import HERE
    from .metrics import check_capture, controls
else:
    from freeze_inputs import HERE
    from metrics import check_capture, controls


def benchmark(out, inputs, threads):
    records = {0.: [], .072: []}
    expected = None
    for pair in range(1, 4):
        for blend in records:
            folder = out / f"pair-{pair}-c{blend:g}"
            folder.mkdir(parents=True, exist_ok=True)
            with (folder / "run.log").open("w") as log:
                subprocess.run([sys.executable, str(HERE / "run_streaks.py"), "--resolution", "1",
                                "--wake-blend", str(blend), "--inputs", str(inputs), "--out", str(folder),
                                "--timing-only"], env={**os.environ, "OMP_NUM_THREADS": str(threads)},
                               stdout=log, stderr=subprocess.STDOUT, check=True)
            meta = check_capture(json.loads((folder / "timing.json").read_text()))
            if meta["wake_blend"] != blend or meta["resolution"] != 1:
                raise ValueError("Invalid timing treatment")
            config = ([meta[key] for key in ("args", "domain", "native_sha256", "input_hashes", "omp_num_threads",
                                              "platform", "machine")], controls(meta))
            if expected is None:
                expected = config
            if config != expected:
                raise ValueError("Changed settings or build in timing matrix")
            records[blend].append({key: meta[key] for key in ("wall_seconds", "parameterization_seconds")})
    seconds = {b: median(row["wall_seconds"] for row in rs) for b, rs in records.items()}
    change = seconds[.072] / seconds[0.] - 1.
    document = dict(threads=threads, input_hashes=meta["input_hashes"], platform=meta["platform"],
                    native_sha256=meta["native_sha256"], runs=records, median_seconds=seconds,
                    relative_change=change, P1="PASS" if change <= .1 else "FAIL")
    (out / "p1.json").write_text(json.dumps(document, indent=2) + "\n")
    print(json.dumps(document, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, default=HERE / "inputs")
    parser.add_argument("--threads", type=int, default=6)
    args = parser.parse_args()
    benchmark(args.out, args.inputs, args.threads)
