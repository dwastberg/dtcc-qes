"""Phase-level wall-clock benchmarks of the wind solver.

Each config runs in a fresh subprocess (warm-up solves discarded, then
``--repeat`` timed solves), so thread count, the native build and peak memory
are per config. Timings come from the solver's own phase timers
(``result.metadata["timings"]``): city preparation, native preparation,
parameterization initialization, SOR/MGCG sweeps, post-processing.

    python benchmarking/bench.py                       # standard suite
    python benchmarking/bench.py --suite smoke
    python benchmarking/bench.py --suite kernel        # thread scaling, fixed sweeps
    python benchmarking/bench.py --suite ablation --repeat 5
    python benchmarking/bench.py --suite standard --only downtown --label before-x
    python benchmarking/bench.py --package build/bench-variants/foo/package   # A/B a native build

Results go to benchmarking/results/<UTC>_<suite>[_<label>].json; compare two
with compare.py.
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import RESULTS, busy, cpu_busy, host, run_worker, summarise, table, utc_stamp  # noqa: E402
from cases import SUITES, select  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--suite", default="standard", help=f"one of: {', '.join(SUITES)}")
    parser.add_argument("--only", help="run only configs whose name contains this text")
    parser.add_argument("--repeat", type=int, default=3, help="timed solves per config (default 3)")
    parser.add_argument("--warmup", type=int, default=1, help="discarded solves per config (default 1)")
    parser.add_argument("--threads", help="comma-separated OMP_NUM_THREADS values; "
                                          "default: the suite's list, else the OpenMP default")
    parser.add_argument("--package", help="directory to prepend to PYTHONPATH (a staged native build)")
    parser.add_argument("--label", help="free text added to the output file name and record")
    parser.add_argument("--timeout", type=float, default=1800, help="seconds per config")
    parser.add_argument("--list", action="store_true", help="list suites and configs, then exit")
    args = parser.parse_args()

    if args.list:
        for name, suite in SUITES.items():
            print(f"{name}: {suite['description']}")
            for cfg in suite["configs"]:
                print(f"    {cfg['name']}")
        return

    configs = select(args.suite, args.only)
    if args.threads:
        thread_list = [int(t) for t in args.threads.split(",")]
    else:
        thread_list = SUITES[args.suite].get("threads", [None])

    RESULTS.mkdir(exist_ok=True)
    stem = "_".join(filter(None, [utc_stamp(), args.suite, args.label]))
    output = RESULTS / f"{stem}.json"
    record = dict(schema="dtcc-qes-benchmark-v1", suite=args.suite, label=args.label,
                  package=args.package, repeat=args.repeat, warmup=args.warmup, host=host(), runs=[])
    load = cpu_busy()
    if busy(load):
        print(f"warning: {100 * load:.0f}% of the CPUs are busy before starting; timings will be "
              "inflated (configs marked ! in the busy column)")
    print(f"{len(configs)} config(s) x {len(thread_list)} thread setting(s) -> {output}", flush=True)

    with tempfile.TemporaryDirectory(prefix="qes-bench-") as tmp:
        for cfg in configs:
            for threads in thread_list:
                path = Path(tmp) / f"{cfg['name']}-{threads or 'default'}.json"
                print(f"  {cfg['name']} threads={threads or 'default'} ...", end="", flush=True)
                run = run_worker(cfg, path, repeat=args.repeat, warmup=args.warmup, threads=threads,
                                 package=args.package, timeout=args.timeout)
                run.setdefault("config", cfg)
                run["threads"] = threads
                if run["status"] == "ok":
                    run["summary"] = summarise(run["samples"])
                    print(f" {run['summary']['wall_seconds']['median']:.3f} s (median wall)", flush=True)
                else:
                    print(f" {run['status']}", flush=True)
                    for line in run.get("log_tail", []):
                        print("      " + line)
                record["runs"].append(run)
                output.write_text(json.dumps(record, indent=1, default=str))  # partial results survive

    print()
    print(table(record["runs"]))
    ok = [r for r in record["runs"] if r.get("status") == "ok"]
    if ok:
        env = ok[0]["environment"]
        print(f"\nnative: {env['extension']}\n        {env['build_type']}, {env['compiler']}, "
              f"identity {str(env['native_identity'])[:12]}")
    if any(busy(r.get("cpu_busy_before")) for r in ok):
        print("warning: some configs started on a busy machine (!); rerun them before drawing conclusions")
    print(f"\nwrote {output.relative_to(Path.cwd()) if output.is_relative_to(Path.cwd()) else output}")
    if record["host"]["git_dirty"]:
        print("note: working tree has uncommitted changes; record the build you measured")


if __name__ == "__main__":
    main()
