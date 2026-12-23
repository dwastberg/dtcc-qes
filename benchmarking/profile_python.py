"""cProfile one config: where the Python layer spends time.

Native calls appear as single opaque entries (e.g. the runner's ``run``); use
profile_native.py to look inside them. This is for the Python side: city
extraction, footprint cleaning, domain planning, result construction,
sampling and export.

    python benchmarking/profile_python.py --suite smoke --only tower
    python benchmarking/profile_python.py --suite standard --only downtown-2m-turb-wall --sort tottime

Writes results/profiles/<UTC>_<config>.prof (open with ``snakeviz`` or
``python -m pstats``) and prints the top entries.
"""
from __future__ import annotations

import argparse
import cProfile
import io
import pstats
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import RESULTS, utc_stamp  # noqa: E402
from cases import build_city, select  # noqa: E402
from worker import solve  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--suite", default="smoke")
    parser.add_argument("--only", help="config name substring; the first match is profiled")
    parser.add_argument("--sort", default="cumulative", choices=("cumulative", "tottime", "ncalls"))
    parser.add_argument("--top", type=int, default=35)
    parser.add_argument("--include-city", action="store_true",
                        help="also profile building the City object (normally outside the timed region)")
    args = parser.parse_args()
    cfg = select(args.suite, args.only)[0]

    import dtcc_qes.wind  # noqa: F401  (imports outside the profile)
    profiler = cProfile.Profile()
    if args.include_city:
        profiler.enable()
    city, bounds = build_city(cfg["case"])
    solve(cfg, city, bounds)  # warm-up: lazy imports and first-call caches
    profiler.enable()
    solve(cfg, city, bounds)
    profiler.disable()

    out = RESULTS / "profiles"
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"{utc_stamp()}_{cfg['name']}.prof"
    profiler.dump_stats(path)
    stream = io.StringIO()
    pstats.Stats(profiler, stream=stream).strip_dirs().sort_stats(args.sort).print_stats(args.top)
    print(f"config: {cfg}\n")
    print(stream.getvalue())
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
