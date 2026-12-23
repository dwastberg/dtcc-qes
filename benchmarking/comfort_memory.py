"""Peak memory of one comfort build, sampled while it runs.

Peak RSS (bench.py's peak_rss_bytes) understates savings on macOS, where freed pages stay
resident until the system wants them. This samples, every 2 ms, the heap in use (malloc
zone statistics) and the physical footprint the system charges the process. On Linux both
columns are the resident set from /proc.

    .venv/bin/python benchmarking/comfort_memory.py --resolution 1 --workers 4 --threads 3 \
        [--package build/bench-variants/NAME/package]

Pin workers and threads: the library plan depends on free memory.
"""
from __future__ import annotations

import argparse
import ctypes
import os
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
GiB = 2 ** 30


def _probes():
    if sys.platform == "darwin":
        libc = ctypes.CDLL("/usr/lib/libSystem.B.dylib")

        class Zone(ctypes.Structure):
            _fields_ = [("blocks_in_use", ctypes.c_uint), ("size_in_use", ctypes.c_size_t),
                        ("max_size_in_use", ctypes.c_size_t), ("size_allocated", ctypes.c_size_t)]

        class RUsage(ctypes.Structure):  # rusage_info_v2, up to and beyond ri_phys_footprint
            _fields_ = [("uuid", ctypes.c_uint8 * 16)] + [(name, ctypes.c_uint64) for name in (
                "user", "system", "pkg_idle_wkups", "interrupt_wkups", "pageins", "wired", "resident",
                "phys_footprint", "start", "exit", "child_user", "child_system", "child_pkg",
                "child_int", "child_pageins", "child_elapsed", "diskio_r", "diskio_w")]

        def heap():
            z = Zone()
            libc.malloc_zone_statistics(None, ctypes.byref(z))
            return z.size_in_use

        def footprint():
            r = RUsage()
            libc.proc_pid_rusage(os.getpid(), 2, ctypes.byref(r))
            return r.phys_footprint
        return heap, footprint

    page = os.sysconf("SC_PAGE_SIZE")

    def rss():
        with open("/proc/self/statm") as statm:
            return int(statm.read().split()[1]) * page
    return rss, rss


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--resolution", type=float, default=1.0)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--criterion", default="lawson_2019")
    parser.add_argument("--package", help="a staged native build to lead PYTHONPATH")
    args = parser.parse_args()
    if args.package and os.environ.get("_COMFORT_MEMORY_PACKAGE") != args.package:
        # As bench.py: the staged build must lead PYTHONPATH from interpreter start.
        env = dict(os.environ, _COMFORT_MEMORY_PACKAGE=args.package,
                   PYTHONPATH=os.pathsep.join(filter(None, [str(Path(args.package).resolve()),
                                                            os.environ.get("PYTHONPATH")])))
        os.execve(sys.executable, [sys.executable, *sys.argv], env)
    sys.path.insert(0, str(HERE))
    from cases import build_city, config
    import worker

    heap, footprint = _probes()
    cfg = config("memory", case="perimeter_neighbourhood", mode="comfort", resolution=args.resolution,
                 criterion=args.criterion, workers=args.workers, worker_threads=args.threads)
    city, bounds = build_city("perimeter_neighbourhood")
    heap0, footprint0 = heap(), footprint()
    samples, stop = [], threading.Event()

    def sample():
        while not stop.is_set():
            samples.append((heap(), footprint()))
            time.sleep(0.002)
    sampler = threading.Thread(target=sample)
    sampler.start()
    try:
        record = worker.solve_comfort(cfg, city, bounds)
    finally:
        stop.set()
        sampler.join()
    import dtcc_qes._qes as native
    print(f"native: {native.__file__}")
    print(f"{args.resolution:g} m {args.workers}x{args.threads} {args.criterion}: wall {record['wall_seconds']:.2f} s; "
          f"heap peak +{(max(s[0] for s in samples) - heap0) / GiB:.2f} GiB; "
          f"footprint peak {max(s[1] for s in samples) / GiB:.2f} GiB (at start {footprint0 / GiB:.2f})")


if __name__ == "__main__":
    main()
