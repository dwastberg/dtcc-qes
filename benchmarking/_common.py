"""Shared helpers: host description, worker subprocesses, statistics, tables."""
from __future__ import annotations

import json
import os
import platform
import re
import statistics
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = HERE / "results"
WORKER = HERE / "worker.py"

# Metrics summarised per config, in display order: (key, header, scale, format).
METRICS = [
    ("wall_seconds", "wall s", 1, "{:.3f}"),
    ("city_preparation_seconds", "city s", 1, "{:.3f}"),
    ("preparation_seconds", "prep s", 1, "{:.3f}"),
    ("initialization_seconds", "init s", 1, "{:.3f}"),
    ("sweeps_seconds", "sweeps s", 1, "{:.3f}"),
    ("postprocessing_seconds", "post s", 1, "{:.3f}"),
    ("iterations", "iters", 1, "{:.0f}"),
    ("ms_per_sweep", "ms/sweep", 1, "{:.2f}"),
    ("ns_per_cell_sweep", "ns/cell·sw", 1, "{:.2f}"),
]

# Comfort mode (the dataset build). "Σ" columns are summed over directions and, with
# several workers, over threads, so they can exceed the wall time of their section.
COMFORT_METRICS = [
    ("wall_seconds", "wall s", 1, "{:.2f}"),
    ("weather_seconds", "weather", 1, "{:.2f}"),
    ("city_preparation_seconds", "city", 1, "{:.2f}"),
    ("native_prepare_seconds", "prep", 1, "{:.2f}"),
    ("directions_wall_seconds", "dirs", 1, "{:.2f}"),
    ("plane_solves_sum_seconds", "solves Σ", 1, "{:.2f}"),
    ("initialization_seconds", "init Σ", 1, "{:.2f}"),
    ("sweeps_seconds", "sweeps Σ", 1, "{:.2f}"),
    ("turbulence_planes_sum_seconds", "turb Σ", 1, "{:.2f}"),
    ("assess_seconds", "assess", 1, "{:.2f}"),
    ("product_seconds", "product", 1, "{:.2f}"),
    ("other_seconds", "other", 1, "{:.2f}"),
    ("workers", "wk", 1, "{:.0f}"),
    ("worker_threads", "thr/wk", 1, "{:.0f}"),
    ("iterations", "iters", 1, "{:.0f}"),
]


def utc_stamp():
    return datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def _run(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT, timeout=10).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None


def host():
    """What the timings depend on, other than the code."""
    if sys.platform == "darwin":
        cpu = _run(["sysctl", "-n", "machdep.cpu.brand_string"])
        perf_cores = _run(["sysctl", "-n", "hw.perflevel0.physicalcpu"])
    else:
        cpu = next((line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                    if line.startswith("model name")), None) if Path("/proc/cpuinfo").exists() else None
        perf_cores = None
    status = _run(["git", "status", "--porcelain", "--untracked-files=no"])
    return dict(utc=datetime.now(timezone.utc).isoformat(), platform=platform.platform(), cpu=cpu,
                logical_cpus=os.cpu_count(), performance_cores=perf_cores, python=sys.version.split()[0],
                git_commit=_run(["git", "rev-parse", "HEAD"]), git_branch=_run(["git", "branch", "--show-current"]),
                git_dirty=bool(status), git_dirty_files=status.splitlines() if status else [])


def cpu_busy():
    """Fraction of all CPUs in use by everything else, sampled over about 1 s.

    Load average is not used: on macOS it decays over minutes and also counts
    waiting threads, so it reads ~12 on an idle 14-core machine after a burst.
    """
    try:
        if sys.platform == "darwin":
            out = subprocess.run(["top", "-l", "2", "-s", "1", "-n", "0"], capture_output=True,
                                 text=True, timeout=10).stdout
            idle = [line for line in out.splitlines() if line.startswith("CPU usage")][-1]
            return 1 - float(re.search(r"([\d.]+)% idle", idle).group(1)) / 100
        if Path("/proc/stat").exists():
            def read():
                values = [int(v) for v in Path("/proc/stat").read_text().split("\n", 1)[0].split()[1:]]
                return values[3] + values[4], sum(values)  # idle + iowait, total
            idle0, total0 = read()
            time.sleep(1)
            idle1, total1 = read()
            return 1 - (idle1 - idle0) / max(total1 - total0, 1)
    except (OSError, subprocess.SubprocessError, IndexError, AttributeError, ValueError):
        pass
    return None


def busy(fraction):
    """True if other work is likely to distort timings. OpenMP barriers are very
    sensitive to oversubscription: sweeps 10x slower have been seen with an
    external burst on a 14-core machine using all 14 threads."""
    return fraction is not None and fraction > 0.15


def worker_env(threads=None, package=None):
    env = dict(os.environ)
    env["OMP_DYNAMIC"] = "FALSE"
    if threads:
        env["OMP_NUM_THREADS"] = str(threads)
    if package:
        # A staged package from build_variant.py shadows the installed build.
        env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(Path(package).resolve()),
                                                         env.get("PYTHONPATH")]))
    return env


def run_worker(cfg, output, *, repeat, warmup, threads=None, package=None, timeout=1800):
    cmd = [sys.executable, str(WORKER), "--config", json.dumps(cfg), "--output", str(output),
           "--repeat", str(repeat), "--warmup", str(warmup)]
    log = output.with_suffix(".log")
    cpu_busy_before = cpu_busy()
    with log.open("w") as stream:
        try:
            subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, check=True, timeout=timeout,
                           env=worker_env(threads, package), cwd=ROOT)
        except subprocess.TimeoutExpired:
            return dict(status="timeout", timeout_seconds=timeout, log=str(log))
        except subprocess.CalledProcessError as error:
            tail = log.read_text().splitlines()[-15:]
            return dict(status="failed", exit_code=error.returncode, log=str(log), log_tail=tail)
    record = json.loads(output.read_text())
    record.update(status="ok", cpu_busy_before=cpu_busy_before)
    return record


def summarise(samples):
    """min / median / max per numeric metric over repeats. Min is the least noisy
    estimate of what the code costs; the spread says how far to trust a difference."""
    out = {}
    keys = {k for s in samples for k, v in s.items() if isinstance(v, (int, float)) and not isinstance(v, bool)}
    for key in sorted(keys):
        values = [s[key] for s in samples if isinstance(s.get(key), (int, float))]
        if values:
            out[key] = dict(min=min(values), median=statistics.median(values), max=max(values), n=len(values))
    return out


def run_key(run):
    return f"{run['config']['name']}@{run.get('threads') or 'default'}"


def table(runs, stat="median", metrics=None):
    if metrics is None:
        comfort = any(r.get("config", {}).get("mode") == "comfort" for r in runs)
        metrics = COMFORT_METRICS if comfort else METRICS
    headers = ["config", "thr", "busy", "cells", "rss MB"] + [h for _, h, _, _ in metrics]
    rows = []
    for run in runs:
        if run.get("status") != "ok":
            rows.append([run["config"]["name"], str(run.get("threads") or "-"), run.get("status", "?")])
            continue
        summary = run["summary"]
        cells = summary.get("cells", {}).get("min")
        load = run.get("cpu_busy_before")
        row = [run["config"]["name"], str(run.get("threads") or "-"),
               "-" if load is None else f"{100 * load:.0f}%{'!' if busy(load) else ''}",
               f"{cells / 1e6:.2f}M" if cells else "-", f"{run['peak_rss_bytes'] / 2**20:.0f}"]
        for key, _, scale, fmt in metrics:
            value = summary.get(key, {}).get(stat)
            row.append(fmt.format(value * scale) if value is not None else "-")
        rows.append(row)
    widths = [max(len(str(r[i])) for r in [headers] + rows if i < len(r)) for i in range(len(headers))]
    lines = ["  ".join(h.rjust(w) if i else h.ljust(w) for i, (h, w) in enumerate(zip(headers, widths)))]
    lines.append("  ".join("-" * w for w in widths))
    for r in rows:
        lines.append("  ".join(str(c).rjust(w) if i else str(c).ljust(w) for i, (c, w) in enumerate(zip(r, widths))))
    return "\n".join(lines)
