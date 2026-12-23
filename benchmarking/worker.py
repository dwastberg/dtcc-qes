"""Run one benchmark config in this process and write its timings as JSON.

Normally started by bench.py in a fresh subprocess, so that OMP_NUM_THREADS,
the imported native build (PYTHONPATH) and peak memory belong to one config.

    python benchmarking/worker.py --config '{"case": "tower", ...}' --output out.json

``--serve`` is for external samplers (profile_native.py): after building the
city and one warm-up solve the worker prints ``READY <pid>`` and keeps solving
until a line arrives on stdin, so the sampler sees only steady-state solves.
"""
from __future__ import annotations

import argparse
import json
import resource
import select
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cases import DEFAULTS, build_city  # noqa: E402

NATIVE_PHASES = ("preparation_seconds", "initialization_seconds", "workspace_seconds",
                 "rhs_seconds", "sweeps_seconds", "monitoring_seconds", "finalization_seconds",
                 "postprocessing_seconds", "output_transfer_seconds", "native_total_seconds")


def make_kwargs(cfg, bounds):
    from dtcc_qes import wind
    solver = {k: cfg[k] for k in ("precision", "method") if cfg.get(k)}
    if cfg.get("stop"):
        solver["stop"] = cfg["stop"]
    if cfg.get("max_iterations"):
        solver["max_iterations"] = int(cfg["max_iterations"])
    kwargs = dict(resolution=float(cfg["resolution"]), bounds=bounds, terrain="flat",
                  max_cells=200_000_000, solver=wind.Solver(**solver),
                  parameterizations=wind.Parameterizations(**cfg.get("parameterizations", {})))
    if cfg.get("turbulence"):
        kwargs["turbulence"] = wind.Turbulence(mixing_length=cfg["turbulence"])
    return kwargs


def _solve_record(result, wall):
    timings = result.metadata["timings"]
    native = timings.get("native") or {}
    iterations = int(result.diagnostics.iterations)
    cells = int(result.velocity.shape[0] * result.velocity.shape[1] * result.velocity.shape[2])
    record = dict(wall_seconds=wall,
                  public_call_seconds=timings.get("public_call_seconds"),
                  city_preparation_seconds=timings.get("city_preparation_seconds"),
                  iterations=iterations, converged=bool(result.diagnostics.converged),
                  max_divergence=float(result.diagnostics.max_divergence), cells=cells,
                  shape=list(result.velocity.shape[:3]))
    record.update({k: native.get(k) for k in NATIVE_PHASES})
    sweeps = native.get("sweeps_seconds")
    if sweeps and iterations:
        record["ms_per_sweep"] = 1e3 * sweeps / iterations
        record["ns_per_cell_sweep"] = 1e9 * sweeps / (iterations * cells)
    return record


def solve_run(cfg, city, bounds):
    from dtcc_qes import wind
    kwargs = make_kwargs(cfg, bounds)
    start = time.perf_counter()
    result = wind.run(city, speed=cfg["speed"], direction=cfg["direction"], **kwargs)
    return _solve_record(result, time.perf_counter() - start)


def solve_prepared(cfg, city, bounds):
    """prepare() once, then one model.run per direction. Totals plus per-direction records."""
    from dtcc_qes import wind
    kwargs = make_kwargs(cfg, bounds)
    count = int(cfg["directions"])
    start = time.perf_counter()
    with wind.prepare(city, speed=cfg["speed"], direction=cfg["direction"], **kwargs) as model:
        prepare_seconds = time.perf_counter() - start
        runs = []
        for k in range(count):
            t = time.perf_counter()
            result = model.run(speed=cfg["speed"], direction=360.0 * k / count)
            runs.append(_solve_record(result, time.perf_counter() - t) | dict(direction=360.0 * k / count))
        preparation = model.preparation_timings
    total = time.perf_counter() - start
    summed = {key: sum((r.get(key) or 0.0) for r in runs)
              for key in NATIVE_PHASES + ("iterations",)}
    # One-time setup is reported in the same columns as wind.run's phases.
    summed["preparation_seconds"] = preparation.get("native_preparation_seconds")
    cells = runs[0]["cells"]
    sweeps = max(summed["iterations"], 1)
    return dict(wall_seconds=total, prepare_seconds=prepare_seconds,
                city_preparation_seconds=preparation.get("city_preparation_seconds"),
                preparation_timings=preparation, per_direction_wall_seconds=[r["wall_seconds"] for r in runs],
                cells=cells, shape=runs[0]["shape"],
                converged=all(r["converged"] for r in runs), directions=runs, **summed,
                ms_per_sweep=1e3 * summed["sweeps_seconds"] / sweeps,
                ns_per_cell_sweep=1e9 * summed["sweeps_seconds"] / (sweeps * cells))


def solve(cfg, city, bounds):
    return solve_prepared(cfg, city, bounds) if cfg["mode"] == "prepared" else solve_run(cfg, city, bounds)


def peak_rss_bytes():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(rss if sys.platform == "darwin" else rss * 1024)  # bytes on macOS, KiB on Linux


def environment():
    from dtcc_qes import _qes
    import os
    return dict(cpu_backend=getattr(_qes, "cpu_backend", None), build_type=getattr(_qes, "build_type", None),
                compiler=getattr(_qes, "compiler_version", None),
                openmp=getattr(_qes, "openmp_enabled", None),
                native_identity=getattr(_qes, "solver_policy_revision", None),
                extension=_qes.__file__,
                omp_num_threads=os.environ.get("OMP_NUM_THREADS"))


def serve(cfg, city, bounds):
    solve(cfg, city, bounds)  # warm-up outside the sampling window
    print(f"READY {__import__('os').getpid()}", flush=True)
    solves = 0
    while True:
        solve(cfg, city, bounds)
        solves += 1
        if select.select([sys.stdin], [], [], 0)[0]:
            break
    print(f"DONE {solves}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", required=True, help="JSON config (see cases.py)")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--warmup", type=int, default=1)
    parser.add_argument("--serve", action="store_true")
    args = parser.parse_args()
    cfg = dict(DEFAULTS) | json.loads(args.config)

    t = time.perf_counter()
    import dtcc_qes.wind  # noqa: F401
    import_seconds = time.perf_counter() - t
    import logging
    from dtcc_qes._logging import logger
    logger().setLevel(logging.WARNING)  # one info line per solve otherwise
    t = time.perf_counter()
    city, bounds = build_city(cfg["case"])
    city_seconds = time.perf_counter() - t

    if args.serve:
        return serve(cfg, city, bounds)

    warmups = [solve(cfg, city, bounds) for _ in range(args.warmup)]
    samples = [solve(cfg, city, bounds) for _ in range(args.repeat)]
    record = dict(config=cfg, environment=environment(), import_seconds=import_seconds,
                  city_build_seconds=city_seconds, warmup_wall_seconds=[w["wall_seconds"] for w in warmups],
                  samples=samples, peak_rss_bytes=peak_rss_bytes())
    text = json.dumps(record, indent=1, default=str)
    if args.output:
        args.output.write_text(text)
    else:
        print(text)


if __name__ == "__main__":
    main()
