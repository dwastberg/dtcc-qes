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
import functools
import json
import os
import resource
import select
import sys
import threading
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


# ---- comfort mode -------------------------------------------------------------------------

COMFORT_SIDE = 250.0  # assessment square (m), as the comfort demo
COMFORT_PERIOD = ("2023-01-01", "2024-01-01")
_stage_seconds: dict[str, float] = {}
_stage_lock = threading.Lock()
_worker_plan: list = []


def _timed(name, fn):
    """Wrap fn so its wall time accumulates in _stage_seconds[name] (summed over threads)."""
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        start = time.perf_counter()
        try:
            return fn(*args, **kwargs)
        finally:
            with _stage_lock:
                _stage_seconds[name] = _stage_seconds.get(name, 0.0) + time.perf_counter() - start
    wrapper.__wrapped_stage__ = name
    return wrapper


def _install_comfort_timers():
    from dtcc_qes import comfort, comfort_dataset as cd, wind
    if getattr(cd._product, "__wrapped_stage__", None):
        return
    for module, attr, name in ((cd, "fetch_climate", "weather"), (cd, "_buffered_city", "city_fetch"),
                               (cd, "prepare_city", "city_prepare"),
                               (cd, "plan_footprint_domain", "domain_plan"),
                               (wind, "_prepared_model", "native_prepare"),
                               (cd, "_directional_assessment_fast", "directional"),
                               (cd, "_extract_turbulence_plane", "turbulence_planes"),
                               (comfort, "gust_equivalent_mean", "gust_equivalent"),
                               (comfort, "assess", "assess"), (cd, "_product", "product"),
                               (cd, "_add_local_comparison", "local_comparison"),
                               (wind.PreparedWindModel, "_run_plane_on_runner", "plane_solves")):
        setattr(module, attr, _timed(name, getattr(module, attr)))
    plan = cd._comfort_worker_plan

    def recorded_plan(cells, n_directions):
        result = plan(cells, n_directions)
        _worker_plan[:] = [cells, *result]
        return result
    cd._comfort_worker_plan = recorded_plan


def comfort_inputs(city):
    """Offline stand-ins for the city and weather datasets, and the assessment bounds.

    The city fetch returns the synthetic buildings whose footprint box meets the
    requested bounds (the real fetch clips to bounds); the weather is one year of
    hourly SMHI-style observations cycling through speeds and directions."""
    import numpy as np
    from dtcc_core.model import Building, City, GeometryType, Point, Surface, TimeSeries, \
        TimeSeriesCollection, Transform
    boxes = []
    for b in city.buildings:
        surface = b.get_geometry(GeometryType.LOD0)
        xy = np.asarray(surface.vertices)[:, :2]
        boxes.append((b, surface, xy.min(axis=0), xy.max(axis=0)))
    low = np.min([box[2] for box in boxes], axis=0)
    high = np.max([box[3] for box in boxes], axis=0)
    centre = (low + high) / 2
    assessment = [float(centre[0] - COMFORT_SIDE / 2), float(centre[1] - COMFORT_SIDE / 2),
                  float(centre[0] + COMFORT_SIDE / 2), float(centre[1] + COMFORT_SIDE / 2)]

    def fetch_city(**kwargs):
        b = list(kwargs["bounds"])
        x0, y0, x1, y1 = (b[0], b[1], b[3], b[4]) if len(b) == 6 else b
        result = City(transform=Transform(srs="EPSG:3006"))
        for b, surface, lo, hi in boxes:
            if lo[0] < x1 and hi[0] > x0 and lo[1] < y1 and hi[1] > y0:
                copy = Building(id=b.id)
                copy.measured_height = b.measured_height
                copy.add_geometry(Surface(vertices=np.asarray(surface.vertices, float).copy()), GeometryType.LOD0)
                result.add_building(copy)
        return result

    times = np.arange(np.datetime64(COMFORT_PERIOD[0], "ns"), np.datetime64(COMFORT_PERIOD[1], "ns"),
                      np.timedelta64(1, "h"))
    location = "smhi:1"
    weather = TimeSeriesCollection(locations={location: dict(station_id=1, station_name="synthetic",
        point=Point(x=float(centre[0]), y=float(centre[1]), z=0.0), elevation=0.0)},
        attributes=dict(source="smhi", retrieval_time="2026-12-23T00:00:00Z"))
    speeds = np.tile([0.5, 2.0, 4.0, 6.0, 8.0, 12.0], len(times) // 6 + 1)[:len(times)]
    for name, values, unit in (("wind_speed", speeds, "m/s"),
                               ("wind_direction", (np.arange(len(times)) * 7.0) % 360.0, "degrees")):
        key = (location, name)
        weather.series[key] = TimeSeries(name=name, times=times, values=values, unit=unit,
                                         association="sample", role="observed")
        weather.series_metadata[key] = dict(height_above_ground_m=10.0, source="smhi",
                                            temporal_semantics="10 minute sample, hourly", quality_available=True)
        weather.observations[key] = {str(t): {"quality": "G", "source_period": "corrected-archive"} for t in times}
    return fetch_city, weather, assessment


_comfort_cache: dict = {}


def solve_comfort(cfg, city, bounds):
    """One qes_wind_comfort build with stage timers; native phases summed over directions."""
    from dtcc_core import datasets
    from dtcc_qes.comfort_dataset import QESWindComfortArgs
    _install_comfort_timers()
    key = id(city)
    if key not in _comfort_cache:
        _comfort_cache.clear()
        _comfort_cache[key] = comfort_inputs(city)
    fetch_city, weather, assessment = _comfort_cache[key]
    datasets.city = fetch_city
    datasets.weather_history = lambda **_: weather
    for name, value in (("DTCC_QES_COMFORT_WORKERS", cfg.get("workers")),
                        ("DTCC_QES_COMFORT_THREADS", cfg.get("worker_threads"))):
        if value is None:
            os.environ.pop(name, None)
        else:
            os.environ[name] = str(value)
    args = QESWindComfortArgs(bounds=assessment, resolution=float(cfg["resolution"]),
                              criterion=cfg["criterion"], start=COMFORT_PERIOD[0], end=COMFORT_PERIOD[1],
                              max_cells=200_000_000)
    _stage_seconds.clear()
    start = time.perf_counter()
    result = datasets.qes_wind_comfort.build(args)
    wall = time.perf_counter() - start
    stages = dict(_stage_seconds)
    step = result.dataset_context.provenance.processing_steps[-1]
    runs = step["directions"]
    setup = step["timings"]["preparation"]
    native = {}
    for run in runs:
        for k, v in (run["timings"].get("native") or {}).items():
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                native[k] = native.get(k, 0.0) + v
    cells, workers, threads = _worker_plan or (None, None, None)
    directional = stages.get("directional", 0.0)
    named = ("weather", "city_fetch", "city_prepare", "domain_plan", "native_prepare", "directional",
             "product", "local_comparison")
    record = dict(wall_seconds=wall, cells=cells, workers=workers, worker_threads=threads,
                  directions_count=len(runs), assessment_samples=int(result.field("valid").values.size),
                  weather_seconds=stages.get("weather"),
                  city_fetch_seconds=stages.get("city_fetch"), city_prepare_seconds=stages.get("city_prepare"),
                  domain_plan_seconds=stages.get("domain_plan"),
                  city_preparation_seconds=sum(stages.get(k, 0.0) for k in ("city_fetch", "city_prepare", "domain_plan")),
                  preparation_seconds=setup.get("native_preparation_seconds"),
                  native_prepare_seconds=stages.get("native_prepare"),
                  # The parallel section: 16 plane solves on the worker pool, before comfort.assess.
                  directions_wall_seconds=directional - stages.get("assess", 0.0),
                  plane_solves_sum_seconds=stages.get("plane_solves"),
                  turbulence_planes_sum_seconds=stages.get("turbulence_planes"),
                  gust_equivalent_sum_seconds=stages.get("gust_equivalent"),
                  assess_seconds=stages.get("assess"), product_seconds=stages.get("product"),
                  local_comparison_seconds=stages.get("local_comparison"),
                  other_seconds=wall - sum(stages.get(k, 0.0) for k in named),
                  iterations=sum(int(r["diagnostics"]["iterations"]) for r in runs),
                  per_direction_public_call_seconds=[r["timings"].get("public_call_seconds") for r in runs])
    for k in NATIVE_PHASES:
        if k != "preparation_seconds":
            record[k] = native.get(k)
    record["native_sum"] = native
    return record


def solve(cfg, city, bounds):
    if cfg["mode"] == "comfort":
        return solve_comfort(cfg, city, bounds)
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
