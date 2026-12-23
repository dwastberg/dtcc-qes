"""Benchmark workloads: cities, run configurations and named suites.

A *config* is a plain JSON-serialisable dict, so it can be passed to a worker
subprocess and stored next to its timings. Keys:

    name               unique label within a suite
    case               a city from CITIES
    resolution         horizontal cell size (m)
    speed, direction   inflow (m/s, degrees from north)
    mode               "run" (wind.run per repeat), "prepared"
                       (wind.prepare once, then model.run for each direction) or
                       "comfort" (the qes_wind_comfort dataset build, offline; see below)
    directions         number of evenly spaced directions in "prepared" mode
    turbulence         None, "height" or "wall_distance"
    precision          "float32" or "float64"
    stop               None (the Solver default rule) or "fixed"
    max_iterations     None (rule default) or a sweep count
    method             "mgcg" (the library default) or "sor"
    parameterizations  keyword arguments for wind.Parameterizations
    criterion          "comfort" mode: "nen8100" (mean wind) or "lawson_2019" (adds QES-Turb
                       gusts and the local-gradient comparison, as the comfort demo)
    workers            "comfort" mode: DTCC_QES_COMFORT_WORKERS (None = the library's plan)
    worker_threads     "comfort" mode: DTCC_QES_COMFORT_THREADS (None = the library's plan)

"comfort" mode runs the whole dataset build (weather adaptation, buffered city,
footprints, 16 directions, comfort statistics, product) with the city and
weather fetches replaced by the synthetic case and a synthetic year of hourly
wind, over a 250 m square at the centre of the buildings. Solver settings
(method, precision, ...) do not apply: the dataset chooses them.

Cities are deterministic and synthetic (tools/urban_wind_cases.py), so that
timings are comparable across machines and code versions without fetching data.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

DEFAULTS = dict(resolution=2.0, speed=5.0, direction=270.0, mode="run", directions=16,
                turbulence=None, precision="float32", stop=None, max_iterations=None,
                method="mgcg", parameterizations={}, criterion="lawson_2019", workers=None,
                worker_threads=None)

# name -> description. "tower" is a 4-building toy for smoke tests; the rest are
# the urban morphologies of tools/urban_wind_cases.py (42–160 buildings, 560–640 m).
CITIES = {
    "tower": "four 12 m blocks, one 24 m tower; 112 m domain",
    "perimeter_neighbourhood": "16 perimeter blocks, 160 frontages, courtyards",
    "mixed_downtown": "25 mixed-use blocks, 97 footprints, 42-72 m towers",
    "slab_estate": "36 rotated slabs, open space",
    "industrial_residential": "warehouses, housing rows, slabs",
}


def build_city(name):
    """Return (dtcc City, bounds tuple) for a named case."""
    if name == "tower":
        from run_auto_grid_controls import make_city, rectangles
        return make_city(rectangles("tower")), (-40.0, -40.0, 0.0, 120.0, 120.0, 64.0)
    from urban_wind_cases import city, make_case
    case = make_case(name)
    return city(case), tuple(float(v) for v in case["bounds"])


def config(name, **overrides):
    unknown = set(overrides) - set(DEFAULTS) - {"case"}
    if unknown:
        raise ValueError(f"Unknown config keys: {sorted(unknown)}")
    return dict(DEFAULTS, name=name, **overrides)


def _all_threads():
    return os.cpu_count() or 1


SUITES = {
    # Seconds. Checks the harness end to end.
    "smoke": dict(
        description="Tiny cases to check the harness",
        configs=[config("tower-2m", case="tower"),
                 config("downtown-4m", case="mixed_downtown", resolution=4.0)]),

    # The default model on every morphology at 2 m, plus the main options on one.
    "standard": dict(
        description="Default model on four morphologies at 2 m; options on mixed_downtown",
        configs=[config(f"{c}-2m", case=c, resolution=2.0)
                 for c in ("perimeter_neighbourhood", "mixed_downtown", "slab_estate",
                           "industrial_residential")]
        + [config("downtown-2m-turb-height", case="mixed_downtown", turbulence="height"),
           config("downtown-2m-turb-wall", case="mixed_downtown", turbulence="wall_distance"),
           config("downtown-2m-float64", case="mixed_downtown", precision="float64"),
           config("downtown-2m-sor", case="mixed_downtown", method="sor"),
           config("downtown-1m", case="mixed_downtown", resolution=1.0),
           config("downtown-1m-sor", case="mixed_downtown", resolution=1.0, method="sor")]),

    # How each phase scales with cell count (≈8x per halving of resolution).
    "resolution": dict(
        description="mixed_downtown at 4, 2 and 1 m",
        configs=[config(f"downtown-{r:g}m", case="mixed_downtown", resolution=r)
                 for r in (4.0, 2.0, 1.0)]),

    # SOR kernel throughput independent of the stop rule: exactly 200 sweeps.
    # Run with --threads 1,2,4,8,... to get OpenMP scaling.
    "kernel": dict(
        description="Fixed 200 SOR sweeps on mixed_downtown at 2 m (use with --threads)",
        configs=[config("downtown-2m-fixed200", case="mixed_downtown", method="sor",
                        stop="fixed", max_iterations=200),
                 config("downtown-2m-fixed200-f64", case="mixed_downtown", method="sor",
                        stop="fixed", max_iterations=200, precision="float64")],
        threads=[1, 2, 4, 8, _all_threads()]),

    # The solver part of the comfort workflow: prepare once, solve 16 full volumes
    # one after another (the comfort suite runs the dataset itself).
    "directions": dict(
        description="Prepared model, 16 directions, mixed_downtown at 2 m",
        configs=[config("downtown-2m-16dir", case="mixed_downtown", mode="prepared"),
                 config("downtown-2m-16dir-turb", case="mixed_downtown", mode="prepared",
                        turbulence="height"),
                 config("downtown-2m-16dir-sor", case="mixed_downtown", mode="prepared",
                        method="sor")]),

    # The comfort dataset end to end. perimeter_neighbourhood (28 m roofs) gets the
    # same buffered domain as the comfort demo: 250 m + 2 x 140 m buffer, 570 x 570 x 105 at 1 m.
    "comfort": dict(
        description="qes_wind_comfort dataset build, offline, 250 m assessment square",
        configs=[config("comfort-perimeter-2m", case="perimeter_neighbourhood", mode="comfort"),
                 config("comfort-perimeter-2m-nen8100", case="perimeter_neighbourhood", mode="comfort",
                        criterion="nen8100"),
                 config("comfort-perimeter-1m", case="perimeter_neighbourhood", mode="comfort",
                        resolution=1.0)]),

    # The comfort worker pool: workers x threads per worker on 14 threads.
    "comfort_workers": dict(
        description="comfort dataset with fixed worker plans (workers x threads)",
        configs=[config(f"comfort-perimeter-{r:g}m-w{w}x{t}", case="perimeter_neighbourhood", mode="comfort",
                        resolution=r, workers=w, worker_threads=t)
                 for r, plans in ((2.0, ((1, 14), (2, 7), (4, 3), (4, 4), (7, 2), (14, 1))),
                                  (1.0, ((1, 14), (2, 7), (4, 3), (4, 4), (7, 2))))
                 for w, t in plans]),

    # Cost of each building parameterization, by switching it off.
    # Initialization time differences attribute cost; sweep counts also change,
    # because the initial field changes.
    "ablation": dict(
        description="mixed_downtown 2 m with one parameterization off at a time",
        configs=[config("default", case="mixed_downtown"),
                 config("no-rooftop", case="mixed_downtown", parameterizations=dict(rooftop=0)),
                 config("no-upwind-cavity", case="mixed_downtown",
                        parameterizations=dict(upwind_cavity=0)),
                 config("no-street-canyon", case="mixed_downtown",
                        parameterizations=dict(street_canyon=0)),
                 config("no-sidewall", case="mixed_downtown", parameterizations=dict(sidewall=0)),
                 # The default package members (parameterizations.py _PACKAGE).
                 config("no-edge-diffusion", case="mixed_downtown",
                        parameterizations=dict(edge_diffusion=0.0)),
                 config("no-district-background", case="mixed_downtown",
                        parameterizations=dict(district_background=False)),
                 config("no-tall-buildings", case="mixed_downtown",
                        parameterizations=dict(tall_buildings=0)),
                 config("wake-3", case="mixed_downtown", parameterizations=dict(wake=3)),
                 config("none", case="mixed_downtown",
                        parameterizations=dict(rooftop=0, upwind_cavity=0, street_canyon=0,
                                               sidewall=0, wake=0))]),
}


def select(suite, only=None):
    """Configs of a suite, optionally filtered by a substring of their name."""
    if suite not in SUITES:
        raise SystemExit(f"Unknown suite {suite!r}; choose from {', '.join(SUITES)}")
    configs = SUITES[suite]["configs"]
    if only:
        configs = [c for c in configs if only in c["name"]]
        if not configs:
            raise SystemExit(f"No config in suite {suite!r} matches {only!r}")
    return configs
