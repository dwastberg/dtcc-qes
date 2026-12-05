# dtcc-qes

In-memory QES-Winds CPU simulation for DTCC cities, with optional algebraic
turbulence and pedestrian comfort assessment. Wind arrays are float32; the
solver supports float32 and float64 workspaces. GPL-3.0-only.

## Quick start and installation

Python 3.13+, CMake 3.18+ and a C++17 compiler are required. From this checkout:

```sh
uv sync --frozen --group dev
uv run --frozen --no-sync python demo/wind_dataset.py  # fetches a Swedish city section; needs network
```

Until a dtcc-core release includes the APIs used here, dtcc-core comes from its
`dev/qes-updates` branch (the commit is pinned in `uv.lock`). Without uv, install
it first, then build this package from the checkout:

```sh
pip install "dtcc-core @ git+https://github.com/dtcc-platform/dtcc-core.git@dev/qes-updates"
pip install .
```

OpenMP is on by default. On macOS install Homebrew `libomp`; custom installations
can set `OpenMP_ROOT`. Set `-Ccmake.define.DTCC_QES_OPENMP=OFF` during `uv sync`
for a serial build. Both builds use red/black ordering. Keep `uv.lock` for
reproduction; the vendored core, licenses and notices ship in the sdist.

```python
from dtcc_core.model import City
from dtcc_qes import wind

city = City()  # Replace with measured-height LOD0 buildings in a planar metre frame.
bounds = (0, 0, 0, 24, 24, 32)
result = wind.run(city, speed=5, direction=270, bounds=bounds)
sample = result.sample(1.75, method="linear")
volume = result.to_dtcc()
```

Bounds use global coordinates; array coordinates are local to `result.origin`.
Empty cities require bounds. Ground must be flat: use `terrain="flat"` to
explicitly flatten terrain, or a numeric elevation. Rotations and scale
transforms are unsupported. Building parts, holes and contacts require
`footprints=wind.Footprints(...)`; canonical cleaning preserves height steps.
See [building contacts](docs/building-contacts.md).

## Inflow profiles

`speed=` and `direction=` construct `LogProfile` with a 10 m reference and
0.1 m roughness. Directions are meteorological FROM, clockwise from north.
All profile families carry their own reference height and ground roughness.

```python
profile = wind.LogProfile(5, 270, roughness_length=.1)
rotated = profile.with_direction(360)  # Rigid rotation; calm references cannot rotate.
measured = wind.MeasuredProfile([1, 10, 100], [2, 5, 7], direction=270,
    reference_height=10, roughness_length=.1, below="log", above="constant")
u, v = wind.evaluate(measured, [1.5, 10, 20])
restored = wind.profile_from_dict(measured.to_dict())  # schema_version=2
```

`UniformProfile` and `PowerLawProfile` are experimental controls/inputs.
Measured profiles interpolate u/v components in log height by default, with
explicit lower/upper tail policies. Coverage includes every final cell centre.
Turning greater than 45° across layers warns: wakes use roof-level direction.
See [profile conventions and caveats](docs/wind-profiles.md).

## Repeated wind directions

`wind.prepare` snapshots the city and prepares Python geometry and the native
model once. Each `model.run` starts a fresh condition on that fixed model and
returns the same fields and diagnostics as an independent `wind.run` call.

```python
profile = wind.LogProfile(5, 270)
with wind.prepare(city, profile, bounds=bounds) as model:
    samples = [model.run(profile.with_direction(direction)).sample(1.75, method="linear")
               for direction in (0, 90, 180, 270)]
    preparation_seconds = model.preparation_timings["total_seconds"]
```

Pass a profile or both `speed=` and `direction=` to each run. Profiles can
change speed, direction and shape while retaining the preparation reference
height and roughness. A per-run `solver=` overrides the preparation default,
including precision and monitoring. Geometry, grid, cleaning, turbulence and
building parameterizations stay fixed; call `wind.prepare` again to change
them. Editing the original city does not update an existing model.

The context manager releases native storage; `model.close()` is also available
and idempotent. Results and metadata remain independent and usable afterwards.
Concurrent or reentrant run/close calls on one model raise `RuntimeError`.
For long direction series, retain sampled planes rather than every 3D result.
See [timing and lifecycle details](docs/wind-comfort.md#preparing-a-city-once).

## Geometry mixing length without a wind solve

```python
with wind.prepare(city, profile, bounds=bounds) as model:
    length = model.mixing_length(method="wall_distance")
    # length.values[z, y, x] is in metres; length.fluid is its support mask.
    results = [model.run(profile.with_direction(d)) for d in (0, 90, 180, 270)]
```

`MixingLengthField` includes local `x`, `y`, `z`, `z_faces`, `origin`, `crs`,
and `resolution`. Its float32 values cover every physical fluid cell, including
the lateral strips and highest layer; solids are NaN and ghosts are excluded.
The field is independent of wind direction, speed, solver precision and stopping
settings. It works with turbulence disabled and in shallow wind-only domains.
Arrays and metadata are owned, editable, and survive closing the model.

`height` returns 0.4 times terrain-relative height. The default `wall_distance`
uses exposed stair-step faces, limited by terrain-relative height, with the
existing transition back to height between 3H and 3.6H (H is the tallest
voxelized solid above the lowest terrain). It is a **scaled closure length**,
not raw distance to the original building polygons. Domain edges are open.

The calculation is lazy; ordinary wind-only preparation allocates no mixing
length storage. Matching turbulence preparation supplies the same cached
geometry distances. The model retains one method's cache; switching methods
replaces it. Repeated exports copy arrays, so keep the returned field for a
direction series. `length.metadata` records model/native identity, cache reuse,
and computation/total call seconds separately from `model.preparation_timings`.

This export supplies complete geometry input for other closures without a
dummy wind or turbulence solve. It does not extend QES-Turb's computed stress
support or change the mean-wind equations: `result.turbulence.mixing_length`
continues to describe only the cells where turbulence was computed.

## Domains and vertical grids

A six-coordinate bounds tuple may end with `None`: the shared planner then
chooses the top and extends it if turbulence needs more clearance. A numeric
zmax is fixed and checked without extension. `domain["top_requirements"]`
attributes roof clearance, inflow reference, cell count and turbulence margins.

```python
preview = wind.preview_grid(city, bounds=(0, 0, 0, 24, 24, None))
assert preview.domain["inflow"] == "unknown"  # No invented calm inflow.
planned = wind.preview_grid(city, profile, bounds=bounds,
                            vertical_grid=wind.VerticalGrid.auto())
```

`VerticalGrid.from_faces(...)` copies explicit physical faces above ground.
`VerticalGrid.auto()` is `prototype_unvalidated`; it is not a comfort preset.
Diagnostics use the selected profile and interpolate components before speed.
Nonuniform grids cannot be represented by uniform DTCC `VolumeGrid`:
use native arrays/`z_faces`, sampled planes, or a dataset slice.

## Turbulence

```python
turbulent = wind.run(city, profile, bounds=bounds,
    turbulence=wind.Turbulence("height"))  # Or "wall_distance".
```

QES-Turb is algebraic screening, unvalidated for pedestrian gusts. Its
building-derived reference, roughness and displacement differ from the inflow
reference. Arbitrary jets/shear may conflict with its log-law conversion.
`computed`, `capped` and covariance `stress_valid` masks are independent.
Uncomputed floats and unusable derived statistics remain NaN; raw invalid
stress tensors are retained. Vertical sampling interpolates the six stress
components before streamwise projection and preserves invalid contributors.
The horizontal velocity gradient defaults to `horizontal_gradient="fixed_8m"`, an
8 m span that differences one-sided into the open air at walls, so stair-step walls
do not raise k as the grid is refined; `"local"` is the cell-size derivative of
earlier releases. Mean velocities are the same with either.

By default the approach-flow k comes only from local shear. It is too low near the ground for wind-tunnel
inflows, and it grows without bound aloft for non-log profiles; `metadata["turbulence"]["caveats"]` says
so. Two experimental options make it consistent with the inflow. Both are off by default, so default
results are unchanged:

```python
consistent = wind.Turbulence(mixing_length_bound=36.0,           # λ in metres, e.g. 0.09 δ
                             inflow_tke=([2, 10, 40], [0.53, 0.70, 0.74]))  # m and m²/s²; or one number
```

- `mixing_length_bound` bounds the mixing length as κd/(1 + κd/λ) (Blackadar).
- `inflow_tke` floors QES-Turb's k so that ½ tr(stress) is at least the inflow k at that height. The table
  is interpolated linearly in log height. Give it at the run's inflow speed: it scales with speed squared.
- `metadata["turbulence"]["inflow_consistency"]` records both options and the number of floored cells.

## Building parameterizations

```python
tall = wind.Parameterizations(high_rise=1)  # QES codes on top of the default package.
studied = wind.run(city, profile, bounds=bounds, parameterizations=tall)
recorded = wind.Parameterizations.from_dict(studied.metadata["model"]["parameterizations"])
```

The empirical building models set the initial field before mass correction:
`rooftop` (0 none, 1 log profile, 2 vortex), `upwind_cavity` (0 none, 1 Röckle,
2 MVP, 3 HMVP), `street_canyon` (0 none, 1 Röckle with Fackrell), `wake`
(0 none, 1 Röckle, 2 modified Röckle, 3 spreading far wake), `high_rise` (0/1; only buildings at least
twice as tall as their effective length) and `sidewall` (0/1). Rooftop,
street-canyon and sidewall models need `wake > 0`. `wall_roughness` (m) is the
z0 of the sidewall and street-canyon log laws; QES-Turb's wall model uses the
profile's ground roughness instead.

With the default `wake=2` four further settings resolve to a validated default package
that selects itself from the buildings, so there is nothing to choose for a given city:
the tall-building zone (`tall_buildings=1`), edge diffusion (`edge_diffusion=0.072`,
`edge_diffusion_keep_far_wake=True`) and the district background
(`district_background=True`), together with the 8 m turbulence gradient. With another
wake code or `wake_blend` they resolve to off. The package was judged on the full AIJ
campaign: no harm on any case, and a clear gain on the development cases; two accepted
caveats are listed in [validation](docs/validation.md#default-model-package).
`tall_buildings=0, edge_diffusion=0, district_background=False` gives the model of
earlier releases, the only one `pedestrian-v1` qualifies; others report
`unqualified_model_settings`.
`metadata["model"]` keeps the native flag names and the versioned payload.
QES's street-intersection model is not implemented and is not offered. The
dataset interface uses the defaults.

`wake=3` (experimental, opt-in) keeps the code-2 cavity and replaces the far
wake: each building's shadow spreads across the wind and in height, shelters
the buildings behind it and adds a wake turbulence. It returns `result.wake`
(the deficit D and the wake turbulence k_w) and `result.scalar_speed()`,
√(|u|² + 2k) with k = k_inflow (1 − D)² + k_w, what an omnidirectional
anemometer reads. The inflow turbulence defaults to 5.5 u*², with u* fitted to
the profile; pass `inflow_tke=` to override it. `sample` and `sample_points`
carry the same fields. See [the spreading wake](docs/spreading-wake.md).

`wake_blend` (experimental, range 0–0.5) spreads the cavity and far-wake edges
across the wind and tapers their downstream transitions. Positive values require
`wake=2`. The primary experimental value 0.072 comes from a plane mixing-layer
estimate. It missed the prespecified comfort-map and wind-tunnel accuracy gates.
Use the default `wake_blend=0` for comfort maps.

`edge_diffusion` (default 0.072 with `wake=2`, range 0–0.5) spreads the edges of every zone like
a shear layer whose width grows with the distance from the building that started
it (σ = rate × age), and stops at buildings. It cannot be combined with `wake=3`
or `wake_blend`; `edge_diffusion_floor` sets a minimum width in cells. At 0.072
it smooths open-ground steps and makes far-wake edges grid-independent;
`edge_diffusion_keep_far_wake=True` (the default with it) keeps the empirical
far-wake centreline. See [edge diffusion](docs/edge-diffusion.md).

`district_background` (default on with `wake=2`) slows the initial wind below
1.8 times the mean building height where a 200 m neighbourhood is dense (frontal
area index above 0.2); sparse districts are bitwise unchanged. Its roughness was
chosen on AIJ Case E and no validation case lies inside its transition band. See
[the district background](docs/district-background.md).

`canyon_end_fade=True` (experimental, needs `street_canyon=1`) fades the
street-canyon zone into the field it replaced where the canyon ends in open air,
over half the canyon width. Together with edge diffusion it removes most of the
open-ground steps between zones on the demo city. It misses its AIJ Case D
criteria by one or two observations and harms held-out Case C on the full campaign,
so it stays opt-in.

`angle_fade` (degrees; experimental, opt-in; default 0) replaces the on/off
test of the sidewall zone and the upwind cavity at 10° from alignment by a
weight that fades over 10 ± `angle_fade` degrees. `2.5` halves the largest
step of the field between neighbouring wind directions. See
[the angle fade](docs/angle-fade.md).

`tall_buildings=1` (default with `wake=2`; opt-in with `wake=3`) adds a
zone of faster air around a building much taller than its neighbours, from
published speed ratios; with `wake=3` it also combines far-wake deficits by the
root sum of squares. It is a model of `result.scalar_speed()`; the mean flow
direction near a tall building is not reliable with it, and heights must be
full-scale metres. See [tall buildings](docs/tall-buildings.md).

## Solver

`Solver()` stops when the estimated remaining face-velocity error is at most
`1e-3` of the reference speed, with a grid-dependent SOR factor
(`relaxation="grid"`), at most 20,000 sweeps and float32 arithmetic. On the AIJ
cases this takes 150–250 sweeps at 2 m and 325–475 at 1 m
([stop rules](docs/solver-control.md#stop-rules)). `Solver(stop="multiplier_change")` is
the former default exactly: tolerance `1e-4` on the multiplier change, at most
1,000 sweeps, factor 1.78. Stored solver specs without `stop` keep that meaning.
The velocity estimate is numerical evidence, not a mass residual,
grid-independence or physical certificate.

```python
monitor = wind.MonitorSpec((0, 24, 0, 24))
bounded = wind.Solver(max_solve_seconds=2, monitor=monitor)
controlled = wind.run(city, profile, bounds=bounds, solver=bounded)
precise = wind.Solver(precision="float64", tolerance=1e-8, max_iterations=8000)
adaptive = wind.Solver(max_solve_seconds=5, policy="pedestrian-v1",
    monitor=wind.MonitorSpec((0, 80, 0, 80), history_limit=8,
        receptors=tuple(wind.Receptor(f"h{h}", 27, 21, h) for h in (1.5, 1.75))))
```

A budget plus monitor selects bounded mode; adding `pedestrian-v1` requests
adaptive assessment. Eligible adaptive runs use method 1.90. Legacy and bounded
runs can choose another SOR factor (`relaxation=1.9`) and stop rule: the
multiplier change (`stop="multiplier_change"`) or fixed work (`stop="fixed"`);
see [stop rules](docs/solver-control.md#stop-rules). Adaptive qualification requires the supported native build, inflow,
precision, grid, geometry, monitor and thread team. `raise_on_failure=True`
raises for legacy/bounded non-convergence or adaptive unaccepted/not-assessed
output; known exclusions raise before native preparation. Zero completed
sweeps raise `BudgetExhaustedError`; completed-work deadlines return a result
unless failure policy raises. See [solver contract](docs/solver-control.md).

## Combining features and qualification

| Combination | Numerical/model scope |
| --- | --- |
| Any profile + legacy/bounded | Assessment `not_requested` |
| Log + eligible adaptive | `accepted` or `unaccepted`; independent of legacy convergence |
| Non-log, float64 or turbulence + adaptive | `not_assessed`, 1.78 fallback; request remains adaptive |
| Non-default `Parameterizations` + adaptive | `not_assessed` (`unqualified_model_settings`), 1.78 fallback |
| Turbulence with any solver | Unvalidated algebraic screening |
| Automatic vertical grid | Prototype; no qualified comfort preset |

`result.solver` is the authoritative specification, verbatim native record
(or None for legacy) and environment. `result.qualification` is a fresh derived
view; editing that snapshot does not alter execution evidence. Execution,
legacy convergence, four-state assessment, cell validity and model limitations
stay separate. Mean-wind acceptance does not qualify turbulence or gusts.
For A/B comparisons, freeze the full grid, solver method and completed work:
turbulence may otherwise grow the domain.

## Pedestrian comfort

Get a map directly from Swedish assessment bounds and historical weather:

```python
import dtcc_qes
from dtcc_core import datasets

comfort_result = datasets.qes_wind_comfort(bounds=[319920, 6397860, 320000, 6397940])
comfort_result.plot(field_name="comfort")
comfort_result.plot_wind_rose()
```

The default climate is the twelve calendar months ending at the first of the
previous month, exclusive (on 2026-11-16: 2025-10-01 to 2026-10-01 UTC).
Set `start`/`end` or an inclusive `years=(first,last)` pair to override it.
The installed Core `weather_history` dataset supplies paired wind speed/direction
from one SMHI station. `criterion="city_of_london"` adds seasonal and GEM
screening; NEN 8100 is the default. Results include separate safety, validity,
threshold probabilities, weather coverage and provenance. See the
[Dataset policies](docs/wind-comfort-dataset.md) and
[runnable demo](demo/wind_comfort_dataset.py).

For a city and climate already in memory, use the lower-level helpers:

```python
from dtcc_qes import comfort

runs = [wind.run(city, profile.with_direction(d), bounds=bounds) for d in (0, 90)]
assessment = comfort.assess_results(runs, [3, 5, 7], [0, 90, 0], comfort.NEN8100)
```

`assess_results` checks coordinates, frames, references and actual sampled
heights. It preserves per-direction qualification and caveats under
`metadata["runs"]` for mean-only and GEM criteria. For `CITY_OF_LONDON`, providing
`peak_factor` with turbulent results enables GEM screening; no calibrated peak
factor is assumed. Missing GEM yields one mean-only warning. With `wake=3`
results, `speed="scalar"` assesses the scalar speed instead of the mean
vector's magnitude (experimental; not combined with GEM). No weather-station
exposure conversion is implicit: `log_law_transfer` explicitly defaults to a
standard station law and shifted QES target law. See the
[comfort guide and measured class impact](docs/wind-comfort.md).

## DTCC dataset

```python
from dtcc_core import datasets
import dtcc_qes.datasets

plane = datasets.qes_wind(bounds=[0, 0, 24, 24], profile=profile.to_dict(),
    solver=wind.Solver().to_dict(), turbulence=wind.Turbulence().to_dict(),
    product="slice", slice_height=1.75, slice_sampling="linear")
```

Dataset requests fetch/condition a city and fill source courtyards. Four-coordinate
bounds defer top planning. Automatic layers require `product="slice"`.
Turbulent slices export `streamwise_std` (m/s), `turbulence_intensity` (1) and
`stress_valid` (0/1); volumes also retain raw stress and TKE. Requests normalize
profile, solver and turbulence payloads and bind active numerics/policy identities
into cache keys. Time-budgeted runs record `execution_deterministic=False`.
The direct 20M-cell and dataset 200M-cell caps are memory-capacity guards,
not accuracy settings.

## Results and timing scopes

Arrays own their storage. `sample()` returns owned fields; invalid support is
NaN. `speedup` uses the declared profile reference, with NaN for calm inflow.
Exports and datasets store copied qualification snapshots.

`sample_points()` samples arbitrary probes in input order and returns a
`wind.WindPointSample` with `(n, 3)` velocity, `(n,)` speed and validity arrays:

```python
probes = result.sample_points([[6, 8, 1.75], [12, 14, 3]], method="linear")
global_probes = result.sample_points([[6, 8, 1.75]], frame="global")
```

Probe coordinates default to local metres; `frame="global"` uses the result's
CRS and translates grid coordinates by `origin`, including ground elevation.
`points` and `sampled_points` stay in the requested frame. The default
`method="nearest"` selects cell centres, with ties toward lower indices;
`method="linear"` interpolates velocity components on all three axes, including
nonuniform vertical grids, before computing speed. Outside-domain probes and
linear probes outside the centre range return NaN and `valid=False`.
Solid or nonfinite contributing cells also invalidate a probe. Optional stress,
`stress_valid`, `streamwise_std` and `turbulence_intensity` follow the plane
sampler's contributor rules. No CRS reprojection or extrapolation is performed.
Global sampling compares coordinates in float64; the global frame must retain
enough precision to distinguish adjacent cell centres.

`metadata["timings"]` contains `public_call_seconds`, `city_preparation_seconds`
and `native`: public time includes validation, preparation, native execution,
output and cleanup; native totals contain phase timers. Never add parents and
children. Native phases are measured in all execution modes; legacy records
remain None. Dataset preparation excludes upstream fetching;
its direct `wind.run` public-call timer is unavailable.

## Validation and qualification reports

[Validation](docs/validation.md) summarizes what has been checked and where the
evidence is kept. Qualification reports and their data snapshots are historical
evidence: they do not redefine the current API or qualify physical comfort.
[Native requalification](docs/solver-control-requalification.md) describes how a
native change is checked against the frozen solver-policy workers.

## API migration

Changes to default results by version, and how to keep the previous behaviour,
are listed in [CHANGELOG.md](CHANGELOG.md).

| Old spelling/behavior | Current spelling/behavior |
| --- | --- |
| `run(city, u, d)` | `run(city, speed=u, direction=d)` or `run(city, LogProfile(u,d))` |
| Run-level `reference_height`, `roughness_length` | Self-contained profile; all families own roughness |
| `tolerance`, `max_iterations`, `solver_precision` kwargs | `solver=Solver(tolerance=..., max_iterations=..., precision=...)` |
| `SolverControl` | `Solver(max_solve_seconds=..., monitor=..., policy=...)` |
| `raise_on_nonconvergence`, `raise_on_unaccepted` | `Solver(raise_on_failure=True)` |
| `turbulence=True/False` | `Turbulence()` / `None`; dataset uses a versioned payload |
| `result.control`, `metadata["solver_control"]` | `result.solver["record"]`; spec/environment are siblings |
| Exception `.control` | `.record` |
| `profile.reference_at(...)` | `profile.reference` at its declared reference height |
| `evaluate(..., roughness_length=...)` | Roughness on profile; `evaluate(profile, heights)` |
| `metadata["condition"]`, `["effective_condition"]` | `metadata["profile"]["reference"]` and native scalar provenance |
| Dataset `wind_speed`, `wind_direction`, solver scalar fields | `speed`, `direction`, versioned `profile`/`solver`/`turbulence` payloads |
| Profile JSON v1 | v2; move roughness onto every profile payload |
| Preview required/placeholder inflow | Omit inflow for grid-only preview; diagnostics explicitly unknown |
| Numeric top from four dataset coordinates | Shared computed top via six-coordinate bounds ending in None |
| `Solver()`: multiplier change ≤ 1e-4, 1,000 sweeps, ω 1.78 (before 0.1.0b2) | `Solver()` stops on the velocity estimate (1e-3 of the reference speed, `relaxation="grid"`, ≤ 20,000 sweeps); `Solver(stop="multiplier_change")` is the former behavior exactly, and stored specs without `stop` keep it |

Terrain sampling, cut cells, vegetation, transient conditions, CUDA and
independent physical comfort/gust qualification remain outside this work.

Adaptive eligibility can be inspected before allocating native fields:

```python
preview = wind.preview_grid(city, speed=5, direction=270, bounds=bounds, solver=wind.Solver())
print(preview.eligibility)
```

The preview reports `exclusions` in native check order and
`pending_runtime_checks=["actual_thread_team"]`. Adaptive preview requires known
inflow. It makes no acceptance claim. Runtime stores every final exclusion in
`result.solver["record"]["exclusions"]`; qualification reads that record.
See [native requalification](docs/solver-control-requalification.md).

Physical turbulent kinetic energy is available as `result.physical_k` and
`result.sample_points(points, "linear").physical_k` (m²/s²). It is half the
final covariance trace on computed, currently valid fluid cells, with NaN for
unusable values. Calm zero covariance is valid. This differs from
`result.turbulence.tke`, QES internal energy before anisotropy scaling. Use
`result.to_dtcc(include_physical_k=True)` to include it in a DTCC export.

`result.quality_report(sample=probe).summary()` combines recorded solver,
divergence, turbulence and optional sampling evidence. Use `probe =
result.sample_points(points, "linear", diagnostics=True)` to include support
reasons. `report.to_dict()` produces strict JSON with explicit unavailable
reasons; the immutable report neither scans fields nor establishes physical
validation.

Geometry checks are opt-in: `wind.check_geometry(city, result, points=points,
routes=route_pairs, heights=(1.5,))`. Coordinates are local metres; point and
route IDs follow input order. On a `GridPreview`, physical evidence is
available while raster evidence reports `solver_mask_not_prepared`. On a
result, the check compares canonical geometry with the actual solver mask,
reporting false connections, lost spaces, closed passages and resolution
warnings. Unsupported terrain, roof-crossing layers and mask disagreement
remain explicitly unavailable. Limits produce `budget_limited`, never a pass.
The check does not change geometry or certify pedestrian accessibility.

## Development

`pytest` runs the package tests. The tools that build, test and release the
package are listed in [tools/README.md](tools/README.md).

Run the [AIJ wind-tunnel validation](validation/README.md) from a checkout of
`main`. The `develop` branch also holds the experiments, study tools and their
tests (marked `archive`), OpenFOAM comparisons and qualification evidence in
`docs/data`.
