# dtcc-qes

Use DTCC datasets to map wind around buildings in a Swedish city. For one wind
speed and direction, use `datasets.qes_wind`. For a pedestrian comfort and
safety map based on historical weather, use `datasets.qes_wind_comfort`.
Both fetch building geometry and run the QES-Winds CPU solver on flat ground.

## Map one wind condition

Importing `dtcc_qes` registers both datasets with DTCC Core. Specify the area
as `[xmin, ymin, xmax, ymax]` in SWEREF 99 TM (EPSG:3006), in metres. This
example maps an 80 m square in Gothenburg for a 5 m/s wind from the southwest.
For a new checkout, follow the [installation instructions](#installation).

```python
from dtcc_core import datasets
import dtcc_qes

bounds = [319920, 6397860, 320000, 6397940]
plane = datasets.qes_wind(
    bounds=bounds,
    speed=5.0,             # m/s at 10 m above ground
    direction=225.0,       # direction the wind comes from, clockwise from north
    resolution=2.0,        # solver cell spacing in metres
    product="slice",
    slice_height=1.75,     # metres above flat ground
    slice_sampling="linear",
)
plane.plot(field_name="speedup", presentation=False)
```

The returned DTCC `FieldSlice` contains `speed` in m/s, `velocity`, and
`speedup`, the local speed divided by the reference speed. A speedup of 1.2 in
this example means 6 m/s. The `valid` field identifies samples supported by
fluid cells. Linear sampling interpolates velocity between vertical cell
centres at the requested height. The default sampling uses the nearest centre.

For the full 3D field, omit the slice options and use the default
`product="field"`. This returns a DTCC `VolumeGrid` with velocity, speed and
cell flags. The default city source is `"LM"` (Lantmäteriet).
Use `source="OSM"` for OpenStreetMap. Both dataset workflows flatten terrain,
accept estimated building heights and fill source courtyards. The wind slice
covers the padded simulation domain. [Runnable wind demo](demo/wind_dataset.py)

## Map pedestrian wind comfort

For the same area, provide just the bounds. DTCC retrieves historical wind
speed and direction, prepares the surrounding buildings once, and solves 16
wind directions. It combines the pedestrian-height results with the weather
record and returns a categorical `FieldSlice` cropped to the assessment area.

```python
from dtcc_core import datasets
import dtcc_qes

assessment = datasets.qes_wind_comfort(bounds=[319920, 6397860, 320000, 6397940])
assessment.plot(field_name="comfort")
assessment.plot_wind_rose()
assessment.write_artifact("comfort.geojson", format="geojson")
```

| To choose | Dataset option |
| --- | --- |
| Comfort criterion | The default `criterion="nen8100"` assesses mean wind at 1.75 m and returns comfort classes A–E, activity suitability and a separate safety class. `"city_of_london"` (alias `"lawson_2019"`) assesses seasonal comfort at 1.5 m using mean wind and a gust estimate. |
| Weather record | The default `weather_source="smhi"` uses paired observations from one station. `"open_meteo"` selects ERA5 reanalysis. |
| Assessment period | The default is the 12 calendar months ending at the start of the previous month, exclusive. Fix the period with `years=(2024, 2025)` (both years included) or with `start` inclusive and `end` exclusive in UTC. |
| Grid and exposure | `resolution=2.0` sets the default horizontal spacing in metres. `exposure` accepts `"open"` (default), `"suburban"` or `"urban"` for transferring the weather reference to the site. |

Plot `safety` to see the danger classification separately. Unassessed cells
have class −1. The result also carries threshold exceedance probabilities,
weather coverage and per-direction solve diagnostics. Use
`assessment.write_artifact("comfort.png")` to save the map. These products
support screening. The gust estimates and comfort classes lack independent
qualification for planning decisions.
[Weather, fields and assessment policy](docs/wind-comfort-dataset.md) ·
[Runnable comfort demo](demo/wind_comfort_dataset.py)

## Installation

From a checkout, use Python 3.13 or later, CMake 3.18 or later and a C++17
compiler. OpenMP is enabled by default. On macOS, install its runtime with
`brew install libomp` before building. The locked environment includes the
compatible `dtcc-core` revision from its `develop` branch and Matplotlib for the
examples.

```sh
uv sync --frozen --group dev
uv run --frozen --no-sync python demo/wind_dataset.py
```

The demos take no command-line arguments: edit the settings at the top of each
script (bounds, resolution, wind or weather) and run it. Each one plots its result.
Fetching new city or weather data requires network access. For a serial build, append
`-Ccmake.define.DTCC_QES_OPENMP=OFF` to the sync command. With pip, install the
compatible DTCC Core first, then build this checkout with plotting support.

```sh
pip install "dtcc-core @ git+https://github.com/dtcc-platform/dtcc-core.git@797185e035d2342c6e91446c5548b41ef37cbf9b"
pip install '.[plot]'
```

## Configure a wind dataset request

`datasets.qes_wind.show_options()` lists the request arguments and
`datasets.qes_wind.describe()` lists the products. Four-coordinate bounds let
the planner select the domain top. Six-coordinate bounds use
`[xmin, ymin, zmin, xmax, ymax, zmax]` to set ground and top explicitly.

- **Inflow.** The `speed` and `direction` inputs define a logarithmic profile
  with a 10 m reference height and 0.1 m roughness length. For site-specific
  roughness or measured winds at several heights, supply a serialized
  `profile` in place of those inputs. [Wind profiles](docs/wind-profiles.md)
- **Grid.** `resolution` controls the simulation. `slice_resolution` controls
  the number of display samples per axis. The default uniform grid supports
  volumes and slices. Experimental `vertical_grid="auto"` requires a slice.
  The default `max_cells` limit is 200 million for wind and 50 million for
  comfort, including its surrounding buffer.
- **Solver and turbulence.** The dataset takes versioned dictionaries from
  `wind.Solver(...).to_dict()` and `wind.Turbulence(...).to_dict()`.
  Turbulence adds streamwise standard deviation (m/s), turbulence intensity
  and a stress-validity mask to slices. Volumes also carry the stress tensor
  and turbulent kinetic energy. `dataset_context` records upstream sources,
  simulation settings and diagnostics.

## Work with a DTCC City in memory

Use `wind.run` for one condition on an existing `City`. For a direction series,
`wind.prepare` reuses the geometry, grid and native model. This example starts
from a city fetched for the same Gothenburg bounds and retains only a sampled
plane per direction.

```python
from dtcc_core import datasets
from dtcc_qes import wind

city = datasets.city(bounds=[319920, 6397860, 320000, 6397940], source="LM", lod="lod1")
profile = wind.LogProfile(speed=5.0, direction=270.0)
with wind.prepare(
    city, profile, terrain="flat", height_policy="allow_estimated",
    footprints=wind.Footprints(fallback="tallest"),
) as model:
    planes = {}
    for direction in (0, 90, 180, 270):
        result = model.run(profile.with_direction(direction))
        planes[direction] = result.sample(1.75, method="linear")
```

The direct API expects LOD0 footprints in a planar metre coordinate system
and measured heights by default. Use `wind.Footprints` for touching,
overlapping, multipart or holed footprints. Set `terrain="flat"` to accept
flattening a city with terrain, or give a numeric ground elevation. An empty
city needs explicit bounds. Use `wind.preview_grid` to inspect the domain
before allocating native fields. The direct API defaults to a 20-million-cell
limit. [Building geometry](docs/building-contacts.md)

### Results and timing scopes

- `result.velocity[z, y, x]` contains the three velocity components in m/s.
  Array coordinates are local to `result.origin`. Use `sample(height)` for a
  horizontal plane or `sample_points(points, method="linear", frame="global")`
  for probes in the city's coordinate frame. Probe results follow the input
  order and include a validity mask. [Sampling diagnostics](docs/SAMPLING_DIAGNOSTICS.md)
- `result.to_dtcc()` exports a uniform grid. For nonuniform vertical layers,
  use the arrays and `z_faces` or sample a plane. Samples and results remain
  usable after the prepared model closes.
- `result.quality_report().summary()` summarizes numerical diagnostics.
  `wind.check_geometry` compares footprints with the solver mask to identify
  features such as passages closed by the grid. `result.metadata["timings"]`
  reports the public call duration and nested preparation and native timings.
- To use a climate record already in memory, pass directional results, weather
  speeds and directions to `comfort.assess_results`. The reference heights,
  exposure transfer and sampling conventions are documented in the
  [comfort guide](docs/wind-comfort.md).

### Model and solver

QES-Winds constructs a steady wind field using empirical models for roofs,
cavities, street canyons and wakes, then applies a mass-consistency correction.
The default modified Röckle wake (`wake=2`) includes tall-building effects,
smoothing at zone edges and a wind-speed reduction in dense districts.
`wind.Parameterizations` configures these models in the direct API.
[Building parameterizations](docs/parameterizations.md) ·
[Default model and validation](docs/validation.md#default-model-package) ·
[Experimental spreading wake](docs/spreading-wake.md)

`wind.Solver()` uses a float32 multigrid-preconditioned conjugate-gradient
solver (MGCG). Its default target is an estimated remaining velocity error of
0.001 times the reference speed, with a rounding-floor stop and a cap of 20,000
iterations. Inspect `result.diagnostics` for convergence. Red-black successive
over-relaxation (`method="sor"`, the default before 2026-12-22) and float64
workspaces are available; time-budgeted, monitored solves run SOR.
[Solver options and stop rules](docs/solver-control.md)

Optional `wind.Turbulence()` computes algebraic QES-Turb stresses using an
8 m horizontal gradient span by default. `result.physical_k` is half the
stress tensor trace on valid computed cells, in m²/s². To obtain a geometry
mixing length without solving for wind, call
`model.mixing_length(method="wall_distance")` on a prepared model.

## API migration

| Earlier API | Current API |
| --- | --- |
| `run(city, u, d)` | `wind.run(city, speed=u, direction=d)` or pass a profile |
| Run-level `reference_height`, `roughness_length` or `evaluate(..., roughness_length=...)` | Set the reference height and roughness on the profile |
| `profile.reference_at(...)` | `profile.reference` at the declared reference height |
| Profile JSON v1 | Use schema v2 with roughness on each profile |
| Dataset `wind_speed`, `wind_direction` | `speed`, `direction` |
| Solver scalar arguments or `SolverControl` | Pass `solver=wind.Solver(...)` to the direct API or its `.to_dict()` to the dataset |
| `raise_on_nonconvergence`, `raise_on_unaccepted` | `Solver(raise_on_failure=True)` |
| `turbulence=True/False` | `wind.Turbulence()` or `None` in the direct API |
| `result.control`, `metadata["solver_control"]`, exception `.control` | `result.solver["record"]` or exception `.record` |
| `metadata["condition"]`, `metadata["effective_condition"]` | `metadata["profile"]["reference"]` and native scalar provenance |
| Placeholder inflow for grid preview | Omit inflow for a grid-only preview |
| Multiplier-change stopping rule used before 0.1.0b2 | Select `Solver(stop="multiplier_change")` to reproduce the former default |

For changes to default results and settings that reproduce earlier versions,
see the [changelog](CHANGELOG.md).

## Development and license

Run the Python tests with `uv run --frozen --no-sync pytest`. The `develop`
branch also holds the AIJ wind-tunnel campaigns, OpenFOAM comparisons and
qualification evidence. [Validation](docs/validation.md) ·
[Build and release tools](tools/README.md)

The package and its vendored QES core use GPL-3.0-only. City and weather data
retain their source terms. [License](LICENSE) · [Third-party notices](NOTICE)
