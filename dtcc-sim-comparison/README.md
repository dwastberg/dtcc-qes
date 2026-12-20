# Flat-ground urban wind comparison

Compare QES and stationary Navier–Stokes horizontal wind on the same EPSG:3006 grid at **1.75, 5 and 10 m above flat ground**. Each solver reads the same city snapshot and saves a full velocity volume. The report can be regenerated independently in a Python environment with NumPy, SciPy and Matplotlib.

## Run the case

From the repository root, prepare the shared case and run QES in the QES environment.

```sh
.venv/bin/python dtcc-sim-comparison/compare.py prepare
.venv/bin/python dtcc-sim-comparison/compare.py qes
```

Preparation uses the QES dataset's city provider and requires access to the DTCC source service. The default work directory is `dtcc-sim-comparison/output`. Keep its `case.json` and `qes.npz` to reuse this run.

### Export on the dtcc-sim machine

Copy `export_dtcc_sim.py` and the prepared `output/case.json` into the same directory on the CFD machine. Activate the dtcc-sim environment with FEniCSx, PETSc and dtcc-core's TetGen volume mesher. Run the exporter there in a single process.

```sh
python export_dtcc_sim.py
```

Copy the resulting **`sim.npz`** back into `dtcc-sim-comparison/output/` alongside the original `case.json` and `qes.npz`. This single archive carries the projected mesh vertices, fluid tetrahedron connectivity, three velocity components per vertex, mesh-size setting and case hash. To use different paths, run `python export_dtcc_sim.py /path/to/case.json --output-dir /path/to/export`.

The repository CLI also supports `compare.py sim` for a single-machine workflow. To choose a different work directory for that CLI, pass `--work-dir PATH` before the subcommand.

With both volumes present, generate the report.

```sh
.venv/bin/python dtcc-sim-comparison/compare.py report
```

For example, `report --heights 1.75 5 10 15 --spacing 2 --calm 0.5` adds a 15 m plane. Reporting again replaces the previous report. To study CFD mesh sensitivity, use a second work directory containing the same case and QES volume, and run `sim --mesh-size 6.25` there.

To regenerate the five illustrated figures from the default three report planes, run
`.venv/bin/python dtcc-sim-comparison/figures.py` from the repository root.
The `output/figures/` directory contains the individual PNG images and a combined
`wind-comparison.pdf`. The figures include the height summary, pedestrian speed maps,
maps of differences at all three heights, the building-distance analysis, and a
10 m detail of the southeast building gaps.

## Diagnose the southeast gaps at 10 m

With the original demo snapshot and the default 2 m report grid, run these from the repository root.

```sh
.venv/bin/python dtcc-sim-comparison/gap_attribution.py
.venv/bin/python dtcc-sim-comparison/canyon_components.py
```

See the [along-street sign check](SIGN_CHECK.md) for the mirrored two-building tests, AIJ benchmark comparison and reproduction commands.

The [cross-street vortex study](VORTEX_CHECK.md) compares five circulation strengths with both along-street conventions. It includes the three demo heights, all 2 m AIJ cases and a separate Case D convergence check.

The [height-dependent study](HEIGHT_VORTEX.md) tests four vertical profiles with both sign conventions, including comparisons with constant multipliers of the same depth-average strength.

The [mass-conserving vortex study](MASS_VORTEX.md) tests closed circulation on the grid faces, checks the added flux before and after projection, and repeats all 2 m AIJ cases using both stopping rules. It also examines Case D directions on the 1 m grid.

The [boundary smoothing study](SMOOTH_VORTEX.md) checks two slope limits on the closed vortex, including spike sensitivity to grid spacing, solved vertical wind maps, matched horizontal errors and the AIJ measurements.

The [reference check](reference_check.py) asks whether dtcc-sim's flow directions are stable enough to judge street-canyon changes, then scores eight QES variants against it. Directions are primary and speeds are information only. On the dtcc-sim machine, copy `run_reference.py`, `reference_cases.py`, `export_dtcc_sim.py` and `output/case.json` into one directory and run `python run_reference.py` (`--list`, `--dry-run` and `--smoke` help check the setup). Copy the resulting `reference/` directory to `output/reference/`. Then run `reference_check.py qes` (temporary native build) and `reference_check.py analyse` from the repository root. Thresholds and decision rules are in [the integration plan](../docs/SKEWED_VORTEX_PLAN.md#phase-0-check-the-reference-then-test-both-changes-against-it).

The first script records the default QES construction stages and reruns the case with individual models disabled. The second requires a local native build environment (CMake, C++17, OpenMP and nanobind). It compiles a temporary copy of QES and tests two changes independently and together. One preserves the sign of the roof wind projected along the street. The other scales the cross-street vortex, including its vertical velocity, by 1, 0.5 or 0. Both scripts check that the default projected velocities match the saved QES samples within 0.000001 m/s.

The resulting `output/gap-attribution.csv` and `output/canyon-components.csv` use the same 872 shared 10 m probes. Each gap lies inside the convex hull of two adjacent parallel blocks, within their overlapping length after trimming 2 m at each end. Gaps are numbered from west to east. The circled probe is at (320020, 6397842). Velocities are in m/s, with positive u east and positive v north. West percentages count all probes with u below zero, including weak winds. Vector RMSE is the root mean squared horizontal vector difference from dtcc-sim in m/s. Compare the `projection` rows for solved fields. The other stages show intermediate velocities before the mass-conservation correction.

## What is matched

- **Geometry.** The 250 × 250 m reporting area is centred on (319970, 6397910). Preparation snapshots the QES dataset's conditioned footprint polygons and roof heights. Both models receive these LOD1 solids, a flat ground datum of 0 m, the same padded outer rectangle and an 80 m top. The QES cell size is 1 m and dtcc-sim's default maximum tetrahedron size is 12.5 m. Voxelization and tetrahedral mesh conditioning can still change individual roof and wall locations.
- **Wind.** Both models prescribe 5 m/s at 10 m, from 270° (toward grid east). The dtcc-sim case retains its mixing-length closure, rough log-law walls, slip sides and top, and demo stabilization settings. In the inlet formula, roughness length is 0.5 m and the wall-function height is 2 m. At height $z$ above the computational ground, the prescribed speed in m/s is $5\log((z+2.5)/0.5)/\log(12.5/0.5)$. QES reads this profile at every layer centre, the requested comparison heights, the reference height and the domain top through its experimental tabulated-profile interface. Interpolation and the two wall treatments still affect the realized wind.
- **Sampling.** By default the reporting area has 125 × 125 equal-area 2 m pixels. Probes lie at pixel centres. QES velocities are interpolated trilinearly between cell centres. Any positive interpolation weight on a solid or invalid cell excludes that QES probe. The CFD sampler locates the original fluid tetrahedron and linearly interpolates its exported vertex velocities. This uses the vertex representation of the quadratic CFD solution. Points outside fluid tetrahedra have no CFD value.

## Read the results

| File | Contents |
| --- | --- |
| `planes.pdf` | One page per height with both horizontal speeds on a common scale, arrows pointing downwind, signed speed and direction differences, and sampling coverage. Outlines show input buildings reaching the plane. |
| `summary.csv` | Shared sample count, area and coverage, signed speed bias and mean absolute speed difference, median and 90th-percentile absolute direction difference, and the number and fraction of shared points used for direction. |
| `planes.npz` | Projected pixel-centre coordinates `x` and `y`, heights in metres, sampled `qes_uv` and `sim_uv` in m/s, signed differences, and coverage. Scalar arrays are ordered (height, northing, easting). Vectors append (east, north). Coverage codes are 0 for neither, 1 for QES only, 2 for dtcc-sim only, and 3 for both. |

Speed is the magnitude of the interpolated **horizontal** vector. Differences are QES minus dtcc-sim. Direction differences use clockwise bearings wrapped to [−180°, 180°). A positive value means the QES wind is rotated clockwise from dtcc-sim. Speed statistics include calm points where both fields are valid. Direction statistics require both speeds to reach 0.5 m/s by default and both vectors to be nonzero. Empty comparisons produce NaN statistics. A dense reporting grid samples the CFD field at more locations while its spatial detail remains limited by the tetrahedral mesh.

Run the verification suite from the repository root with `.venv/bin/python -m pytest -q dtcc-sim-comparison/test_comparison.py`. It includes a real empty-domain QES solve and an offline report from fields with known values.
