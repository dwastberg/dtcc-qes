# Vendored QES-Winds core

This directory holds the QES-Winds sources that dtcc-qes compiles. It is a
GPL-3.0 derivative of [QES-Public](https://github.com/UtahEFD/QES-Public)
(University of Utah and University of Minnesota Duluth); see `LICENSE` and the
source headers. Changes made here are ordinary dtcc-qes commits.

## Origin

| | Revision |
| --- | --- |
| Vendored from | `dwastberg/QES-Public`, branch `dtcc-embed`, commit `dce15d7e3b0a2d2cb0a29898f3882d103f66de71` |
| Upstream base | `UtahEFD/QES-Public` v2.3.1, commit `dced7ec571487be7538eca17bfc25bb3262fb6d0` |

The fork commits between the upstream base and the vendored revision are:

1. `47645fa0` Separate the I/O-free QES core and support embedding builds
2. `74817ae4` Introduce silent leveled diagnostics and throwing QES errors
3. `d530b4a3` Own internal wind objects and validate borrowed in-memory inputs
4. `f34034b7` Return solver diagnostics and handle exceptions in standalone drivers
5. `398e9a4e` Measure serial convergence before accepting permissive tolerances
6. `71f8dcb2` Make OpenMP convergence and solid-face updates safe and deterministic
7. `046eb799` Fix vertical divergence scaling in wind solver RHS
8. `e0fb62e9` Support validated explicit vertical grids in embedded winds
9. `514d91cd` Own turbulence helpers and guard reference sampling
10. `2df34fc8` Correct stress rotation and diagnose missing wind directions
11. `57ffb0d9` Fix serial mixing distances with bounded voxel-face updates
12. `dce15d7e` Honor explicit vertical layers in the standalone wind driver

`src/dtcc_qes/_qes_revision.txt` records the vendored revision. It is compiled
into the extension as `_qes.qes_revision`.

## Physics corrections in 0.1.0b5

Six embedded-core changes correct cavity angles, exposed wake blocking,
incident reference capture, façade simplification, the stress bound and ground
derivatives. The vendored origin revision above remains the origin, not a claim
of standalone parity after these changes. The physics bug-fix results record
individual commits and tests; they are kept with the qualification evidence,
outside the source distribution.

Release native identity on AppleClang 17 is
`b69e655c0ca10190b72b95c2c08c3296e0267c3312b1301a83f9dd0268222761`.
It is **unqualified** for `pedestrian-v1`; the qualification header and historical
evidence are unchanged. The identity includes compiler/arithmetic configuration,
so other toolchains have their own identity. Current embedded fixtures carry
source hashes and a binary hash separately from historical standalone fixtures.

## Contents

The unified feature integration routes the morphometric scalars in
`winds/TURBGeneralData.cpp` through the coordinate-only helper declared in
`dtcc/api/turbulence_reference.h`. Its ascending float32 height accumulation
and original double-literal products are preserved. The bridge and Python
planning binding share the same physical-face margin/tail helper. Numerical
parity and isolated policy requalification are recorded in the combined plan.

`qes/`, `util/`, `winds/` and `solver/` hold the QES-derived core; `dtcc/` holds the
dtcc-qes layer that drives it (moved from `src/cpp`), with the QES-free headers
used by the Python bindings in `dtcc/api/`. `LICENSE` is the QES license and
`CMakeLists.txt` builds the `qesutil`, `qeswindscore` and `qesbridge` targets.

Files in `winds/` added by dtcc-qes rather than vendored (some build on QES
loops; `SpreadingWake` is not derived from QES):

- wake models: `SpreadingWake.{h,cpp}` (wake code 3), `BlendedWake.{h,cpp}` and
  `PolygonBlendedWake.cpp` (`wake_blend`), `TallBuildingZone.cpp`
  (`tall_buildings`), `AngleFade.h` (`angle_fade`), `CavityFrame.h`;
- geometry: `FacadeRuns.h` (façade runs and polygon predicates);
- turbulence: `FixedSpan.h` (8 m horizontal derivative span), `LayerProfile.{h,cpp}`.

Plan and result documents named below (for example `SOLVER_STOP_RULE.md` or
`WAKE_UPDATE_V2.md`) are internal records kept with the qualification evidence;
they are not part of the source distribution.

### At vendoring (commit `6c2c65c`)

`qes/`, `util/` and `winds/` contained exactly the files that the former
`QES-Public` subproject compiled with `QES_ENABLE_IO`, CUDA and OptiX off: the
`qesutil` and `qeswindscore` sources and every header they include, taken from
compiler dependency files and byte-identical to `src/<path>` at the vendored
revision. Builds from the submodule and from this directory were compared with
AppleClang 17 in Release mode, OpenMP and serial, with and without native tests:
the normalized compile commands matched, and every object file, the `_qes`
extension module and every native test executable were byte-identical. Plume,
Fire, the standalone executables and the I/O, WRF/HRRR, CUDA and OptiX sources
were not vendored.

To see what a file looked like in the fork, compare it with the fork at the
vendored commit:

```sh
git clone https://github.com/dwastberg/QES-Public.git /tmp/QES-Public
git -C /tmp/QES-Public show dce15d7e:src/winds/Solver_CPU.cpp | diff - src/qes_core/solver/cpu_float32.cpp
```

## Changes since vendoring

The solver-control release closure is recorded in
`docs/solver-control-s9.md`. S9 freezes the
S7-qualified native method/source identity without further QES arithmetic,
model or boundary changes. S8a's public reuse API and S8b's comfort sensitivity
are explicitly deferred; neither is a new native feature. The release ledger
preserves the S5c mask correction, restricted grid/reference results and all
remaining numerical/physical limitations separately from release validation.

Each change below kept every output of `tools/compare_native_builds.py`
bitwise identical to the preceding commit, in OpenMP and serial builds, unless
it says otherwise.

- **In-memory inputs.** The model is built from plain structs in
  `winds/WindModelInputs.h` (`BuildingFootprint`, `BuildingParameterizations`,
  `InflowCondition`, `TurbulenceConfig`) instead of the XML parameter classes.
  `WINDSGeneralData` now owns its buildings; `applyWindProfile` takes one
  inflow condition and validates it on every call; the parameterizations,
  turbulence walls and mixing-length methods take the structs. The executed
  single-sensor log profile moved verbatim from `WindProfilerSensorType` and
  `singleSensorInterpolation` into `winds/LogProfile.cpp`.
- **Removed with the XML inputs:** `WINDSInputData`, `SimulationParameters`,
  `MetParams`, `BuildingsParams`, `VegetationParams`, `FileOptions`,
  `HRRRInput`, `TURBParams`, `Sensor`, `TimeSeries`, the wind profilers (Barnes
  interpolation), `RectangularBuilding`, `PolygonQUICBuilding`, the canopy
  (vegetation) classes, which were unreachable, and the no-I/O stubs of the
  file-backed constructors and mixing-length output.
- **Unreachable code removed:** the XML parsing base (`ParseInterface`,
  `ParseVector`, `ParseException`), `QEStime`, `calcTime`, `TimerTool`,
  `GIStool`, `QESout` (use `qes::log` and the `qes::` exceptions), the
  `QES_ENABLE_IO` macro with its branches, the commented-out street
  intersection, and the log-law wall correction (`Wall::wallLogBC`) with the
  wall index lists that only it read. The arrays `terrain_volume_frac`,
  `ti/tj/tk`, `terrain_id` and the write-only `icellflag_footprint` are no
  longer allocated. The core no longer needs Boost.
- **Phase-based CPU solver (S1).** `solver/solver.{h,cpp}` owns per-condition
  workspace and exposes begin, advance, pure slab observation, conservative
  diagnostics and finalization. `cpu_float32.cpp` extracts the expressions and
  boundaries of `Solver_CPU` and `Solver_CPU_RB`, retaining the contributor
  notices above. `cpu_float64.cpp` extracts `dtcc/precision_solver.cpp`, itself
  derived from those QES stencils, retaining the same notices and wider
  arithmetic. An immutable `PoissonOperator` initially borrows existing model
  arrays without a second coefficient volume. Shared conservative flux arithmetic
  lives in `solver/mass_diagnostics.h`. The old `Solver*`, factory and precision
  solver files, including obsolete GPU hooks, were replaced. Fixed work is an
  explicit stop rule rather than a negative-tolerance subclass. No relaxation,
  ordering, allocation optimization or per-condition building-state correction
  is included; the S0 baseline is the numerical oracle.
- **Condition-state correction (S1a).** Building initialization now clears
  `PolyBuilding::rooftop_flag` before each condition's parameterizations, so
  an ineligible wind direction cannot inherit the preceding rooftop-vortex
  decision. Wake-free settings reject enabled rooftop, street-canyon or
  sidewall models, which require wake-derived dimensions. Validation occurs
  before native geometry allocation and at direct core entry points. Upwind
  cavity remains independent. These deliberate changes are archived separately
  from S0/S1; the solver arithmetic and ordering are unchanged.
- **Kept for their own decisions:** cut cells, `StreetCanyonModified`, OptiX
  mixing lengths and the `HAS_CUDA` hooks. All were removed later (see the
  main-source cleanup and the December 2026 consolidation below).

- **Canonical footprints, explicit rings and exposed faces.** `BuildingArrays`
  accepts optional global ring offsets aligned with building vertex offsets.
  The bridge validates closure, winding, simple rings, hole containment and
  nonintersecting/non-nested holes after float32 conversion. Legacy callers
  omit ring offsets and retain their single-ring contract. `BuildingFootprint`
  carries the validated local offsets into `PolyBuilding`.
  `Building` provides ring-local edge traversal and a shared even-odd point
  test used by both rasterization and exposure. All face loops in
  `UpwindCavity`, `PolygonWake`, `StreetCanyon`, `StreetCanyonModified`,
  `Sidewall` and `Rooftop`, including downstream face searches, skip ring
  jumps. The centroid uses the outer ring; wake dimensions use net polygon
  area. Courtyard faces participate in parameterizations, with one common
  wake scale calculated from outer-ring faces. Explicit/canonical ring inputs
  use exact ring ends instead of the legacy 0.1 m closure heuristic.
  Canonical parameterization faces remove exact collinear vertices while
  retaining the original noded vertices for mask membership. This geometry
  is the same with exposure enabled or disabled.
- **Exposure rule (opt-in).** `ModelSettings.exposed_faces` defaults to false.
  For a candidate seed, project onto the source face segment and trace its
  outward normal through grid cells with a deterministic DDA. Skip cells
  whose centres lie in the source's original even-odd footprint. The first
  outside centre must be fluid in `icellflag_initial`. Own solid ahead of the
  seed face blocks the ray, preventing traversal through an opposite courtyard
  wall or concave branch when a gap has no fluid centre. Mutable flow flags and
  input building ownership are not used for this decision. Upwind cavity and
  wake apply this test to their staggered velocity samples; sidewall also
  checks the originating upwind corner and restores eligibility per level.
  Wake and canyon marches skip source-footprint cells before fluid and stop
  at a solid neighbor. Downstream canyon searches require a found face in
  exposure mode. Rooftop support is limited to its own footprint for holes
  and exposure mode, preserving existing upwind-cavity flags in exposure mode.
  The legacy single-ring, exposure-off path retains its closure heuristic.
  Nonfinite wake-length guards and canyon/sidewall bounds checks also protect
  that path; canonical reference fixtures retain their numerical results.
  This is a numerical geometry/exposure correction, not experimental
  validation of empirical parameterizations at height steps.
- **Traffic and storage (S2).** Float32 measures its rounded update change in
  the update pass, with no old-iterate array. The operator owns either exact
  per-cell face masks and per-layer float tables or a checked explicit fallback;
  precision-specific relaxation factors retain the original sums/division.
  Production transfers and releases geometry's setup coefficients; mass and
  study diagnostics use the same operator. Cut-cell fields and mixing lengths
  allocate on use. Default CPU ordering is red/black in serial and OpenMP;
  explicit lexicographic order remains available internally. Historical study
  drivers request their archived order through `DTCC_QES_STUDY_ORDER=legacy`.
  S2 evidence records the intended serial trajectory change separately from
  bitwise-preserving traffic/storage changes. NumPy outputs retain their owned
  allocation/copy contract.
- **Read-only monitoring (S3).** A compiled internal monitor reconstructs only
  the union of requested vertical supports, rounds/collocates like finalization,
  and interpolates requested heights and receptors in double precision. Fixed
  rings retain samples, window summaries, validity transitions and moving peaks.
  Regional six-face flux diagnostics share the solver's rounded reconstruction;
  optional residual accumulation specializes the existing update loops without
  changing their arithmetic. The in-sweep algebraic trend has native RHS units,
  not physical divergence units or an accuracy interpretation. No controller,
  Python controls, stopping policy or tolerance default changes are included.
- **Bounded execution (S4).** The runner optionally checks a monotonic deadline
  around initialization, RHS, every whole sweep and monitor capture. Native
  entry includes mutex wait; necessary finalization/turbulence and NumPy output
  are timed separately. Zero completed work raises BudgetExhausted with its
  control record. Bounded records retain the legacy convergence boolean and
  always report accuracy not assessed. Input snapshots, buffered logging,
  precision/default stopping semantics and owned output arrays are retained.
- **Horizontal background profiles.** New analytic/tabulated profiles are
  evaluated in Python in float64. The QES-free `WindCondition` owns one u/v
  value per physical layer and reference scalars. `ModelInputs` atomically
  validates/narrows a complete table. `LayerProfile.cpp` copies it to exactly
  the physical staggered bands written by `LogProfile.cpp`; cleared lower
  ghost and upper-face bands stay zero. The table velocity limit considers
  interior maxima. Legacy log expressions and native scalar construction are
  unchanged. Turning follows each building's existing roof-level rotation;
  QES-Turb remains enabled with an explicit morphometric log-conversion caveat.
  Measured-tail roughness comes from preparation-time model roughness. See
  `docs/wind-profiles.md` and `docs/wind-profiles-verification.md`.
  Integration with S7 preserves exact log-policy outputs over all 24 frozen
  release workers before updating the qualified source identity. Layer-table
  inflow remains outside that policy's numerical acceptance scope.

- **Geometry/condition consistency (S5c).** Both canyon routines now preserve
  prepared solid/ground flags 0/2 instead of relabeling them as condition-fluid.
  The existing wall operator and solid-owned velocity faces therefore retain
  the same geometry mask. This intentional numerical correction is frozen
  separately from S5b's pure completed-iterate diagnostics; source-matched
  benchmark baselines receive the same correction. Kernels, tolerance,
  relaxation and prescribed top/lateral boundary conventions are unchanged.
  See `docs/solver-control-s5.md` and its separate before/after evidence.

- **Scoped numerical acceptance (S7).** `dtcc/pedestrian_policy.*` and the
  versioned plain API policy types add a native pedestrian predictor and
  current-iterate global/regional safeguards. Qualified opt-in calls use the
  existing `1.90f` internal relaxation option with `FixedSweeps`; legacy and
  bounded calls retain `1.78f` and their original stopping rule. No QES kernel,
  stencil, mask, correction or boundary expression changes. Source/arithmetic
  identity gates qualification and dataset cache provenance. The S7 report
  records the finite calibration/held-out scope, failed draft, domain exclusion
  and exact default comparison; this is not physical/turbulence validation.

### Footprint integration review

The integration with main preserves profile tables and solver controls. Native
ring/exposure and validation changes alter the source fingerprint used by the
frozen pedestrian policy, so adaptive results remain `unqualified_build`.
`api/build_info.h` exposes `solver_policy_build_supported()` to the private Python
module and result metadata. The frozen qualification revision is unchanged;
compiler identity alone is not treated as qualification. Generic regression and
package checks do not establish new policy or physical/model qualification.

### Main-source cleanup (November 2026)

The earlier “kept for their own decisions” entry is historical. The CPU core now
removes the unreachable cut-cell implementation and storage, the unavailable
OptiX mixing backend and its ray/mesh/BVH utilities, unused device declarations,
canopy hooks and the obsolete matrix inverse. Cut-cell setup had no construction
path for its helper; supported geometry has always used stair-step cells. Wall
setup retains its stair-step coefficient arithmetic and removes cut-cell
reconciliation and redundant neighbor writes. Turbulence methods 0/1 remain.

`StreetCanyonModified` was kept here for the protected horizontal overlays and
native ring/exposure checks, and removed in December 2026 (below). Non-local mixing was kept here as a callable
inherited model and removed in the publication cleanup below. These are not discarded
canopy/wake research implementations.

### Consolidation (December 2026)

The finished protected-canyon study is removed: `StreetCanyonModified` (QES
street-canyon flag 2, which the runner never accepted), the
`horizontal_reference_v1` and `joined_v1` overlays, their audits and test hook.
The staged capture behind `_solve_experiment` stays, as
`ResearchOptions`/`ResearchData`. `TURBGeneralData` evaluates its per-cell
closure in one place (`CellKernel`) for the volume, layer and in-place outputs;
the field-by-field steps remain for the trace observers. Results are bitwise
unchanged.

The runner's scoped cleanup owns failure cleanup; its write-only phase enum and
redundant catch-all cleanup were removed. Public progress remains independently
synchronized. See `docs/CODE_REVIEW_2026_11.md` for scope and verification.
- **Solver stop rule (`SOLVER_STOP_RULE.md`, stage 1).** `SolverState` gains
  the opt-in velocity-estimate and fixed-work stop rules (the block change of
  the corrected face velocities, checked every 25 sweeps), and the runner an
  opt-in SOR relaxation, including the grid-dependent `grid_relaxation`. The
  sweep kernels and every default path are unchanged: `compare_native_builds.py`
  against `main` is bitwise identical.
- **Re-qualification.** The branch identity
  `1319a43d89ce2abf951c3eae48d8047457049e31c28a9938e10b4722fbcf4bf6` was
  re-qualified by the procedure of `docs/solver-control-requalification.md`
  (evidence in `docs/data/solver-stop-rule/`). There are no numerical differences
  from `main`.

### Wake update v2 (WAKE_UPDATE_V2.md)

- **W1a.** `polygonWake` is split into `prepareWake` (the geometry preamble)
  and `applyWake` (the cavity and far-wake loop). Bitwise identical.
- **W1b.** With exposed faces, the first wake search records the gap
  (`canyon_factor`) before it stops at a solid neighbor, as the strict branch
  does. Changes exposed-face results in gaps; see the commit and the plan.
- **W1c.** `winds/SpreadingWake.h/.cpp` is new and **not derived from QES**: the
  spreading far wake and wake turbulence of wake code 3, with its shelter and
  application in `WINDSGeneralData::applySpreadingWake` and the code-3 branch
  of `applyWake`. Codes 0-2 stay bitwise identical.
- **Re-qualification.** The branch identity
  `6e072763067beed0fdced05d906f7be9172fa9f78c85ca72f6eaf3c19e823de3` was
  re-qualified for the default `wake=2` by the procedure of
  `docs/solver-control-requalification.md` (evidence in
  `docs/data/wake-update-v2/`). The only numerical differences from
  `main` are the declared W1b exposed-face cases.
- **Re-qualification with the stop rule.** After `main` (with the stop rule,
  `1319a43d…`) was merged into the wake update, the combined identity
  `bf48ef3f660d09c3c57a8198ceeac13e4ce9511383a119ea2a17714c5de22ab7` was
  re-qualified against `main` `b374dfb` by the procedure of
  `docs/solver-control-requalification.md` (evidence
  `docs/data/wake-update-v2/combined-requalification*.json`;
  `MAIN_INTEGRATION_PLAN.md` step B4). The only numerical differences are the
  declared W1b exposed-face cases.

### Building reference point (FOOTPRINT_REFERENCE_POINT.md)

- `PolyBuilding::setPolyBuilding` keeps the vertex mean of the outer ring as
  the building's reference point when it lies in the footprint (always, for
  convex rings), and otherwise uses the midpoint of the widest interior span on
  a vertex-free horizontal scan line. Changes results only for buildings whose
  vertex mean lies outside (L/U shapes, courtyards).
- **Re-qualification.** Identity
  `31f6d956fecfa24654a34b7ed43941c38876f38b26d0800ca5868e7b54396f87` was
  re-qualified against `main` `7bf2115` by the procedure of
  `docs/solver-control-requalification.md` (evidence
  `docs/data/footprint-reference-point/`). The only numerical differences are
  the declared `courtyard` and `l_shape` cases.

### Publication cleanup (November 2026)

No change to results: every case of `tools/compare_native_builds.py` is bitwise
identical on both backends; only the native identity changes. Removed because
the bridge pins the options that select them, so no input reaches them:

- QES-Turb: the stress divergence (`divergenceStress`, `derivativeStress`, the
  `div_tau_*`/`tmp_dto*dz` arrays and the walls' stress derivatives), which was
  computed on every turbulence run and never read; log-law walls
  (`buildingWallFlag`/`terrainWallFlag` 0 and 1) and their member-function
  dispatch; custom sigma constants (`sigConst`, `util/Vector3Float.h`); background
  mixing; non-local mixing (`winds/NonLocalMixing.cpp` and its `Building`
  virtual); the geometry-only `TURBGeneralData` constructor.
- Unused declarations: `WINDSGeneralData::pi`, `vk`, `base_height`, `id` and the
  `isSolid`/`isTerrain`/`isBuilding` helpers; `TURBGeneralData` morphometric
  copies and `mixingLengths`; `Domain(Vector3Int, Vector3Float)` and
  `util/Vector3Int.h`; `qes::log::writef`; `PolyBuilding()`; `LocalMixing`'s
  `NetCDFOutput` pointer; progress-bar macros.
- Comparisons with cell flags 7, 8 and 11 (cut cells, canopy) in the inherited
  parameterizations, which no code sets any more. `PolygonBlendedWake` keeps its
  protection of those flags, which a native test exercises.
- Commented-out code.

Merged without changing any expression: the cavity-length formula of
`polygonWake` (`PolyBuilding::wakeLength`), the wind-frame vertex projection of
five parameterizations (`PolyBuilding::projectVertices`), the polygon predicates
of the bridge (now `facade_runs::`), the runner's float32/float64 workspace
selection and canyon-counter reset, and the bindings' input snapshots and
control-error translation. Duplicates whose operand types, overloads or
floating-point contraction differ (point-in-polygon and shoelace variants, the
R-scale formula, the canyon reference averaging, `smoothstep`) stay separate.
