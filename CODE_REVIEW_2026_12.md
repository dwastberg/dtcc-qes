# Code review: dead code, duplication and consolidation

2026-12-24, `develop` at 99d75b03. Scope: the shipped package, meaning `src/dtcc_qes` (Python, 7.7k lines),
`src/cpp` and `src/qes_core` (native, 23.6k lines), and `CMakeLists.txt`. Tests, tools and studies were only
searched for callers.

**Status, 2026-12-24:** the Python items (section 8), N1, N2 and the `joined_v1` removal (section 9) are committed on
`develop` and ported to `main`. The other native items are open. Sections 1–7 describe the code as it was before that.

The review itself changed no source. No native build, benchmark or full test suite was run, and none of the refactorings has
been tried. Line savings are estimates.

**Evidence labels**

- **[checked]**: confirmed by reading the code, searching for callers, or running a check.
- **[reported]**: found by a review agent and not re-checked. Confirm before acting.

**Path shorthand:** `P/` = `src/dtcc_qes/`, `W/` = `src/qes_core/winds/`, `S/` = `src/qes_core/solver/`,
`D/` = `src/qes_core/dtcc/`.

## Summary

- There is little dead code left after the November cleanup. Most of the gain is in duplication, and most of
  that is native, largely from separate fast paths for one layer, float32/float64 and SOR/MGCG.
- Python is in good shape (0.7 % duplicated lines). Its problems are a few very long functions and one slow
  path in the comfort dataset that only tests reach.
- Rough potential: 250–400 lines in Python and 1,500–2,300 native, plus about 900 more if the `joined_v1`
  research model goes.
- One bug was reproduced (B1). One possible parallel-ordering bug was found by reading (B2).

## 1. Bugs found on the way

**B1. The early weather check is skipped for `lawson_2019`. [checked, reproduced]**
`P/_comfort_weather.py:148` compares the criterion with the literal `"city_of_london"`. The alias `lawson_2019`,
which the demo uses, needs the same seasons but does not match. With weather for one winter month,
`city_of_london` raises immediately and `lawson_2019` does not. From reading the code, the request then fetches
the city and solves all 16 directions before `comfort.assess` rejects it.
*Fix:* test the criterion's seasonal property instead of its name, and add the alias to the test.

**B2. Upwind-cavity parallel scheduling may use too small a box. [code difference checked; effect not reproduced]**
`upwindCavityBounds` (`W/UpwindCavity.cpp:51-107`) decides which buildings may run at the same time.
`upwindCavity` (`:109` onwards) does the writing. They compute the face angle and cavity length with different
float/double expressions (`0.8f` vs `0.8`, `static_cast<float>(0.5 * M_PI)` vs `0.5 * M_PI`). At a rounding edge
the box could miss a face or be a cell short, so two overlapping buildings could run together and the result
could depend on thread order. *Fix:* N4 below.

**B3. `tools/profile_prepared_wind.py:37` no longer matches the source. [checked by reading]**
It patches `make_unique<solver::PoissonOperator>`, but `D/wind_runner.cpp:241` now uses `make_shared`.

**B4. False locking comment. [checked]** `D/api/log_sink.h:15-21` says every native operation takes
`native_mutex()`. Nothing in `src` takes it; only native tests and tools do.

**B5. Misplaced parenthesis in the upstream-building search. [reported; already known]**
`W/PolygonWake.cpp:258-259`, reachable with `rooftop=2` only. Fixing it changes results.

## 2. Dead code

### Delete, no decision needed

| Item | Where | Evidence |
|---|---|---|
| `matMult` | `W/TURBGeneralData.cpp:1337`, `.h:153` | no caller [checked] |
| `setCellFlags` | `W/PolyBuilding.cpp:280`, `.h:153`, `W/Building.h:205` | no caller [checked] |
| Unused w block | `W/StreetCanyonModified.cpp:616-632` | values never used [checked] |
| `reverse_flag` in the same file | `:89`, `:223` | set, never read [checked]; the one in `StreetCanyon.cpp` is live |
| `H_over_L` member | `W/Building.h:92`, `W/PolygonWake.cpp:115` | written, never read [checked] |
| `inv_sqrt2` | `W/BlendedWake.cpp:13,27` | silenced with `(void)` [checked] |
| `sweep_red_black()` | `S/solver.h:342,364,369`, `S/cpu_float32.cpp:596`, `S/cpu_float64.cpp:557` | no caller [checked] |
| `MGCGReport::final_face_change`, `levels` | `S/multigrid.cpp:1763,1927` | written, never read [checked] |
| `diagnose_flux` path | `src/cpp/bindings.cpp:481-496`, `D/wind_runner.cpp:684-701` | no caller passes it [checked] |
| `_test_canyon_failure`, `DTCC_QES_CANYON_TEST_HOOKS` | `CMakeLists.txt:14,128,176-181`, `src/cpp/bindings.cpp:499`, `D/wind_runner.cpp:537` | no test calls it [checked] |
| Tests for cell flags 7 and 8 | `W/StreetCanyon.cpp:268`, `W/PolygonWake.cpp:550` and three more | nothing in `winds` writes 7 or 8 [checked] |
| `has_edge_geom` fallback (~25 lines each) | `W/StreetCanyon.cpp:412-456`, `W/StreetCanyonModified.cpp:372-415` | always true: `PolyBuilding.cpp:126` sizes it [checked] |
| Four repeated keys in `_ABSENT` | `P/parameterizations.py:28-30` | already in `_OFF` [checked] |
| `archive` marker text | `tools/README.md:18-19` | marker was removed [checked] |

### Used only by tests

- **Comfort slow path (P1 below).** The most important one.
- `QESWindArgs.reference_condition`, `P/datasets.py:187` [checked].
- `W/Wall.cpp` `defineWalls` and `solverCoefficients` (~150 lines): run only with
  `materialize_coefficients=true`, and production passes false [checked]. Move them to test support as an
  independent reference. The clamping loop at `:49-94` can go if the coefficients always start at 1.0 [reported].
- `D/divergence.{h,cpp}` and `native_mutex()` [checked]; `streamwise_variance`, `WakeField`, `strips()` and
  `verticallyUniform` [reported]. Move to test support where that is easy.

## 3. Python: consolidation

**P1. Remove the comfort slow path (~85 lines). Do this first. [checked]**
`P/comfort_dataset.py:131-160, 431-487`. `_directional_assessment` runs only when a test has replaced
`model.run`; production always uses `_directional_assessment_fast`. The tests for a failing direction and for
non-convergence (`tests/test_comfort_dataset.py:219, 284`) therefore exercise code users never run, and
production's own handling is not covered by them. Point the tests at `_run_plane_on_runner`, delete the slow
path and drop the `_fast` suffix. `benchmarking/worker.py:136` and `dtcc-sim-comparison/cost_check.py:189` use
the old name.

**P2. `run` and `_run_plane_on_runner` share most of their body. [checked]**
`P/wind.py:343-393, 395-436`. Extract `_prepare_condition` and `_finish_timings`. In `_solve_prepared`
(`:439-500`), replace three "append to the list or log" branches with one `warn` callback, and return values
instead of filling `_warnings_out` and `_local_turbulence_out`.

**P3. Split the three longest functions. [checked]** This is for readability and saves few lines.
- `P/_city.py:280-524` `prepare_domain` (245 lines): extents, layer planning, turbulence extension, metadata.
- `P/result.py` `sample_points` (209 lines): axes, stencil, diagnostics.
- `P/_footprints.py` `prepare_footprints` (207 lines): cleaning, fallback accounting, courtyards.

**P4. One shared build step for the two datasets. [checked]** `P/datasets.py:257-263` and
`P/comfort_dataset.py:118-124` repeat validate → plan domain → prepare profile.

**P5. Small helpers for repeated checks. [checked]**
- "Finite and strictly increasing axis" is written in `result.py`, `_footprints.py`, `vertical_grid.py` and
  `profiles.py`, about eight times.
- The speed-up formula is written three times (`result.py:514, 914`, `datasets.py:352`).
- `_city.py:380` hand-writes `_grid.uniform_faces`. Output was byte-identical in every case tried.
- `_validation.finite_float` and `real` do the same conversion.
- Keep the present error messages; tests match on them.

**P6. Table-driven parameterizations. [checked]** `P/parameterizations.py:197-334` lists every field by hand in
validation, `_apply` and `_from_model`, and `P/_assembly.py:33-38` lists the names again. One table of field,
native name and codes replaces them. Move the ~130-line docstring history to `docs/`. This file differs between
`main` and `develop`, so expect a merge conflict.

**P7. Metadata is assembled, then patched. [checked]** `P/wind.py:191-246, 363-381` serialises metadata,
restores tuples, builds the result and then overwrites its metadata. Pass the final metadata in once. Measure
first, since the present form may exist for speed.

## 4. Native: consolidation

Ranked by value against risk. "Safe" means whole statements move unchanged, so results should stay
bit-identical. Every item still needs a bitwise check.

| # | What | Where | Lines | Risk |
|---|---|---|---|---|
| N1 | **Per-cell turbulence kernel exists three times.** The 60-line blocks differ only in index names, `bool` vs `unsigned char`, and height/direction lookup [checked by diff]. One inline function; also the natural unit for CUDA/Metal. | `W/TURBGeneralData.cpp:722, 852, 1151` | ~130 | safe |
| N2 | **Bindings written out per data type.** 14 near-identical registrations [checked], plus the matching wrappers and the Python dtype ladders (`P/result.py:35-85`, `P/_statistics.py:26-97`). Use templates and overloaded names. | `src/cpp/bindings.cpp:550-682`, `D/postprocess.cpp:302-402` | 180–220 | safe |
| N3 | **Wall-gradient stencils exist as volume and layer versions** [reported]. | `W/TURBWall.cpp:98-326`, `W/TURBWallTerrain.cpp:53-147` | ~125 | safe |
| N4 | **One frame/length/box helper for the upwind cavity.** Also fixes B2. Use `upwindCavity`'s expressions [checked]. | `W/UpwindCavity.cpp:51-215` | ~45 | fields safe; schedule may change |
| N5 | **CMake function for native tests** [reported]. | `CMakeLists.txt:230-356` | 70–80 | none for results |
| N6 | **Split `WindRunner::solve`** (453 lines) and remove its internal repeats [reported]. | `D/wind_runner.cpp:389-841` | 80–100 | safe |
| N7 | **Rooftop log and vortex blocks** share their set-up [reported]. | `W/Rooftop.cpp:151-466` | ~80 | safe |
| N8 | **Building order and dispatch.** Hand-written `mergeSort`, three wave dispatches, seven observer loops [sort checked, rest reported]. | `W/WINDSGeneralData.cpp:229, 515-664, 772` | ~85 | see note |
| N9 | **Two `finalize_impl`** (SOR and MGCG) share the output stage but read the multiplier differently [checked by diff]. | `S/solver.cpp:555-888`, `S/multigrid.cpp:1437-1749` | 150–270 | medium |
| N10 | **`smooth0` and `smooth0_dot`** are the same smoother with and without a dot product [checked]. `template<bool Dot>`. | `S/multigrid.cpp:725-941` | 100–150 | hottest loop: benchmark |
| N11 | **Two transposes** [reported], one with a NaN mask. | `D/postprocess.cpp:120-298` | 90–110 | benchmark |
| N12 | **SOR drivers for float32 and float64** [reported]. Share the driver, keep each `run_row`. | `S/cpu_float32.cpp:284`, `S/cpu_float64.cpp:259` | 100–120 | benchmark |

Notes:

- **N8:** the merge takes the right half on ties, so equal heights come out in *reverse* position order. A plain
  `std::stable_sort` would change results. Sort by height ascending, then position descending.
- **N9:** the two differ in more than names. SOR multiplies by `half_inv_a1`, MGCG by a literal `0.5f`; SOR also
  tracks non-finite faces and has the red-black layout. The upper estimate is optimistic.

**Memory, a by-product. [checked by reading]** `W/TURBGeneralData.cpp:275` allocates nine gradient volumes
(36 bytes per cell) up front, although `derivativeVelocity` allocates them on demand (`:393`). Removing the eager
call should save that for the main object in comfort runs, where layer solves do not use them [reported].
`check_turbulence.cpp` writes to them directly and would need its own allocation.

## 5. What should stay as it is

- The SOR solver and separate float32/float64 row kernels. SOR handles bounded solves and frozen references.
- `sample` and `sample_points` interpolation arithmetic, and the wake 1/2/3 u/v/w blocks: they look alike but
  use different comparisons or algorithms.
- The unfused turbulence path. It runs when trace observers are installed.
- `_solve_trace`, `_solve_experiment`, `_clone_worker`, `solver_policy_revision`.
- The develop-only canyon options (`closed_loop_v1`, `mw_v1`, `reflected_v1`). They are research, not dead.
- The "do not merge" list in `CODE_CLEANUP_PLAN.md`. Nothing found here reopens it.

## 6. Decisions for you

1. **Remove the `joined_v1` canyon model?** `W/StreetCanyonModified.cpp` (643 lines) and its small headers are
   reachable only through `_solve_experiment` with a non-legacy `canyon_model`, or from native tests. No Python
   caller selects it [checked]. Removing it saves about 900 lines, the largest single item. *Recommendation:*
   remove it if that study is finished; git keeps it.
2. **Remove explicit operator storage?** Production always starts from the compact form; only native tests ask
   for the explicit one [checked]. Removing it simplifies every solver kernel but loses an independent check of the compact one.
   *Recommendation:* keep it for now, and decide before N10 and N12.
3. **Trim the solver monitor record?** Hotspots, ratios and `legacy_tolerance_satisfied` have no reader in the
   Python package, but study tools read hotspots. Removing them changes the public record. *Recommendation:* keep.

## 7. Suggested order

Package code is changed on `main` and then merged into `develop`.

1. **Python, no native change:** B1, P1, P2, P4, P5, then P3. P6 and P7 last.
2. **Native batch 1:** section 2 deletions, N1–N8, B2–B4 and the gradient allocation. Any native edit changes the
   build identity, so make these together and re-qualify once with `tools/compare_native_builds.py`.
3. **Native batch 2:** N9–N12, each with a before/after benchmark. Drop any that costs speed.

## 8. Python items: what was done

On `develop`, not committed and not yet on `main`.

| Item | Status |
|---|---|
| B1 | Fixed. The check reads the criterion's `seasonal_comfort`; tested for both Lawson names. |
| P1 | Done. One path for every worker count; the failure tests run with 1 and 4 workers. |
| P2, P7 | Done. `run` and `_run_plane_on_runner` share their set-up and timing records. |
| P3 | Done for `prepare_domain`, `sample_points` and `prepare_footprints`. |
| P4 | **Dropped.** Five study tools patch `comfort_dataset.plan_footprint_domain`; a shared step would save about three lines and break them. |
| P5 | Done, except checks whose error messages differ: comfort positivity, `_inflow_tke` / `_inflow_tke_spec`, `_validate_partition` / `check_polygon`. |
| P6 | Done. Description moved to `docs/parameterizations.md`. |
| Dead code | `QESWindArgs.reference_condition` and small leftovers removed. `_research.py` stays: local studies use it. |

Checks: 1959 tests pass, 8 skipped. Outputs, metadata and error messages of 806 scenarios match the code before the
edits, except the key order of `profile` and `footprints` in `domain` for prepared footprint runs. The validation
harness tests pass. Timings of six typical calls are unchanged. These items change no native file.

For `main`: port these changes, do not merge `develop`. `parameterizations.py` and its docs page need adapting,
because `main` offers fewer selections.

## 9. Native items done: N1, N2 and `joined_v1`

| Item | Status |
|---|---|
| N1 | Done. `CellKernel` in `TURBGeneralData.cpp` holds the closure of one cell; the volume, layer and in-place paths call it. The step-by-step version for trace observers stays separate. |
| N2 | Done. One overloaded binding and one template per operation; Python no longer branches on data type. |
| Decision 1, `joined_v1` | Removed, with `horizontal_reference_v1`, which shared the same file and only served that study. Also gone: street-canyon flag 2 (never accepted by the runner), six native tests, `_test_canyon_failure`, `DTCC_QES_CANYON_TEST_HOOKS` and the `canyon_*` part of the `_solve_experiment` record. |

`_solve_experiment` keeps its staged capture, which two tests and `gap_attribution.py` use. Its results now carry the
identity `research-capture-v1` instead of `protected-canyon-v1`.

Checks: `tools/compare_native_builds.py` finds all 509 cases bitwise identical to 99d75b03, serial and OpenMP; only the
build identity differs. A further 384 turbulence solves (volume and layer, all option combinations) and every batch data
type are bitwise identical with 1 and 3 threads. Native tests: 62 of 62 with AppleClang, GCC 16 and the sanitizers.
Python: 1959 pass, 8 skipped. The comfort run takes the same time; a single-layer turbulence evaluation takes about
0.1 ms longer.

Still open in the turbulence code: N3, the nine gradient volumes allocated up front, and the unused `matMult`.
