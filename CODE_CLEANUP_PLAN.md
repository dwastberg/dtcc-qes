# Code cleanup before publishing: review and plan

## Context

`main` (a2dc681, 0.1.0b7 + Unreleased) has accumulated many features since the
cleanup recorded in `docs/CODE_REVIEW_2026_11.md`: wake=3, wake_blend, the stop
rule, transport/mixing-length options, comfort datasets and turbulence changes.
The goal is a tidy, publishable code base that **changes no functionality**:
- the same fields, diagnostics and metadata;
- the same public API.

The one exception is the native/policy identity string, which changes whenever
native source changes.

How this was reviewed:
- Three read-only sweeps: the Python package, the native core, and repo/packaging cleanliness.
- Spot checks of the main claims.

Decisions taken (from the user):
1. **Native cleanup:** batch all of it and re-qualify once with `tools/check_policy_compatibility.py`.
2. **Unreachable inherited QES code:** delete all of it, NonLocalMixing included, and record the removals in PROVENANCE.md.
3. **Publishing:** start a fresh public repo. Qualification evidence, studies and research move to a private archive (this repo, tagged).
4. **Research hooks** (`_experiment`, `_solve_experiment`/`_solve_trace`, protected canyon, canyon test hooks): keep them, but isolate and label them research-only.

When approved, this file is copied to `CODE_CLEANUP_PLAN.md` at the repo root (plans live in the repo). Work happens on branch `cleanup/publish`, with short commits and no attribution lines.

---

## Overall assessment

**Architecture is sound.** The layering works:
- a thin Python facade (`wind.py`) over pure-Python geometry preparation (`_city`, `_footprints`, `_auto_grid`);
- a nanobind bridge (`src/cpp/bindings.cpp`);
- a DTCC bridge layer (`src/qes_core/dtcc/`);
- the vendored QES core.

Immutable spec dataclasses (`Solver`, `Turbulence`, `Parameterizations`, profiles, `VerticalGrid`, `Footprints`) with `to_dict`/`from_dict` are a good pattern. The policy identity hash in CMake is a strong reproducibility guard.

**Main problems:**
1. **Repetition, not structure.**
   - Validation helpers are re-written by hand in place of `_validation.real/integer`.
   - Ring, polygon and grid checks are copied between `_city.py` and `_footprints.py`.
   - `wind.run`, `wind.prepare` and `preview_grid` repeat a 14-parameter signature and the same opening block.
   - `result.sample` and `result.sample_points` each re-implement interpolation.
   - Five JSON-cleaning walkers and five `from_dict` blocks do the same job.
2. **Large functions and mixed modules.**
   - Longest functions: `_city.prepare_domain` (238 lines), `result.sample_points` (216), `_footprints.prepare_footprints` (203).
   - `wind.py` mixes the facade, native marshalling and about 80 lines of provenance assembly.
   - Docstrings read like changelogs; `run()` alone has about 90 lines of docstring.
3. **Native core.**
   - Inherited code that the bridge can never reach (~1.5k lines).
   - A stress divergence that is computed on every turbulence run and never read: six full-volume arrays, wasted work.
   - About 400 shared lines between StreetCanyon and StreetCanyonModified.
   - The solid-cell test is written out ~67 times next to an unused `isSolid` helper.
4. **Repo cleanliness blocks publishing.**
   - `docs/data` is 1.7 GB, and 187 of its files contain local `/Users` paths.
   - The sdist rules list three files deleted in a2dc681, and `check_artifacts.check_sdist` requires them.
   - The sdist walks the filesystem, so `.claude/settings.local.json`, untracked docs and AIJ data get in.
   - The `dtcc-core` dependency is a git branch. There is no CI.
   - About 30 dangling links to deleted plan files (README, CHANGELOG, docstrings, native comments, PROVENANCE).

---

## Phase 0: Baseline and safety net (no edits)

1. Create branch `cleanup/publish` from `main`. First commit: add `mixing_length_bound` and `inflow_tke` to `datasets._TurbulencePayload`, with a round-trip test (see "Bugs found").
2. Record the baseline on both backends (OpenMP and serial):
   - `uv run pytest` (warning-strict);
   - native tests with `DTCC_QES_BUILD_TESTS=ON`, plus an ASan/UBSan Debug build.
3. Freeze reference outputs from the baseline wheel. Reuse `tools/compare_native_builds.py`:
   - its `stage_package` and the 429-case matrix;
   - `tools/benchmark_prepared_wind.comparable` for metadata.

   Every later phase compares against this. It must match exactly, except for the declared identity and timing fields.
4. Record the baseline native identity and `sizeof(Monitor)`/`sizeof(Domain)`; the prior review needed a declared `monitor_bytes` difference.

---

## Phase 1: Python package (no native identity change)

These are behaviour-preserving refactors. Each gets its own commit, and each runs pytest plus the Phase 0 comparison.

### 1a. Shared validation, serialization and grid helpers
- **Validators:** use `_validation.real` / `integer` everywhere.
  - Hand-written copies: result.py:504, :667; turbulence.py:65, :114; geometry.py:319; _footprints.py:523-541.
  - Where code checks "nonnegative, then `<= 0`", use `positive=True`: comfort.py:171, :435; wind.py:722.
  - Drop the `number`/`_number` aliases. Error text must stay identical; tests check messages.
- **`from_dict`:** add one `from_mapping(cls, data, label)` helper in `_validation.py` and use it in all five places (turbulence, parameterizations, solver_control, profiles, vertical_grid).
  - Let `profile_from_dict` use `versioned_mapping(version=2)` instead of its own check.
- **JSON cleaning:** add one `_jsonable` walker that replaces `comfort_dataset._plain`, `_comfort_weather._json_safe`, `quality._strict` and `SamplingSupport.to_dict.plain`.
  - Check the type handling first; merge only walkers whose output is identical.
  - Give `GeometryReport` and `QualityReport` a shared `_FrozenReport` base.
- **New `_grid.py`:**
  - Native limit constants: `MAX_CELLS_PER_AXIS = 10000`, the int32 index limit and the extent limit.
  - `cell_centres(faces)` (8 sites), `uniform_faces(n, res)` (float32 cumsum sites only) and the float32 coefficient check (3 sites).
  - Keep the float64 `np.arange` sites in geometry.py separate: unifying them changes rounding.
- **New `_constants.py`:** logger name `"dtcc-qes"` (7 sites), default reference height 10 / roughness 0.1, chunk size 65536, `EPSG:3006`, gust factor 1.85, open exposure 0.03.
  - VON_KARMAN stays exported from `profiles`.

### 1b. Geometry preparation: `_city.py` vs `_footprints.py`
- Move the shared checks into helpers in `_city.py` (or a new `_rings.py`) and call them from both modules:
  - ring/vertex validation (_city:149 vs _footprints:126);
  - polygon validity (4 sites);
  - the two-cell clearance (_city:414 vs _footprints:569);
  - base-elevation and terrain checks;
  - the native-array dict;
  - the STRtree pair loop (4 sites, including geometry.py:195).
- Error messages must stay identical.
- Remove the unneeded lazy import at `_footprints.py:648`.

### 1c. `result.py`
- Use the existing `solid_mask` property at the 7 inline sites (result.py:556, 560, 770, 772; datasets.py:396; geometry.py:217, 385).
- One `_require_turbulence()` for the 5 repeated error messages; one `_nearest_index` (4 sites); one shared `_contributors` in `_SampleStatistics`.
- Extract the wake and stress interpolation shared by `sample` and `sample_points` into private helpers.
- **Do not** merge the speed formulas (`hypot.reduce`, `linalg.norm`, `sqrt(sum)`): they round differently. Only merge sites that already use the same formula.
- Check the inflow TKE table in one place (turbulence.py:118 vs result.py:143).
- `to_dtcc`: add a local `_flat(a)` for the 7 repeated `.transpose(1,2,0).reshape(-1).copy()` calls.

### 1d. `wind.py` facade
- **Shared opening block:** add `_resolve_request(...)` → `(turbulence_spec, profile_spec, exclusions, grid)`, used by `run`, `prepare` and `PreparedWindModel.run`.
  - It covers: resolve turbulence, check the solver type, resolve the condition, check inputs, warn, validate the grid.
- **Shared runner setup:** add `_open_runner(...)`, used by `_prepared_model` and `_solve_prepared` (eligibility, exclusion warning and `runner.prepare`).
- **Provenance:** move metadata assembly (`_result_from_native` provenance, `_wake_metadata`, `_timing_report`, `_dtcc_version`) to `_provenance.py`.
  - Tools import `wind._timing_report`, `_native_condition`, `_layer_heights` and `_dtcc_version`. Re-export them from `wind` until the archive split.
- **Signatures:** keep the three explicit signatures (IDE help and docs), but define the shared defaults once as module constants.
- **Docstrings:** cut the `run()` docstring to a reference of its arguments. Move the narrative to `docs/` (README already covers most of it).
- **Dead code:**
  - Remove the unused `profile` parameter of `_preflight_eligibility`.
  - Remove the unreachable `len != 6` branch (wind.py:753).
  - Remove the duplicate lazy `profiles` import (wind.py:672).

### 1e. Datasets and comfort
- Give `QESWindDataset` and `QESWindComfortDataset` a shared private helper for city → grid → footprint plan → profile, instead of the comfort dataset borrowing `__call__`/`validate` by assignment.
- Add a shared `_xy_bounds()` (3 sites).
- Fix the import cycle between `datasets` and `comfort_dataset`: comfort imports what it needs from a neutral `_dataset_common.py`, and `datasets` re-exports the comfort dataset at the top.
- `comfort_dataset._directional_assessment` vs `comfort._prepare_results`: share the per-run sampling and GEM loop, with the sampling method and cropping as parameters.
  - The GEM metadata builder is shared, but its two callers keep their current `source` and `limitations` values, so metadata stays the same.
- Share the 16-sector definition, the wrapped angle difference, the valid-hour rule and the month extraction.

### 1f. Names, exports and small dead code
- Rename `_log.py` → `_logmath.py` (it holds shifted-log maths, not logging).
- **`__all__`:**
  - Add `check_geometry` to `wind.__all__`; README documents it.
  - Add `__all__` to `result`, `solver_control`, `turbulence`, `vertical_grid`, `parameterizations`, `quality`, `geometry` and `footprints`.
  - Keep `LAWSON_2019`; it is public in the CHANGELOG.
- **Small dead code:**
  - The unreachable `tolerance <= 0` (comfort.py:409).
  - The redundant inner `np.errstate` (`_auto_grid.py:52`).
  - The unused `roughness_length` argument of `_evaluate` in three profile classes.
  - The never-filled `experimental`/`covariance_model` reads in `quality.py:73`. Keep the keys with value `None` if they appear in `to_dict`, so the report schema is unchanged.
- Remove lazy imports that are not needed (geometry.py:315, solver_control.py:188/242, quality.py:84, vertical_grid.py:186). Keep the intentional `dtcc_core.builder` lazy import (wind.py:628).

### 1g. Isolate the research hooks (kept)
- Move the `_experiment` path out of `wind._solve_prepared` into `dtcc_qes/_research.py`, with `solve_experiment(model, profile, solver, **options)`. `_solve_prepared` then has no research branch.
- `metadata["experiment"]` and `physical_model_identity` are written only on that path.
- Add a header to the module saying it is research-only, unqualified and not part of the public API.

---

## Phase 2: Native batch (one re-qualification)

All native edits are in one batch, so the identity changes once.
- **Keep:** `using namespace std` in headers (overload resolution on float `abs`/`cos`/`pow`); the float32/float64 solver kernels; the alpha1/alpha2 arithmetic.

### 2a. Delete unreachable inherited code
- **Stress divergence:**
  - `TURBGeneralData::divergenceStress` and `derivativeStress`;
  - the six arrays `div_tau_*` and `tmp_d*`;
  - `flagCompDivStress`;
  - `TURBWall::comp_stress_deriv_finitediff_stairstep` and both `setWallsStressDeriv`;
  - the monitor-checkpoint call at wind_runner.cpp:487.

  Nothing reads these. The expected result is identical outputs with less turbulence time and memory.
- **Log-law walls (flags 0/1):** `set_loglaw_stairstep` in TURBWallBuilding/Terrain, the flag-0 branches, `set_loglaw_stairstep_at_id_cc`. Then collapse the duplicated TURBWallBuilding/Terrain constructors and dispatch.
- **Fixed turbulence options:** `sigConst` and `util/Vector3Float.h`; background mixing; `NonLocalMixing.cpp` with its virtuals in Building.h/PolyBuilding.h. Keep the bridge's "unsupported code fails before allocation" checks.
- **`streetCanyonFlag == 2`** (WINDSGeneralData.cpp:403): remove it, and remove the matching case from `tests/native/check_contacts.cpp:128`.

### 2b. Remove unused declarations and leftovers
- **WINDSGeneralData:** `pi`, `vk`, `base_height`, `id`, the Domain constructor plus the private default constructor, and the `PBSTR`/`PBWIDTH`/`LIMIT` macros.
- **TURBGeneralData:** `mixingLengths`, the WGD-only constructor, the undefined default constructor, `bldgH_mean`/`bldgH_max`/`terrainH_max`.
- **Other classes:**
  - `LocalMixing`: `NetCDFOutput*` and unused includes;
  - `Domain(Vector3Int, Vector3Float)` and `util/Vector3Int.h`;
  - `qes::log::writef`;
  - `PolyBuilding()`;
  - `x_cent`/`y_cent` become locals;
  - the private default constructors of the TURBWall classes.
- **Impossible flag checks:** comparisons against `icellflag` 7, 8 and 11 across StreetCanyon, StreetCanyonModified, Rooftop, UpwindCavity, PolygonWake, PolyBuilding, Sidewall and PolygonBlendedWake. These are integer tests only. Update the flag comments in WINDSGeneralData.h:153 and TURBGeneralData.h:116.
- **Commented-out code:** all listed blocks (WINDSGeneralData.cpp, TURBGeneralData, StreetCanyon*, Rooftop's `// unused-variable`, NonLocalMixing is already deleted, cpu_float32 index comments).
- **Simplify by keeping only the last write:**
  - `z0`, written three times in WINDSGeneralData.cpp;
  - `u0_h`/`v0_h`, set before `useLaterReference()` sets them again;
  - `height_eff`, recomputed.
- **Includes:** the unused `divergence.h` include in wind_runner.cpp. Include only `api/wake_model.h` instead of `SpreadingWake.h`. Move StreetCanyonModified's includes to the top.
- Make the non-inline functions in `CanyonRoofAudit.h`/`CanyonWAudit.h` `inline`.
- **Not removed:**
  - `street_intersection_flag`: it appears in metadata and probe formats, so removing it changes output.
  - The multi-sensor arrays in LogProfile: leave them unless removal is shown to be bitwise identical.

### 2c. Merges that are bitwise safe (no change to floating-point order)
- Use `isSolid` (integer) at the ~67 inline sites, or rename it to a clearer helper.
- One rotated-frame vertex projection member helper (5 sites, the same float types).
- The aspect-ratio clamp and Lr formula helper in PolygonWake.cpp (144-169 = 242-267).
- One double-precision `smoothstep` (3 sites).
- `cross`/`on_segment`/`intersects` in model_inputs.cpp reuse `facade_runs::` (FacadeRuns.h).
- **StreetCanyon / StreetCanyonModified:**
  - share the reference-cell velocity averaging (SC 233-295 = SCM 272-334), the vertex projection and the face normal;
  - leave the downstream search loops separate.
- **wind_runner.cpp:**
  - one canyon-counter reset;
  - one `CanyonData` copy;
  - the float32/float64 workspace branches become a template;
  - one coordinate copy and one thread-count probe.
- **bindings.cpp:**
  - one `make_building_arrays(...)` helper for `prepare` and `_pedestrian_preflight`;
  - one exception-translation helper;
  - use the existing `F()`/`E()` macros for the result dicts;
  - name the policy constants 100, 3 and 25 (control_bindings.h, pedestrian_policy.cpp, solver_control.cpp).
- **Do not merge:**
  - the point-in-polygon variants, shoelace area and R-scale `pow` variants (different precision);
  - the u/v/w blocks in PolygonWake;
  - the `upwind_rel_dir` wrap (PolygonWake uses `M_PI + 0.0001`);
  - the grid-index rounding variants.
- **Research hooks:** put `_solve_experiment`, `_solve_trace` and `_test_canyon_failure` in a clearly marked research section, or a separate `research_bindings.cpp`. They stay registered under the same names.

### 2d. Native documentation
- **PROVENANCE.md:**
  - add BlendedWake, PolygonBlendedWake, TallBuildingZone, AngleFade, FixedSpan, CavityFrame, FacadeRuns, the Canyon* headers and PhysicalCanyon*;
  - record everything deleted in 2a/2b, with a pointer to the upstream commit;
  - fix the stale cut-cell/OptiX/HAS_CUDA text and the orphaned fragment at lines 182-183.
- **License headers:** add the QES GPL header to the 28 derived files that lack one. Add SPDX headers to the files written for this project (`dtcc/`, SpreadingWake, BlendedWake, …).
- **Comments citing deleted plan files:** replace them with the short rationale itself, or with a link to a doc that still exists. Sites: solver.h:28, :49; policy_types.h:30; wind_config.h:88; wake_model.h; WINDSGeneralData.cpp:454; SpreadingWake.*.

### 2e. Re-qualification (one pass)
1. Build both backends. Run native tests plus ASan/UBSan.
2. Run pytest on both backends.
3. Run the Phase 0 field comparison: it must match exactly.
4. Run `tools/check_policy_compatibility.py` (frozen S7 workers). If removed members change `monitor_bytes`, declare it the way the prior review did.
5. Record the new native identity in the CHANGELOG under Unreleased ("Code cleanup; no change to results").

---

## Phase 3: Tests and tools

- **Evidence skip rule:** replace the text-matching skip in `tests/conftest.py` with the explicit `evidence` marker on the tests that need `docs/data`. Today any module mentioning "docs/data" is skipped whole.
- **Test plumbing:**
  - One `ROOT` and `sys.path` setup in the root conftest, instead of 19 + 27 local copies.
  - Move the shared helpers (`solve`, `run`, `manufactured`, `building`) into `tests/fixtures/`.
  - Stop tests importing each other (`from test_comfort_dataset import weather`).
  - Add a skip guard for the unguarded `c++` call in `test_covariance_limiter_v2.py`.
- **Split the tests:**
  - **Public package tests** exercise `dtcc_qes` and the native build only.
  - **Archive tests** exercise study tools, `docs/data`, `validation/`, `research/` or `experiments/`. About 51 modules load `tools/`; classify each one.
- **Split the tools:**
  - The public `tools/` keeps only what the build, the public tests or the release check need: `check_native_symbols`, `make_native_fixture`, the native probe sources CMake builds, `compare_native_builds`, `check_policy_compatibility` and its dependencies, `wheel_runtime_smoke`, `check_artifacts`.
  - Everything else goes to the archive: `plot_*`, `diagnose_*`, the stage study runners, `publish_*`, and the orphans (`benchmark_unified_v2`, `check_unified_v2_wheel`, `replay_geometry_v2`, `study_solver_defaults`, `publish_prepared_wind`, `publish_solver_policy`).
- Move `tests/physics_reproductions/` (not collected by pytest) to the archive.
- Merge `demo/` into `examples/`. `demo/wind_dataset.py` overlaps `examples/city_dataset.py`.

## Phase 4: Docs and packaging

- **README:**
  - Fix the stale stop-rule paragraph (README:245-251). It says velocity is opt-in; it is the default.
  - Fix the matching user-facing string in `datasets.presentation_limitations` (text only).
  - Fix the dead links at README:156, 172, 229, 378 and 379.
  - Fix the claim that "experiments/ is Git-ignored".
  - Add a `pip install` section.
- **CHANGELOG:** fix the dead links at CHANGELOG:169, 225 and 238, and the links into `experiments/`. Convert links to absolute URLs for the PyPI page.
- **Docstrings:** fix the citations of deleted files (turbulence.py:30, :35; wind.py:536; profiles.py:448; solver_control.py:132; parameterizations.py:46).
- **`docs/`:**
  - The public repo keeps the user documentation: wind-comfort, wind-profiles, building-contacts, solver-control, solver-control-requalification, spreading-wake, angle-fade, tall-buildings, SAMPLING_DIAGNOSTICS, upstream-license-report, and `WIND_COMFORT_DATASET.md`.
  - Qualification reports, stage notes, solver-control-s0…s9, CODE_REVIEW_2026_11 and the root investigation notes go to the archive.
  - Keep a short `docs/validation.md` summary that links to the archived evidence (Zenodo DOI or archive repo).
  - `test_user_documentation.py` runs README and doc snippets, so keep it passing.
- **pyproject.toml:**
  - Remove the three deleted root files and the `dtcc-qes/**` pattern from the sdist rules.
  - Make the sdist explicit, so that only listed paths go in; check the exact option name for scikit-build-core 1.1.
  - Add metadata: `authors`, `urls`, `keywords`, and Python/OS/license/topic classifiers.
  - Declare `pydantic` directly, and `matplotlib` as a `plot` extra.
  - Relax the `numpy>=2.5.4` floor if the tests allow it.
- **Rewrite `check_artifacts.check_sdist`** for the new layout, and build an sdist from a clean clone as a check.
- **`.gitignore`:**
  - Remove the contradictory `/docs/*`, `/experiments/`, `/research/` and `/openfoam/` ignores; those trees leave the public repo anyway.
  - Fix the `lib/-` typo and add `.claude/`.
- **QES-Public submodule:** drop it and pin its URL and commit in PROVENANCE.md.
- **CI:** add a GitHub Actions workflow with both backends on Linux and macOS: build, then pytest, then a wheel smoke test.
- **Outside this repo:** `dtcc-core` currently comes from the `dev/qes-updates` branch. A PyPI release needs a released dtcc-core with these APIs.

## Phase 5: Archive and fresh public repo (NOT executed; the user decides after Phase 4)

**Scope of this execution: Phases 0–4 only.** Stop after Phase 4 and report.

Phase 3 and 4 moves happen inside this repo; nothing is deleted from history:
- Archive-bound tools, tests, docs and notes move into a top-level `archive/` folder.
- The sdist, pyproject and `check_artifacts` exclude `archive/`.
- `docs/data`, `validation/`, `research/`, `experiments/` and `openfoam/` stay where they are, so Phase 5 can still choose how to split.

Proposed Phase 5, for later decision:

1. Tag the cleaned `main` as `archive/pre-publish`. Keep this private repo, with its full history, `docs/data`, `validation/` (AIJ data whose redistribution review is pending), `research/`, `experiments/`, `openfoam/` and the archived tools and tests, as the evidence archive.
2. Build the public tree: `src/`, the public `tests/` and `tools/`, `examples/`, user docs, README, CHANGELOG, LICENSE, NOTICE, pyproject, CMake, `uv.lock`.
   - Check it has no `/Users` paths and no AIJ data.
   - Start the public repo from one initial commit. This also drops the personal author email from its history.
3. Hand the new repo to the user; creating the GitHub repository is their step.

---

## Bugs found (they change behaviour, so they're excluded from the cleanup)

**Order:** fix the bugs after the cleanup, with one exception: the
`_TurbulencePayload` gap is fixed before the Phase 0 baseline.

Why after:
- The cleanup is proved correct by exact output identity against one baseline. A fix that changes results in the middle would break that proof.
- The physics bugs (PolygonWake `ceil`, TallBuildingZone holes) change wake fields. Each needs its own predeclared mechanism test and AIJ/comfort check, plus its own native identity. They should be their own small, separately validated commits, not part of a refactor.
- After the cleanup the code involved is smaller and less duplicated (the wake helpers), so each fix touches one place.

Exception: the `_TurbulencePayload` gap is Python-only and leaves existing requests unchanged; it only accepts two currently rejected options. Fix it, with a test, before Phase 0 so the baseline includes it.

The double `prepareWake` call is checked during Phase 2. If the outputs are identical, removing it is cleanup; otherwise it stays on this list.

The list:
- **`datasets._TurbulencePayload`** lacks `mixing_length_bound` and `inflow_tke`. Dataset requests therefore reject options that `Turbulence.to_dict` emits.
- **`PolygonWake.cpp:204-205`:** `ceil((...)) / dx - 1` has a misplaced parenthesis, probably inherited from upstream.
- **`TallBuildingZone` point-in-polygon** ignores ring offsets, so courtyard holes count as inside.
- **`applySpreadingWake`** calls `prepareWake` twice per building (WINDSGeneralData.cpp:476, :495). Remove the second call only if the outputs are bitwise identical; otherwise list it here.
- **`TURBWall.cpp:316`:** `toy - tox` typo. It is in dead code that 2a deletes.
- **`_city.default_domain_top`:** its docstring says the dataset adapters share it, but the comfort dataset uses its own rule.
- **`tools/feature_merge_baseline.py:123`** uses the removed `wind.SolverControl`. It goes to the archive.

## Verification

- **Per commit:** `uv run pytest` (OpenMP build), plus the Phase 0 field and metadata comparison for any change under `src/`.
- **End of Phase 1:** pytest on both backends. The comparison must match exactly; the native identity must be unchanged.
- **End of Phase 2:** the full gate in 2e.
- **End of Phase 4:**
  - Build an sdist and a wheel from a clean clone.
  - Run `tools/check_artifacts.py` and `tools/wheel_runtime_smoke.py`.
  - Install the wheel in a fresh venv and run `examples/single_building.py`.
  - `test_user_documentation.py` passes.
  - grep the public tree for `/Users/`, `dagwastberg` and links to deleted files: no hits.
- **Size:** report the line count of `src/`, before and after.

---

## Results of Phases 0–4 (2026-11-23, branch `cleanup/publish`, 18 commits from `a2dc681`)

**Outcome:** no change to results; the native identity moved from `7f78071b…` to `44c07dbd…`.

### Evidence

- **Python layer:** `build/cleanup-20261123/golden.py` records fields, samples, probes, quality reports, comfort maps, geometry checks, profiles and metadata for 34 run groups. They are identical to the baseline after every Phase 1 commit, and after Phase 2 apart from the native identity.
- **Native layer:** `tools/compare_native_builds.py --baseline 691d0f8 --candidate HEAD` covers all 509 cases (5,508 records) on OpenMP teams 1/2/4/8 and serial; only `_policy_revision` differs.
- **Fixtures:** the audited-physics fixtures were regenerated on both backends. Their arrays are bitwise unchanged; only the identity and source hashes in the metadata changed.
- **Frozen S7 workers:** all 24 give the same fields, diagnostics and decisions before and after the cleanup; only `peak_rss_bytes` differs.
  - `check_policy_compatibility.py` fails identically on the pre-cleanup baseline (`release-online-02`), because the frozen S7 values predate the 0.1.0b5 physics changes. That failure is pre-existing.
- **pytest, repository:** 2,248 passed and 34 skipped on OpenMP, with the same 4 failures as the baseline. Serial: 2,252 passed.
- **pytest, from the sdist:** unpacked sdist, wheel built from it, fresh venv: 1,911 passed and 20 skipped, with the same 4 failures.
- **Release checks:** `wheel_runtime_smoke.py` passed, `check_artifacts.py` passed on both the sdist and the wheel, and an sdist built from a clean clone has the same file list.
- **Native tests:** release OpenMP, release serial and Debug ASan/UBSan runs show no sanitizer reports; `check_native_symbols` passes. `wake_blend` fails as on the baseline (see below).
- **Size:** native core 16,447 → 14,637 lines. Python 6,886 → 6,991 lines: duplication moved into documented helper modules (`_grid`, `_assembly`, `_research`), so the count is slightly up.

### Deviations from the plan

- **No `archive/` folder.** Study tools compute their root as `parents[1]`, import sibling tools by bare name, and are hashed by path in the `docs/data` evidence checks; moving them would break the archived workflows.
  - Instead, archived tests carry the `archive` marker and evidence-reading tests carry `evidence`; the old text-matching skip is gone.
  - The explicit sdist include list in `pyproject.toml` is the manifest of public files, and `check_artifacts.py` enforces it.
  - `tools/README.md` lists the public tools.
- **`QES-Public` submodule kept:** `tools/make_reference.py` (public) regenerates references from it.
- **Not merged, because their arithmetic, overloads or messages differ:**
  - `smoothstep`: FMA contraction differs across a function boundary;
  - the canyon reference averaging: `abs` overloads and observer events;
  - the JSON walkers, `from_dict` version checks and the comfort assessment loops;
  - sample/probe interpolation: different algorithms.
- **`streetCanyonFlag == 2` kept:** it is the only path the native ring test uses into `StreetCanyonModified`.
- **`isSolid`/`isTerrain`/`isBuilding` deleted** rather than adopted at the 67 inline sites.
- **`.gitignore` rules for `docs/`, `experiments/`, `research/` and `openfoam/` kept:** they protect local data in this repository. A fresh public repository needs its own `.gitignore`.
- **Your uncommitted `pyproject.toml` edits** (removing the deleted root docs and the research/experiments includes) were merged into the packaging commit `e244b54`.

### Known issues, unchanged by the cleanup

- **Thread-team preflight tests:** 4 tests in `test_native_preflight.py` fail on the 14-core Mac.
- **`wake_blend` native test:** the `profiles` check (centreline deviation of `c = 0.072`) fails. CI excludes it but still checks that test's other parts.
- **Bugs listed above** (PolygonWake `ceil`, TallBuildingZone holes, `prepareWake` called twice) are not addressed.

### Open before publishing (Phase 5 and outside this repository)

- **dtcc-core:** a release with the APIs this package uses; `pyproject.toml` still points at the `dev/qes-updates` branch.
- **Metadata:** `authors` and `[project.urls]` (repository URL, citation) are left for the user to fill in.
- **AIJ reference data:** redistribution review.
- **Fresh public history:** build it from the sdist file list plus `.github/`, `.gitignore` and `uv.lock`.
- **CI:** written but not yet run on GitHub.
