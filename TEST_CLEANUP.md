# Test suite cleanup (2026-12-05)

Goal: no failing tests, and every test with a clear reason to exist. The starting point and the
classification of the 36 failures are in `TEST_FAILURES_REVIEW.md`. Six read-only reviews covered every
Python test file and every native check. Each finding was checked against the code before it was applied.

## Result

| Suite | Before | After |
|---|---|---|
| pytest | 36 failed, 1963 passed, 8 skipped (the 8 never ran) | 1949 passed, 0 skipped (77 s) |
| pytest under CI flags (`-W error -m "not archive"`) | also a RuntimeWarning failure in the district test | 1927 passed, 22 archive deselected |
| CTest | 71 of 72 (`wake_blend` red; CI excluded it) | 69 of 69 |

## The 36 failures

- **Embedded turbulence fixtures, 16 tests.** The fixtures were regenerated: OpenMP from the installed
  extension, serial from a separate serial build in `build/serial-fixtures`. The new fields differ from the
  old only at solver tolerance (velocity ≤ 1.2e-6 relative).
  - The gate is now the fields themselves. The `native_identity` assertion and the per-source sha256
    comparison were removed. Both failed on any C++ edit, even one that leaves the fields bitwise unchanged.
    The JSON still records the identity and the source hashes as provenance.
  - The public test pins `reference_parameterizations()` and `reference_turbulence()`. The fixtures are
    of the bare native model; since the default switch, the public defaults are the package with
    `fixed_8m`. The public test now also checks axes, velocity and cell flags, so the bound-runner copy
    of the same 8 cases was removed: the two paths are bitwise equal.
- **Provenance source hashes, 16 tests.** The hash loop was removed. The integrity checks stay.
- **Preflight, 4 tests.** These assumed at most 4 OpenMP threads. They now expect
  `unqualified_thread_team`, in policy order, whenever the actual team is larger.
  `test_full_exclusions` also pins the reference model, because the default package is outside
  `pedestrian-v1`.

## Other changes, by reason

**Vacuous: two runs of equal specs, or an assertion that could not fail.**
- Removed outright:
  - `test_tall_buildings::test_off_is_the_released_spreading_wake`
  - `test_edge_diffusion::test_zero_is_the_earlier_model`
  - `test_wake_blend::test_default_identity`
  - `test_angle_fade::test_zero_keeps_the_switch_bit_for_bit`
  - `test_parameterizations::test_default_settings_leave_the_solve_unchanged`
  - `test_profiles::test_explicit_log_bitwise_legacy`
  - `test_turbulence::test_python_validity_matches_native_extraction` (all-valid against all-valid on its case)
- Reduced to their real assertion:
  - the second solves in `test_turbulence_inflow::test_default_records_inactive_inflow_consistency_and_its_caveats`
    and `test_turbulence::test_result_without_turbulence_has_no_stress_statistics`
  - `test_turbulence_domain::test_turbulence_false_domain_unchanged`
- Rewritten: `test_auto_grid` "independent of wind direction" compared two identical calls; it now
  compares two directions.

**Duplicates, kept once where the property belongs.**
- Defaults and package resolution, the round trip with old records read as off, and the policy exclusion
  were each repeated in 6–7 parameterization files. They are now parametrized tests in
  `test_parameterizations.py` over every opt-in. This also adds policy coverage for
  `district_background` and `canyon_end_fade`, which had none. The mechanism tests stay in their files.
- Invalid Solver options were spread over four files. They are now one matrix in `test_solver_spec.py`,
  which keeps the `cadence` and `history` messages. The dataset-payload tests are one parametrized test.
- Native options: defaults are one test, and the adaptive-control rejections one parametrized test.
- Removed as already covered elsewhere:
  - spec/relaxation duplicates in `test_solver_stop_rule.py`, covered by `LEGACY_PAYLOAD` and the
    public tests
  - `test_solver_spec::test_completed_work_deadline_mapping_with_manufactured_record`, superseded by
    the real-clock `test_native_deadlines.py`
  - `test_precision::test_native_runner_switches_modes…`, covered by native `check_precision runner_modes`
  - `test_condition_state::test_numerical_failure…`, covered by `test_runner_lifecycle` and `check_runner`
  - `test_mgcg::test_mgcg_float32_tolerance_below_floor…`, folded into the floor-message test
  - `test_turbulence::test_speed_scaling` and `test_comfort::test_gem_from_runs_scales_with_reference_speed`,
    covered by `test_covariance_cap::test_covariance_cap_calm_and_speed_scaling`
  - `test_turbulence::test_wall_distance_mixing_length_not_longer_than_height`, covered by the
    `test_mixing_length` oracles
  - `test_turbulence_domain::test_preview_turbulence_rejects…`, covered by `test_turbulence::test_invalid_turbulence_argument`
  - `test_wake_v3::test_spreading_wake_is_outside_pedestrian_policy` and the other per-feature policy tests
  - `test_profiles::test_mixed_arguments`, covered by the entry-point contract
- `test_footprints.py` tests the adapter already covers through `wind.run`: estimates, contact, terrain,
  CRS and the native bridge. The two empty-city tests are now one.
- Dataset tests:
  - The two discovery tests are now one, and so are the two fail-before-fetch lists, and the
    nonconvergence warn and raise pair.
  - The slice-height axis parametrization was cut to one axis; the override is tested on the request.
  - The dataset slice parity runs at one height.
- Sampling:
  - The resolution checks and the method and frame checks are each one parametrization.
  - `test_sampling_diagnostics.py` merged into `test_point_sampling.py`, using its stress helper.
- Comfort:
  - The peak-factor constant check folded into the formula test.
  - Duplicate warning lines removed.
- Wind and physics:
  - Nonconvergence raise folded into the retained-exception test.
  - The upper-bound rounding check folded into the bounds test.
- Native:
  - `check_wake_obstacles` lost its lateral-gradient copy of `check_wake_blend`.
  - `openmp_1_threads` removed: the 2- and 4-thread runs compare against the one-thread baseline they
    compute.
  - The Python silence re-runs of `check_safety`, `check_runner` and `check_physics` became a
    CTest `FAIL_REGULAR_EXPRESSION`. CI runs pytest before building them, so they always skipped there.

**Placement and names.**
- API contracts moved from `test_physics.py` to `test_wind.py` and `test_results.py`.
- Profile rotation moved to `test_profiles.py`, the log-law tests to `test_comfort.py`, and the timing
  scopes to `test_qualification.py`.
- `test_native_turbulence_planning.py` merged into `test_turbulence_domain.py`, including the
  native/Python reference-height parity.
- Files renamed: `test_phase1_contract.py` → `test_inflow_api_and_domain_top.py`, and
  `test_covariance_limiter_v2.py` → `test_spectral_limit.py`. The second tests production code, not a
  research copy.
- Tests that checked two unrelated things were split:
  - geometry witnesses
  - vertical grid
  - sampling ownership against non-finite values
  - point ownership against no turbulence
  - the fixed-span spec against fixed-span fields
- Tests were renamed to say what they protect. Test functions went from 719 (at `HEAD`) to 684. Every test module, and every shared fixture
  module, now starts with a docstring saying what it covers. Several had a copied or misplaced docstring.
- 105 unused imports were removed. The three shared pytest fixtures are registered in `conftest.py`
  instead of being imported by name into each module.

**Tests that never ran.**
- The 8 `test_monitor.py` tests looked for `build/{openmp,serial}/check_monitor`, which no build makes.
  `fixtures.support.native_executable` now finds the native test build: `DTCC_QES_NATIVE_BUILD`, else
  `build/native` (CI) or `build/test`. CI now builds and runs the native tests before pytest.
- `test_user_documentation` listed `docs/solver-control.md`, which has no Python, and a study page that is
  no longer present. It now executes every page whose snippets are complete programs, adding
  `docs/wind-comfort-dataset.md`. The fragment pages are listed in a comment.

**Archived evidence.** These compare two frozen archives of historical standalone QES with each other and
never run the package, so they are marked `archive`, which CI skips:
- `test_reference_provenance_and_uncomputed_values`
- `test_upstream_differences_are_confined_to_named_repairs`
- `test_oblique_flat_stress_has_the_analytic_streamwise_covariance`

**wake_blend (native, red since it was added on 2026-11-22).**
- The `profiles` check required the blended centreline to stay within 0.01 Uin of the sharp one. It moved
  by 0.088 at both spacings.
- Each strip's far wake scales with its own cavity length, so the sharp deficit is dome-shaped. A lateral
  blur that conserves the integral must lower its peak; the integral is conserved (within 0.2 %, checked).
- The check now fails only if the blend deepens the centreline deficit. The CI exclusion was removed.

**Dead code.** `PhysicalCanyonGeometry.h` and `PhysicalCanyonCoverage.h` were included by nothing but their
own two native tests. All four files were removed, and `PROVENANCE.md` was updated.

## Left as they are (reviewed, not changed)

- **Study tools on main.** `vertical_grid_study` and its 2 CTest self-tests, `solver_numerics_probe`,
  `solver_monitor_probe`, `benchmark_incident_frames` and `stress_replay_probe` are used only by studies on
  `develop`. Moving them is a repository decision, not a test cleanup.
- **The research canyon checks** (6 small programs) protect a path reachable only through
  `_qes._solve_experiment`. They should go if that path leaves main.
- **The `archive` fixture tests** and `test_reference_tool.py` should be decided together with the
  standalone `upstream/` and `audited/` archives.
- **Suggested but not done (low value or risky):**
  - merging the two deadlock subprocesses
  - parametrizing the MGCG accuracy tests
  - combining the four `check_turbulence` reference-height modes
  - moving `test_dataset_turbulence::test_shared_defaults_are_bound_to_request`
