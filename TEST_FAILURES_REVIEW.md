# Review of the 36 baseline test failures (2026-12-05)

Working tree: `main` (05d65d6) plus the uncommitted default-package work. On this machine (14-core
arm64 Mac, OpenMP build, macOS 15.7.1), `uv run pytest` gives 36 failed, 1963 passed and 8 skipped.

**Verdict: none of the 36 is a code bug.** There are 20 test bugs: 16 turbulence-fixture tests and
the 4 preflight tests. The other 16, the provenance checks, should have their source-hash check
removed. The default-package switch gave two of the groups, C and E (9 tests), a second, hidden cause.

| Group | Tests | Root cause | Class |
|---|---|---|---|
| A. `test_turbulence_reference.py::test_physics_reference_provenance` | 16 (8 cases × serial/openmp) | Pins the sha256 of about 100 native source files | **Remove the source-hash check** |
| B. `test_turbulence_reference.py::test_bound_runner_turbulence_matches_audited_reference` | 8 | Stale fixtures: the native identity has changed since 2026-11-23 | **Test bug: regenerate the fixtures** |
| C. `test_turbulence.py::test_public_fields_match_audited_physics_reference` | 8 | Stale fixtures, plus the test now runs the default package | **Test bug: pin the reference model, then regenerate** |
| D. `test_native_preflight.py::test_preview_first_reason_matches_runtime_with_actual_team` | 3 | Assumes an OpenMP team of at most 4 threads | **Test bug** |
| E. `test_native_preflight.py::test_full_exclusions_are_finalized_and_copied_from_native_record` | 1 | Same thread assumption, plus the default package | **Test bug** |

## A. Provenance source hashes (16): remove the check

The test compares the sha256 of each native source in `CMakeLists.txt`, `src/cpp` and `src/qes_core`
with the hashes recorded in the fixture JSON. Any C++ edit makes it fail, a comment change included.
It has been red through 20 native commits since `bc73efc` (2026-11-23), so it no longer acts as a gate.

- **It repeats another check.** `fixtures/turbulence_reference.physics_reference` already asserts
  `metadata["native_identity"] == _qes.solver_policy_revision`, which identifies the native build.
  `make_physics_reference.py --check` compares the hashes again when someone deliberately checks the
  fixtures.
- **A serial build is needed to fix half of it.** After regenerating the OpenMP fixtures in a scratch
  copy, the 8 openmp cases pass and the 8 serial cases still fail. They can only be refreshed from a
  separate serial build.
- **Keep the rest.** The test's other assertions (schema, archive sha, dtypes, finite values, zeros
  outside the computed cells) all pass and are useful integrity checks.

**Fix:** delete the `for name, digest in metadata["sources"].items()` assertion, keeping the hashes in
the JSON as a record. Optionally, check only the current backend's directory.

## B. Native runner against the fixtures (8): stale, not wrong

Every case fails at `assert metadata["native_identity"] == _qes.solver_policy_revision`: fixture
`44c07dbd…` against the current build `89c67e1b…`. With the identity check bypassed, the current fields
compare as follows:

| Case | Velocity, max \|ΔU\|/U_max | Stress, max \|Δ\|/\|τ\|_max | k, max \|Δk\|/k_max | Iterations (fixture → now) |
|---|---|---|---|---|
| flat, flat_oblique | 0 | 0 | 0 (co_eps 1.7e-7 relative) | — |
| one_building | 3.7e-7 | 4.4e-6 | 2.2e-6 | 115 → 140 |
| building_thin_wall | 1.0e-6 | 1.4e-4 | 7.2e-5 | 643 → 584 |
| building_nonuniform | 1.2e-6 | 2.0e-4 | 1.5e-4 | 528 → 527 |

- **Size of the drift.** The velocity drift is at the solver tolerance (1e-5). The turbulence drift is
  that velocity change passed through the gradients. The mixing length is bitwise unchanged.
- **Thread count.** Results are the same with 1 and 14 threads.
- **Where it comes from.** The drift fits the perf commits that reordered floating-point work (P0.2 fused
  stress pass, P1.1 red/black SOR layout and NEON kernels). They change round-off and so the iteration
  count, without changing the physics.
- **The fix works.** Regenerating into a scratch copy (`make_physics_reference.generate`) makes all 8 pass.

**Fix:** regenerate `tests/fixtures/reference/turbulence/audited-physics/openmp` (and `serial` from a
serial build). `PERFORMANCE_OPTIMIZATIONS.md` (Milestone 4) plans this for the re-qualification after
the native work settles, so do it at that point.

**Note, not a bug:** one_building now needs 22 % more iterations (115 → 140). The other cases are equal
or faster.

## C. Public API against the fixtures (8): stale, and a hidden default-package bug

There are two causes:

1. **The same stale identity as B.** This masked the second cause.
2. **The test uses `wind.run(...)` defaults.** Since the default-package switch, these resolve to the
   tall zone, edge diffusion, the district background and `fixed_8m`. Against regenerated fixtures,
   the 2 flat cases pass and the 6 building cases fail. Stress differs by up to 5.7e4 relative and k by
   up to 1e2.

I missed this when I switched the defaults, because the identity check failed first.

**Fix:** pass `parameterizations=reference_parameterizations()` and
`wind.Turbulence(..., horizontal_gradient="local")`. With that change, all 8 public runs match the
regenerated fixtures bitwise, and the public path is bitwise equal to the native runner.

## D. Preview against runtime exclusions (3): environment assumption

The test asserts `result.solver["record"]["actual_threads"] in (1, 2, 4)` and that the runtime
exclusions equal the preview's. The preview leaves the thread team as `pending_runtime_checks:
["actual_thread_team"]`. At runtime, the 14-thread default team adds `unqualified_thread_team`, because
`pedestrian_policy.cpp:21` qualifies teams of 1–4. With `OMP_NUM_THREADS=4`, all 3 pass.

**Fix:** expect the preview's exclusions with `unqualified_thread_team` added exactly when
`actual_threads > 4`. Drop the `in (1, 2, 4)` assertion. `test_actual_eight_thread_team_is_finalized_in_fresh_process`
already covers a large team on purpose.

## E. Full exclusion list (1): thread team and the default package

This test fails for the thread team as in D. With `OMP_NUM_THREADS=4` it still fails on
`unqualified_model_settings`. That exclusion now appears because the default package is outside
`pedestrian-v1`. This second cause was added by the default switch.

**Fix:** handle the thread team as in D, and pin `parameterizations=reference_parameterizations()`. That
gives exactly the expected list, checked. Alternatively, add `unqualified_model_settings` to the expected
list, but that would change again once `pedestrian-v1` is re-qualified for the package.

## Product questions found on the way (not test failures)

- **Adaptive runs are never qualified on machines with more than 4 cores.** The default OpenMP team is
  every core, so adaptive `pedestrian-v1` runs on this 14-core Mac always carry `unqualified_thread_team`.
  The options are to cap the team at 4 in adaptive mode, or to qualify larger teams.
- **The default package is unqualified.** Every default run, an empty `City()` included, now carries
  `unqualified_model_settings` until `pedestrian-v1` is re-qualified (known follow-up).

## Suggested order

1. Now: the test edits in A, C (pinning), D and E. These leave the 16 B/C fixture tests red, and they stay
   red until the fixtures are regenerated.
2. At re-qualification (Milestone 4): regenerate the openmp and serial fixtures. B and C then pass.

**Resolved 2026-12-05** in the test cleanup (`TEST_CLEANUP.md`): all 36 pass. Unlike the suggested order above,
the fixtures were regenerated now, and the fixture gate is the fields, not the native identity.
