# MGCG review: stopping logic and smoother race

2026-12-03. Response to two High findings on the MGCG solver (P1.2, `4f4dcf9`,
`src/qes_core/solver/multigrid.cpp`), with the implementation plan.

| Finding | Verdict | Severity |
|---|---|---|
| 1. MGCG reports success without meeting the rule | Agree. Reproduced. | High |
| 2. Smoother data race at row ends | Agree it is a race. It gives no wrong numbers today. | Medium |

User guidance (2026-12-03): MGCG need not match SOR exactly; it should be
numerically close. It may diverge from SOR where the result is more likely to be
physically correct.

## Finding 1: stopping logic

### Reproduction

Baseline outcomes before the fix (current build; scratchpad `mgcg/base`):

| Case | Reported | Actual |
|---|---|---|
| ONE_BUILDING float32, `multiplier_change` tol 2e-7 | converged, 13 iterations | change 1.057e-5, 53 × tol |
| big block city float32, `multiplier_change` tol 1e-4 | converged, 23 iterations | change 1.054e-4 > tol |
| ONE_BUILDING float32, `fixed`, 40 iterations | 40 iterations | steps reach 1.6e-19; divergence rises from 3.3e-6 (iteration 13) to 4.8e-6 |
| FLAT, any rule, e.g. `fixed` 5 | `fixed_work` etc., 1 iteration | zero RHS; no CG iteration ran |
| ONE_BUILDING, `fixed` 5 | converged | change 0.22 ≫ tol |

### Causes (`multigrid.cpp`)

1. **Multiplier rule claims success at the residual floor** (L1437). The
   `rel_res <= 8·eps` branch reports `LegacyTolerance` and converged without
   checking the multiplier change.
2. **Zero RHS gets the rule's success label** (L1367). With zero RHS the solver
   reports 1 iteration under the rule's own success label, although no
   iteration ran. The FixedSweeps branch `rel_res == 0` (L1460) does the same.
3. **Non-finite values reported as a precision floor** (L1398–1410,
   L1477–1489). A non-finite `pAp`, `alpha`, `rz` or `beta` becomes
   `precision_floor`, which counts as converged under the velocity rule (the
   default). The documented contract is that numerical breakdown raises
   (`docs/solver-control.md`).
4. **Velocity rule accepts unmeasured stagnation** (L1453). The rule accepts
   `stagnant_steps >= 4 && rel_res <= 1e-4` as a precision floor. That is no
   measured floor: in float64 it would accept a stall 11 orders above
   rounding.
5. **Fixed rule always converged** (L1472). `fixed` reports converged
   unconditionally.
6. **History lacks the floor and the fixed-rule step** (L1617). The estimate
   history records `floor = 0.0`. For `fixed`, it also records a step of 0
   because the face step is never computed.

## Finding 2: smoother race

Cell (nx−1, iy, iz) has the same red/black colour as the next row's first cell
(0, iy+1, iz) when nx is even. Likewise, the `+nx` load in the last row of a
plane reads a same-colour cell when ny is even. Both are read in the same pass
while another thread may write them. This affects `smooth_coarse` (L847–853),
which runs in parallel when a level has ≥ 16384 cells, and the non-compact fine
smoothers `smooth0` (L699–705) and `smooth0_dot` (L810–816).

The coefficient on these faces is exactly 0, so for finite values the result is
deterministic. The race is still undefined behaviour under the C++/OpenMP
memory model, and it would hide real races from a thread sanitizer.

The compact fine path is not affected, because mask bits gate every load. The
`+plane` load at the top reads the zero pad, which nothing writes.

## Design decisions

**One measured floor for every rule: recursive residual ≤ 8·ε(Real)·‖b‖.**
Stopping here loses nothing physically:
- All remaining CG steps together can change A·x by at most the current
  recursive residual r_k, which is then ≤ 8ε‖b‖.
- The true residual cannot fall below the rounding of A·x in Real arithmetic,
  about ε‖|A||x|‖ ≥ ε‖b‖, and usually much more for smooth λ.

So further iterations cannot improve mass conservation. They only add rounding
noise: the fixed-40 run shows divergence rising from 3.3e-6 to 4.8e-6 past the
floor.

The rule replaces both the 8ε/16ε branches and the 1e-4 stagnation heuristic.
In float64 it is effectively "exact".

**Outcomes:**

| Outcome | When | `iterations` | Converged |
|---|---|---|---|
| `exact_solution` (new `Termination::Exact`) | RHS is zero or the grid is empty | 0 | yes, every rule |
| `precision_floor` | measured floor reached first, under every rule, including `fixed` | iterations run | velocity: yes (the SOR contract). multiplier and fixed: iff change ≤ tolerance |
| breakdown | non-finite or non-positive `p·Ap`, `r·z`, `alpha` or `beta` | raises `qes::RuntimeError` | — |
| `legacy_tolerance` | multiplier rule: step ≤ tolerance and rel_res ≤ 1e-3 | iterations run | yes |
| `velocity_estimate` | velocity acceptance below (unchanged) | iterations run | yes |
| `fixed_work` | `fixed` rule and iterations = `max_iterations` | `max_iterations` | iff change ≤ tolerance (as SOR) |
| `iteration_limit` | cap reached under another rule | `max_iterations` | no |

Breakdown cannot be a legitimate stop above the floor: A and the symmetric
V(1,1) cycle are SPD. Within float32 the sign of p·Ap is reliable while
λ_min/diag ≫ ε, which holds for grids below about 10⁴ cells across.

**Fixed rule stops at the floor.** This is a deliberate difference from SOR:
past the floor, steps are rounding noise that slightly degrades the field. The
early stop is labelled `precision_floor`, never `fixed_work`.

**Multiplier rule at the floor reports not converged** when the step exceeds
the tolerance. Example: ONE_BUILDING float32 at tolerance 1e-5 stops at
1.057e-5. Steps below the floor are not real changes, so claiming them would
claim precision that does not exist. That field's divergence (3.3e-6) is
already lower than SOR float32 at a converged tolerance of 1e-5 (5.6e-6).

**Velocity acceptance is unchanged.** It needs the energy ratio ≤ 0.1·tol and
the last face step ≤ 0.25·tol·U; the recorded estimate is the face step / U.
The history records:
- the face step for `velocity` and `fixed` stops;
- the SOR-formula floor 6·ε·max|λ|/(h_min·U), as information;
- `floor_trigger = "residual"` for MGCG floor stops (new value).

## Implementation plan

Global constraints:
- MGCG stays opt-in.
- SOR behaviour must not change.
- Native edits change `solver_policy_revision`; pedestrian-v1 is not
  re-qualified (2026-11-14 decision).
- Rebuild with `uv sync --frozen --all-groups --reinstall-package dtcc-qes`;
  build native checks in `build/test`.
- Commit messages are short, with no attribution.

Review focus (inputs that are easy to miss):
1. Even and odd nx/ny at coarse levels with ≥ 16384 cells, so the coarse
   smoother runs in parallel. Covered by the big-grid baseline comparison.
2. The non-compact (`OperatorStorage::Explicit`) fine path. Covered by the
   native compact/explicit agreement check.
3. A zero RHS under every rule, including `fixed` and `velocity` with an
   estimate. Covered by the Python contract test on FLAT.
4. A float32 tolerance below the floor. Covered by the regression tests.
5. A cached hierarchy reused across conditions after a breakdown. The existing
   `if (!success)` reset already drops the workspaces; there is no new test.

### Task 1: guard positive-side loads in the smoothers

Files: `src/qes_core/solver/multigrid.cpp` (`smooth_coarse`, and the
non-compact branches of `smooth0` and `smooth0_dot`).

- [ ] Guard the `+1`, `+nx` and `+plane` neighbour loads with `ix + 1 < nx`,
      `iy + 1 < ny` and `iz + 1 < nz`, mirroring the existing west-side
      guards. Hoist the row-invariant `iy`/`iz` conditions.
- [ ] Rebuild, then rerun the baseline script. Every field SHA must match the
      baseline, including bigA/bigB in float32 and float64, whose coarse level
      0 has ≥ 16384 cells.
- [ ] Time bigA/bigB and compare with the baseline (noise level expected).
- [ ] Commit: `fix(mgcg): guard same-colour neighbour loads in parallel smoothers`.

### Task 2: honest MGCG outcomes

Files:
- `src/qes_core/solver/solver.h`: add `Termination::Exact` and
  `EstimateReport::residual_floor`;
- `src/qes_core/solver/multigrid.h` and `multigrid.cpp`;
- `src/qes_core/dtcc/wind_runner.cpp`: `termination_name`, the converged
  mapping and `stop_estimate_data`;
- `src/qes_core/dtcc/solver_control.h`: name mapping, for exhaustiveness;
- `src/dtcc_qes/result.py`: `legacy_converged` for `exact_solution`, and the
  docstring;
- `docs/solver-control.md`: the MGCG outcomes paragraph;
- `tests/test_mgcg.py`, `tests/native/check_mgcg.cpp` and `CMakeLists.txt`;
- `CHANGELOG.md`.

Interfaces:
- `void require_positive_cg_scalar(const char *name, double value, int iteration)`
  in `multigrid.h` (namespace `dtcc_qes::solver`). It throws
  `qes::RuntimeError("MGCG breakdown: …")` unless the value is finite and
  > 0.
- `inline constexpr double mgcg_floor_residual = 8;` in units of ε(Real).
- `MGCGReport` keeps its fields. `termination` takes the new values, and
  `estimate->residual_floor` marks floor stops.

Steps:
- [ ] Write the failing Python contract test
      `test_mgcg_reported_outcome_satisfies_rule`. It is parametrized over
      FLAT and ONE_BUILDING, float32 and float64, and the rules
      {velocity 5e-4, velocity 1e-6, multiplier 1e-5, multiplier 2e-7,
      fixed 5, fixed 40}. It asserts:
  - multiplier rule: converged ⇔ change ≤ tolerance, or `exact_solution`;
  - `fixed_work` ⇒ `iterations == max_iterations`;
  - `velocity_estimate` ⇒ last estimate ≤ `velocity_tolerance`;
  - `precision_floor` ⇒ `floor_trigger == "residual"` and
    `iterations < max_iterations`;
  - FLAT ⇒ `exact_solution`, 0 iterations, converged;
  - `legacy_converged` ⇔ change ≤ tolerance or exact.

  Add regressions: ONE_BUILDING float32 at multiplier 2e-7 is not converged and
  ends at `precision_floor`; `fixed` 5 is not converged.
- [ ] Write `check_mgcg.cpp`:
  - `require_positive_cg_scalar` throws for NaN, ±inf, 0 and −1, and passes
    1e-300;
  - compact and explicit storage give the same MGCG faces within 1e-9·U in
    float64 (this exercises the fallback smoother with 4 threads);
  - a zero RHS gives `Exact` with 0 iterations;
  - float64 `fixed` with 3 iterations runs exactly 3.

  Add the CMake target and test.
- [ ] Run both and see them fail: the contract test fails on FLAT and on
      multiplier 2e-7; the native check fails to compile without the new
      symbols.
- [ ] Implement the stop logic as specified in the design table. Remove
      `stagnant_steps` and `best_rel`. Compute max|λ| and the face step once at
      the stop, for `velocity` and `fixed`.
- [ ] Wire the names in `wind_runner.cpp`, `solver_control.h` and `result.py`.
      Update `test_mgcg_stop_rules_and_calm_wind` to the new semantics.
- [ ] Rebuild. Run `tests/test_mgcg.py`, `check_mgcg`, and the solver suites
      `test_solver_stop_rule.py`, `test_precision.py`, `test_physics.py` and
      `test_solver_control.py`.
- [ ] Rerun the baseline script. Check that every case is within 5e-3 m/s RMS
      of its SOR reference, and that `velocity_estimate` fields are
      bit-identical to the baseline.
- [ ] Update the docs and the CHANGELOG (Unreleased → Fixed).
- [ ] Commit: `fix(mgcg): report exact, floor and breakdown outcomes honestly`.

## Results

Branch `fix/mgcg-review`, from `c7ea696`.

**Task 1: smoothers** (commit `317032d`)
- The guards select the loaded value, not the product. The first version
  guarded the product, which changed float32 fields by up to 4.8e-6 m/s:
  with `fp-contract=on` the compiler fused `b + fe*x` differently.
- With the value guarded, all 47 baseline cases give bitwise-identical fields,
  iterations and terminations. The double-precision `change` scalar differs by
  at most 8e-12 relative.

**Task 2: outcomes** (47-case comparison with the baseline)

| Case | Before | After |
|---|---|---|
| ONE_BUILDING float32, multiplier 2e-7 or 1e-5 | converged, 13 iterations | `precision_floor`, not converged, change 1.06e-5; field identical |
| bigA float32, multiplier 1e-4 | converged | `precision_floor`, not converged, change 1.05e-4; field identical |
| float32 `fixed` 40 | 40 iterations | `precision_floor` at 13; RMS vs SOR 1.82e-7 → 1.65e-7 |
| float32 velocity 1e-6, bigA / bigB | stagnation heuristic at 22 / 23 iterations | residual floor at 23 / 24; RMS vs SOR 9.8e-7 → 7.3e-7 and 7.7e-7 → 6.8e-7 |
| FLAT, every rule | 1 iteration, the rule's success label | `exact_solution`, 0 iterations |
| `fixed` 5 | converged | not converged (change 0.22 > 1e-4) |
| every `velocity_estimate` stop | — | field bitwise identical to before |

Tests:
- `tests/test_mgcg.py`: 33 pass, including 24 contract cases and the floor
  regression.
- Native: `check_mgcg` passes, along with 41 solver-related ctest checks.

**Final review** (fresh reviewer, commit `d8be109`)
- No critical issues. The reviewer re-checked every in-place red/black path
  and found no other same-colour load. It confirmed that every break in the
  stop logic comes before the direction update, that breakdown resets the
  cached workspaces, and that the symmetric V-cycle stays symmetric.
- Fixed in `d8be109`:
  - Multiplier rule at the iteration cap with change ≤ tolerance: it reported
    `iteration_limit` and converged; it now reports `legacy_tolerance`, as SOR
    does. A regression test covers it.
  - Floor-stop errors now name the precision floor and suggest
    `precision="float64"` or a larger tolerance, instead of implying that more
    iterations would help.
  - Wrong statements in the CHANGELOG and docs, including a note on how large
    the float32 floor is.
- Full suite: 1918 passed. The 36 failures are the same set as before the
  branch: 4 native preflight failures, plus 32 audited-physics turbulence
  fixtures that have been stale since the P0/P1 commits.

**Follow-ups (not done)**
- `datasets.py:329` warns whenever `legacy_converged` is false. MGCG velocity
  stops usually leave a multiplier change above 1e-4, so every MGCG dataset
  run warns (this predates the branch).
- No no-progress stop: if the recursive residual ever stalled above 8ε, a
  velocity solve would run to the 20,000-iteration default cap. No stall has
  been seen.
- `stop_estimate["tolerance"]` holds `velocity_tolerance` even for
  multiplier-rule MGCG records. This is documented, not changed.
- Float32 attainable accuracy: on a 1 m grid of about 7 M cells, the floor
  divergence is 1.3e-4 against 1.1e-6 for float64. Residual replacement in CG
  could lower it.
- The audited-physics turbulence fixtures need a refresh
  (`tools/make_reference.py --embedded-physics`).
