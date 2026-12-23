# Bounded (time-budgeted) solves with MGCG: investigation

2026-12-22. This is a read-only investigation; nothing here is implemented. It was written while pedestrian-v1 was being removed and MGCG was being made the default solver (see the CHANGELOG). Line numbers refer to the working tree after that removal.

## Answer

Yes, bounded mode can run MGCG. Every CG iterate `x_k` is a valid Lagrange multiplier, only less converged. So a deadline can stop the solve between iterations and return the last completed iterate, just as SOR returns its last completed sweep.

The smallest design is a per-iteration callback in `MGCGSolver::solve` (option B below), estimated at about 150 native lines plus tests.

The case for doing it now is weak:
- MGCG converges in 24–33 iterations; on `mixed_downtown` it takes 0.13 s at 2 m and 1.4 s at 1 m.
- Nothing in the repo uses the deadline to cap real work.
- The bounded-mode users that remain need SOR's histories or no solve at all.

**Recommendation:**
- Keep bounded mode SOR-only for now. This is the current state: a left-out method resolves to SOR there.
- Decouple the trace from bounded control (section 5), which is a small, separate cleanup.
- Implement option B only when a caller needs a hard wall-clock cap on MGCG, for example the datasets service.

## 1. What bounded mode is used for

| User | Why it is bounded | Needs MGCG? |
|---|---|---|
| `validation/aij/runner.py` with `RunSpec(monitor=True)` | Probe histories at each checkpoint, for convergence studies; the budget is 86,400 s, so it never binds | No. The histories describe SOR convergence. |
| `WindRunner._solve_trace` callers: `validation/wake_overlap.py`, `tests/test_lee_cavity.py`, `dtcc-sim-comparison/{canyon_coverage,case_d45,sign_check,oblique_cavity_*}.py` | `_solve_trace` requires bounded control (`wind_runner.cpp:394`) | No. These callers read pre-solve frames or canyon decision rows. Several pass `max_iterations=1`. |
| `datasets.py` (`max_solve_seconds` in the solver payload) | A wall-clock cap for a service | It would, but nothing calls it this way today. |
| `tools/benchmark_*`, S2–S6 study tools | Historical solver-control studies | No |

## 2. How the controller drives SOR

`SolverController::run` (`src/qes_core/dtcc/solver_control.h`):
1. Compiles a `Monitor` against the `SolverState`.
2. Captures iteration 0.
3. Loops `state.advance(batch)`.
   - A batch is at most 25 sweeps. It never crosses a checkpoint and is clamped to remaining_time / (4 × measured sweep time).
   - Before and after each batch, `check(phase)` compares the clock with the budget.
4. At every `checkpoint_interval`, captures a checkpoint: velocity slabs rebuilt from the current λ, mass diagnostics, and the residual trend on residual sweeps.

A deadline sets `termination_reason="time_limit"`, and the field is finalised from the last completed sweep. With zero completed sweeps it raises `BudgetExhausted`, which surfaces in Python as `BudgetExhaustedError`.

## 3. How MGCG is structured

`MGCGSolver<Real>::solve` (`src/qes_core/solver/multigrid.cpp:1712`) is one closed call:
- **Setup:** RHS, then x = 0, then one V-cycle.
- **Loop**, per iteration:
  1. SpMV;
  2. `axpy_dot_update`, after which `x0` is a complete iterate;
  3. the stop tests;
  4. the floor test (relative residual ≤ 8ε);
  5. the next V-cycle and the direction update.
- **After the loop:** the face floor estimate and `finalize_impl`, which writes faces, centred velocity and mass from `x_`.

Facts that matter for a design:
- **All loop state is local** (`rz`, `rz0`, `b_norm`, `last_change`, `face_dv_iteration`, …).
- **`completed_sweeps` already counts CG iterations.**
- **`finalize_impl(input, nullopt, centered, nullptr, layers)` can rebuild selected centred layers from the current `x_`.** That is the monitor's `observe`.
- **`Monitor::Source` is already a backend-neutral adapter** (`monitor.h:22`). It takes `observe` and `diagnose` functions, so the monitor itself needs no change.
- **One iteration costs** about one fine SpMV plus one V-cycle, roughly 3–5 SOR sweeps; on `mixed_downtown` at 1 m that is about 43 ms. A deadline can therefore overshoot by up to one iteration.
- **The hierarchy build in the constructor cannot be interrupted**, just as SOR's workspace allocation can't. An overrun there is caught at the next check.

Places that reject MGCG or assume SOR:
- **Python check:** `solver_control.py` raises "method='mgcg' is supported only without bounded monitor control".
- **Native check:** `wind_runner.cpp` throws `InputError("MGCG solver is not supported with bounded/adaptive SolverControl")` after the parameterizations have run.
- **Method label:** `record.method` is an SOR label set by the controller. For legacy MGCG solves, `result.qualification` now reports `"mgcg"`.

## 4. Two designs

### A. A resumable MGCG state (the shape of `SolverState`)

Split `solve` into `begin`, `advance(n)`, `termination`, `diagnostics`, `finalize`, `observe` and `diagnose`, moving the loop locals into members. `SolverController::run` then drives MGCG unchanged, with batching, checkpoints and the residual interval.

- **Size:** about 300–450 lines, mostly in `multigrid.{h,cpp}`.
- **Benefit:** one controller loop for both methods.
- **Risk:** the legacy MGCG path is restructured, so it must be shown to give the same iterates and stops, including the velocity estimate's face-step bookkeeping across `advance` calls.

### B. A per-iteration callback (recommended if this is done)

Add an optional `std::function<bool(int iteration)> on_iteration` to `MGCGConfig`. `solve` calls it after each completed iteration, after the stop tests. If it returns false, the loop ends with a new `Termination::TimeLimit` and the normal floor estimate and finalisation follow.

Add a `SolverController::run_callbacks` path that:
1. compiles the monitor with `Monitor::compile_source`;
2. captures iteration 0 through a `Source` whose `observe` calls `finalize_impl` on the given layers;
3. in the callback, runs `check("after_sweep", it)`, and at every `checkpoint_interval` captures a checkpoint;
4. maps the MGCG termination to the record's `termination_reason`.

- **Size:**
  - `multigrid.{h,cpp}`: about 40 lines, including a public `observe` and a region `diagnose` via `mass_diagnostics.h`.
  - `solver_control.h`: about 50 lines.
  - `wind_runner.cpp`: about 30 lines, to remove the throw and pass the callback.
  - Python: about 5 lines, to drop the check.
  - Tests: about 100 lines.
- **Benefits:**
  - The legacy MGCG path is unchanged when no callback is set; the only cost is one null check per iteration.
  - The deadline can be checked every iteration, because reading the clock costs nothing next to a V-cycle.
- **Costs:**
  - A second, smaller controller loop.
  - `residual_interval` needs a true residual b − A·x computed into the free `z_ap_` scratch, scaled the way SOR's `ResidualTrend` is. The recursive `r_` drifts in float32. It could be left unsupported at first: reject `residual_interval > 0` with MGCG.

### Semantics to settle either way

- **`checkpoint_interval`** counts CG iterations. The default of 25 gives MGCG only one or two checkpoints, so use 1–5 for MGCG or a method-specific default.
- **Monitor histories** for MGCG have a different cadence and meaning from SOR's. They should not be compared across methods.
- **Turbulence monitoring** (`MonitorSpec(turbulence=True)`) works through `checkpoint_observer`, which needs `observe_faces` on the MGCG iterate. This is about 20 more lines.
- **Determinism:** checkpoints are read-only, so the iterates don't depend on timing; only how many iterations finish before the deadline does, as with SOR.
- **Memory:** no new volumes. The monitor owns only slabs, and the existing MGCG workspace is unchanged.

## 5. Decouple `_solve_trace` from bounded control

The trace callers set up bounded control only because `_solve_trace` requires it (`wind_runner.cpp:394`). They read pre-solve frames and canyon decision rows. Some of them (`canyon_coverage.py`, `case_d45.py`) then run a full velocity-rule solve under a 600 s budget only to get those rows.

Two changes would remove that coupling:
- Allow a trace without control, using the plain (legacy) solve.
- Let callers pass `stop="fixed", max_iterations=1` when they need no solved field.

Until then, the callers that build their options separately pin `method="sor"`; that change is in the working tree.
