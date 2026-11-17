# Adding momentum to dtcc-qes: plan

Status: proposal, revision 2, 2026-11-09. Nothing here has been run. Revision 2 follows an end-to-end review; §8 lists what changed and why.

It builds on:
- `AIJ_VALIDATION_REVIEW.md` §2 and §4C;
- `CLAUDE_WIND_EXPERIMENTS.md` F11 and H04;
- `QES_PHYSICS_MODEL_EXPERIMENTS.md` §3 and §9 (E5);
- `experiments/E5A_REPORT.md`.

## 0. Summary

- **Problem.** The two errors that matter are momentum effects: the missing canopy slowdown and the missing tower speed-up.
  - The mass-consistent projection cannot produce them (`AIJ_VALIDATION_REVIEW.md` §2).
  - The kinematic workarounds did not work (`PAPER_OUTLINE.md` §6).
- **Proposal.** Keep today's diagnostic solve unchanged, and add a **coarse-grid momentum correction**:
  - restrict the diagnostic field to a 4 m grid;
  - relax a steady mixing-length RANS there;
  - transfer only the *change* back to the fine grid;
  - re-project, holding the inflow and top fluxes fixed.

  A **coarse-only arm (A0)** is tested beside it. It skips the diagnostic solve and projects the prolonged momentum field directly (§3.5). If it is as accurate, it is simpler and cheaper.
- **Why coarse.**
  - The missing effects act at neighbourhood and building scale.
  - The coarse solve costs a fraction of the fine solve.
  - The coarse grid is specified by target cell sizes, not copied from the fine grid, so its cost barely grows when the fine grid goes to 1 m (§3.1).
- **Budget.**
  - Case E at 2 m takes about 7 s per direction today. The target is ≤ 12 s, with a hard limit of 20 s. These are the existing fast-tier limits.
  - At 1 m, the target is ≤ 1.3× today.
- **The hinge is feasibility.** Steps to steady state times the cost per step must fit in about 3 s.
  - E5a's evidence says the QES start gives little head start (§2).
  - Both factors are therefore measured first (M1b), before any calibration or AIJ work.
- **What changes from earlier plans.**
  - F11 and E5a put momentum on the full fine grid. The native estimate is about 26 s, roughly 4× today, and the Python pilot did not converge in 2,000 steps.
  - Under the runtime constraint, the coarse correction (H04e) becomes the main line.
  - The full-grid solver becomes the numerical reference that the coarse correction is checked against, and the enhanced-mode candidate.
- **First step.** Four things start together:
  - a geometry audit of the 4 m grid on the AIJ cases (M1a);
  - a solver spike with a compiled kernel benchmark (M1b);
  - the external RANS reference (M0b), because the M3 decision needs it;
  - a timing re-baseline (M0c).

  Native work starts only after the feasibility, accuracy and measured-cost gates pass.

## 1. What "the correct way" means

Each failure in `PAPER_OUTLINE.md` §6 broke one of these. They are requirements here.

| # | Requirement | Broken by |
| --- | --- | --- |
| C1 | Momentum and continuity are solved together. The pressure that enforces continuity is the same pressure that appears in the momentum balance. | E1a: kinematic background. E1b: drag columns inserted before an independent projection; the projection fought them and the top-band residual rose. |
| C2 | Momentum and pressure share one set of boundary conditions and the same solid mask. The pressure solve must not re-open the inflow or the top that momentum holds fixed. | QES's projection, which keeps λ = 0 on its outer lateral ring and its top layer (§3.4) |
| C3 | The result is a steady state, judged by an absolute residual and by the estimated remaining error at the receptors, not by iteration count. It does not depend on the start (QES field or plain profile). | E5a: 2,000 steps, not converged |
| C4 | Each scale is represented once. No wake is produced both by a Röckle zone and by momentum at the same scale. | The E5b warning in QES_PHYSICS §9 |
| C5 | Reynolds-number independence is kept, so K stays independent of U_ref and one solve per direction is still enough. | New property to protect |
| C6 | The approach profile is preserved in an empty domain, using E5a's ambient momentum source. | New property to protect |
| C7 | The final field passes today's mass, impermeability and boundary-flux diagnostics. QES-Turb and the comfort outputs use it unchanged. | E1a: the flux check |

**C1 holds at the coarse scale.** Below 4 m, the final field is kinematic, as today. The retained-Δ gate (§3.4) is C1's working test.

**Isotropic weights stay** (α1 = α2 = 1):
- With those weights, the QES projection is exactly the pressure-correction step of a fractional-step method.
- With fixed-flux boundaries (§3.4), it can therefore serve as the final fine-scale pressure correction.
- E0e showed that the weight ratio cannot create momentum anyway.

## 2. Evidence this plan builds on

| Source | Finding | Consequence |
| --- | --- | --- |
| E5a, full-grid 2 m pilot | **Operators:** correct (19 tests; divergence ≤ 3e-13). **Solver was slow:** a global Δt at CFL 0.4, an AMG-CG solve to 1e-8 every step, and NumPy. That gave about 2.3–2.6 s per step on 1.25 M cells. 2,000 steps covered 1.65 flow-throughs, with a residual of 0.0025 against a limit of 0.001. **Domains:** city cases with full clearance need 6.9–173 M cells. | Keep the closure, extend the operators and replace the steady solver. Do not solve momentum on the full fine grid or on the full-clearance domain in fast mode. |
| E5a, initialisation | At step 200 (13 s of physical time), the QES start and the plain start differ by at most 0.074 U_ref at the probes. Between steps 800 and 2,000, the probes still moved by up to 0.31 U_ref. | The QES start is forgotten quickly. Step budgets are set as if from a plain start. |
| E5a, stopping | The probe-stability check passed at steps 1,625–1,675, then failed again. | A change over a window is not convergence. The stopping rule is calibrated against long solves (§3.3). |
| E5a operators | `mac_pressure.Grid` is built from a binary fluid mask. `Pressure.project` needs one scalar Δt (a constant-coefficient AMG solve). | FAVOR fractions and a local Δt are new operator code and need their own tests (M1c). |
| F11 cost model | Native full-grid 2 m: 800 steps × 18 WU × 1.8 M cells ≈ 26 s. This was never measured. | About 4× today, so too slow for fast mode. It stays the enhanced-mode candidate. |
| E1b | Drag columns followed by the projection raised the top-band residual in every canopy. | Insert only corrections that are already divergence-free (C1). |
| E1b canopies | 20 m blocks with 13 m (λp 0.36) or 30 m (λp 0.16) streets: 5 coarse cells per block, 3–7 per street at 4 m. | Nearly resolved at 4 m, so on their own they cannot calibrate subgrid drag (M2). |
| E1a, Phase 5 | The level moved; the pattern did not. | Judge by the pattern (R, ΔK), not by the level alone. |
| QES projection | The SOR sweeps update only interior cells (`src/qes_core/solver/cpu_float32.cpp:83-85, 146-148`). The outer lateral ring and the top layer keep λ = 0, while the RHS is built over all i and j (`:46-48`). | Continuity is not solved in those cells. The restriction identity holds in the interior only, and the re-projection must hold fluxes fixed there (C2, §3.4). |
| Case E domain | 500 × 500 m (`validation/aij/grids.py`). The top is about 80 m, 20 m above the 60 m tower (`runspec.clearance`, `runner.py:115-116`). The fine layers are 2 m, uniform to 36 m. | A closed top may squeeze the flow over the tower (M1c tests it). H̄ ≈ 6 m spans only about three fine layers (§3.1). |
| AIJ Cases A and B | Already in the harness (`validation/aij/case_ab.py`): A is a 16 × 16 × 32 m prism, B an 8 × 32 × 32 m slab. Probes are in the upwind, roof, side and wake regions. | A measured isolated tall building on a small domain: the missing mechanism, with data. It is used in M1b, M0a, M1c and M3. |
| Today's cost | **Case E at 2 m:** 7 s, of which about 4 s is preparation and 3 s the solve with turbulence. **SOR:** 2,000 sweeps at 2 m and 6,000 at 1 m; bandwidth-bound. | The momentum stage has about 3–4 s at 2 m. The 7 s is historical and is re-measured (M0c). |
| PAPER_OUTLINE §6 | PyAMG was slower than native SOR. Preparation reuse across directions (S8a) saved 7 %, and its API was deferred. | Python timings are not evidence of native cost, so M1b includes a compiled kernel. Coarse geometry is charged per direction. |
| QES-Turb | A geometry-only mixing length (`LocalMixingSerial`) already exists, and it does not depend on wind direction. | Reuse it as the closure length, computed once per geometry. |

## 3. Architecture: a two-level momentum correction

```
 fine grid (2 m or 1 m)                         coarse grid (4 m)
 ──────────────────────                         ─────────────────
 Röckle zones + QES projection  (unchanged)
          │ u_diag
          ├──────── restrict fluxes R ────────▶ F0 = R(u_diag)   (divergence-free in the interior)
          │                                       │
          │                                       ▼
          │                                steady RANS: mixing length,
          │                                drag, wall stress, pressure
          │                                       │ F_mom
          │                                       ▼
          │◀─────── prolong Δ = F_mom − F0 ──── P (flux-conserving)
          ▼
 u0 = u_diag + P(Δ)  →  fine re-projection (local, few sweeps, inflow and top fluxes fixed)
          ▼
 QES-Turb, sampling, comfort (unchanged)
```

The resulting field takes its coarse scales from the momentum solution and its sub-4 m detail from the diagnostic:

u ≈ P(F_mom) + (I − P R) u_diag + a small local projection correction.

That separation of scales is what satisfies C4. This main arm is called **AΔ**. The coarse-only arm **A0** skips the first two boxes: F0 = R(ambient profile), and u0 = P(F_mom) (§3.5).

### 3.1 Coarse grid and geometry

- **Horizontal ratio.**
  - Coarse faces coincide with fine faces: 2 × 2 fine columns at 2 m and 4 × 4 at 1 m, so the coarse grid is 4 m in both cases.
  - There is no 8 m arm: Case E's H̄ is about 6 m.
- **Vertical grid, set by target thickness.**
  - The layers are about 2 m up to 2 H̄, then grow by about 1.15 per layer to at most 8 m.
  - They are built by merging fine layers, so the coarse faces are a subset of the fine faces and restriction stays exact. At 2 m the fine layers are kept; at 1 m they are merged 2:1.
  - The coarse grid is then nearly the same at 1 m and 2 m, and so is its cost.
- **Declared exception: layers across the canopy.**
  - E5a's rule asks for at least four layers across H̄. Case E at 2 m cannot meet it: its fine layers are 2 m (probe-centred, `grids.vertical_faces`), so H̄ ≈ 6 m gets about three.
  - The coarse grid cannot be finer than the fine grid. M0a checks the effect against a 1 m reference on one mechanism.
- **Fractional obstacles** (FAVOR, Hirt & Sicilian 1985 [verify]).
  - Each coarse face gets an open-area fraction from the fine solid mask, and each coarse cell gets a fluid-volume fraction.
  - Fluxes are restricted, not velocities: a coarse face's flux is the sum of the fluxes through its fine faces.
  - The fluxes summed are QES's discrete fluxes, including its stencil coefficients (`cpu_float32.cpp:57-67`), so the identity holds wherever those coefficients are not 0/1.
- **Key property.**
  - Because the fine field is mass-consistent in the interior, its flux restriction is divergence-free on the interior coarse cells, up to round-off.
  - The coarse solve therefore starts from a valid field without a projection, and this can be tested exactly.
- **Boundary ring.**
  - QES does not solve continuity in its outer lateral ring or its top layer (§2).
  - The coarse domain therefore covers the fine interior only. The inner faces of the ring carry the prescribed approach-profile fluxes, in the coarse solve and in the fine re-projection alike (§3.4).
  - The ring's own divergence is reported, not tested.
- **Resolved and subgrid walls.**
  - A fine solid face counts as **resolved** only if its whole coarse face is solid. Resolved walls get log-law wall stress and nothing else (C4).
  - Every other fine solid face is **subgrid**. Its area is summed per coarse cell and per axis, giving A_x and A_y.
  - The drag on u is −½ C_d (A_x / V_fluid) |u_i| u_i,x, and on v likewise with A_y. Here u_i is the intrinsic velocity, the flux divided by the open area. This follows the style of Coceal & Belcher 2004 [verify].
  - Horizontal subgrid faces (roofs) get wall stress on their fine area.
  - **Why per-axis:** the geometry is then independent of wind direction and computed once. It handles channelling in streets, where the local flow is not along the inflow. It also does not flip with the grid origin, as a rule based on internal faces would. M1c tests this with an origin shift.
- **Small cells.**
  - A coarse cell with a small fluid fraction forces a tiny local Δt and can stall convergence.
  - Cells below a fluid fraction of 0.1 are merged into the neighbour across their largest open face. They are never closed, because that could block a street.
  - Merged cells are counted in the audit.
- **Connectivity audit** (M1a).
  - A coarse cell whose fluid splits into separate fine components joins two streets through a wall. These cells are counted for each case.
  - If they exceed 1 % of the fluid volume below 2 H̄, that case does not get the coarse correction, and the result says so.
  - Lost walls are never treated as open flow (QES_PHYSICS §9).
- **Domain and top.**
  - The coarse domain starts equal to the fine interior. Case E's top is about 80 m, only 20 m above the tower.
  - M1c compares three top treatments, declared now:
    1. closed at the QES top;
    2. open at the QES top (p = 0, zero-gradient w);
    3. stretched padding on the coarse grid only, to ≥ 5 H_max at the top and ≥ 5 H laterally and upwind.
  - The cheapest treatment within 0.01 U_ref (p95) of the padded one is adopted for every case. §4 budgets its cells.
  - This stays far below E5a's 6.9–173 M-cell domains.

### 3.2 Equations and closure (frozen before any AIJ run)

These are E5a's closure choices. The operators are E5a's, with two extensions (FAVOR fractions and a local Δt) that get their own tests (M1c):
- steady incompressible RANS on the MAC grid, with kinematic pressure;
- ν = 1.5e-5 + ℓ² |S|, with ℓ = 0.4 × the `LocalMixingSerial` distance, restricted as a fluid-volume mean;
- log-law wall stress, with the ground z0 taken from the inflow profile and 0.001 m for buildings;
- the ambient source that holds the external profile in an empty domain (E5a; this is the consistency problem described by Richards & Hoxey 1993 [verify]). On the coarse grid it is built from R(ambient profile), so an empty domain gives Δ = 0 exactly;
- **bounded second-order advection** (deferred correction with a TVD limiter, around first-order upwind) as the primary scheme:
  - At 4 m, upwind's numerical viscosity, about |u|Δ/2 or 3–10 m²/s, would likely exceed the mixing-length ν_t in the streets, about 0.5–1 m²/s (both estimates).
  - The scheme, rather than the closure, would then set jet widths, and the C_d fit would absorb a numerical error.
  - First-order upwind is the declared robustness fallback. M1c reports ν_num / ν_t in canopy cells.
- boundary conditions:
  - inflow faces prescribed, with a Neumann condition on pressure there;
  - outflow with zero gradient and p = 0;
  - the top as chosen in M1c, with a prescribed tangential velocity if closed.

**The only new constant is the subgrid drag law.**
- It is one C_d, or one declared scale-aware form (M2).
- It is set by numerical upscaling (M2), against the full-grid solution of the same equations.
- No AIJ data are used to set it.

### 3.3 Steady solver: the main performance lever

E5a was slow because of its solver, not its physics:
- the global Δt was set by the smallest cell;
- every step solved the pressure to 1e-8.

**Three declared solver arms** solve the same discrete equations. M1b chooses between them by measured work to the stopping rule below; ties go to the simpler arm.

- **S1, local pseudo-time projection.** It makes four changes.
  1. **Local pseudo-time steps,** with a per-cell CFL of about 1.
     - The pressure equation becomes ∇·(Δt ∇p) = ∇·u\*.
     - At steady state the Δt field drops out, so the answer is unchanged.
  2. **Implicit stiff terms.**
     - Vertical diffusion is one tridiagonal solve per column, which is O(n).
     - Drag and wall stress are point-implicit.
     - Advection and horizontal diffusion stay explicit.
  3. **An inexact pressure solve each step.**
     - Each step does one geometric multigrid V-cycle, or at most 20 warm-started SOR sweeps.
     - Δt is frozen and the pressure hierarchy rebuilt every 50–100 steps.
     - One tight pressure solve is done at the end.
  4. **The stopping rule below.**
- **S2, S1 with Anderson acceleration** (depth 5–8) on the pseudo-time fixed point (Walker & Ni 2011 [verify]). It costs a few stored iterates.
- **S3, SIMPLEC** with implicit upwind momentum and a multigrid pressure solve (Van Doormaal & Raithby 1984 [verify]). In revision 1 this was the fallback; it is now a competitor.

**Stopping rule.** All three conditions must hold.
- **An absolute momentum residual.** The normalised momentum residual has max and RMS ≤ 1e-3, normalised by the largest term (E5a's definition, `mac_momentum.Momentum.residual`). It is the same for both starts, so a worse start does not stop more easily (C3).
- **Estimated remaining error at the receptors.**
  - Let δK be the change in receptor K over the last 50 steps. "δK" here means the iteration change; "ΔK" keeps its meaning of after − before.
  - From the measured contraction rate ρ, the remaining error is about δK × ρ⁵⁰ / (1 − ρ⁵⁰).
  - It must have a p95 ≤ 0.005 and a maximum ≤ 0.02 (the QES_PHYSICS §3.1 tolerances).
- **Calibration against long solves.** In M1b and M0a, the remaining error predicted at the stop must bound the actual error against the long solve at ≥ 95 % of the receptors. If it does not, the window is lengthened before any further use.

A hard step cap returns a result marked *unconverged*, as bounded mode does today. Reaching the cap is never reported as convergence.

**Start.** Step budgets assume a plain start (§2). Any saving from the QES start is measured in M1c and counted as a bonus.

**If no arm fits the budget:** momentum is offered only as an enhanced mode, possibly on the full 2 m grid (§4). The closure is never changed in order to get convergence.

### 3.4 Transfer and fine re-projection

- **Prolongation.**
  - Each coarse face's Δ flux is spread over its open fine faces in proportion to their area.
  - Fine faces inside a coarse cell are interpolated linearly.
  - The fine divergence then sums to zero in every coarse cell, so what is left is local and high-frequency.
  - If the re-projection removes too much of Δ, the upgrade is a divergence-preserving prolongation (Tóth & Roe 2002 [verify]).
- **Re-projection with fixed fluxes.**
  - The QES projection (α1 = α2 = 1) is run on u0, with the inflow faces and the top held at the coarse field's fluxes.
  - Today's projection keeps λ = 0 on its outer lateral ring and its top layer, which would re-open both (C2). The fixed-flux option is therefore part of the native entry point (M5). In M1c, the Python projector does the same.
  - It stops on divergence, because stopping on the change in λ stalls in canyons.
  - SOR removes local residuals in a few sweeps.
  - Gate: at most 20 % of the first solve's sweeps.
- **Consistency gates.**
  - R(u_final) must keep at least 90 % of Δ in the interior coarse cells, measured as RMS. This is QES_PHYSICS's R(fine) ≈ coarse test.
  - The inflow and top fluxes may change by at most 1e-3, relative to the coarse field's fluxes.
- **Native entry point.** The re-projection needs a "project this given field, with these fixed-flux faces" call. The API does not expose one today, so adding it is a native edit (§5, M5).

### 3.5 Fine-scale detail and double counting

- **The detail kept (arm AΔ).** (I − P R) u_diag keeps the Röckle detail below 4 m.
- **Is it worth keeping?**
  - By C3, F_mom does not depend on u_diag. The diagnostic therefore contributes only its sub-4 m high-pass.
  - That high-pass is also where the binary zone edges sit. The review blamed those edges for Phase 4's grid sensitivity and for QES-Turb's spurious strain, so the kept detail may be mostly artefact.
- **Arm A0, coarse-only, declared beside AΔ.**
  - Run the coarse momentum from the plain profile, with no Röckle zones and no first fine solve.
  - Set u0 = P(F_mom) on the fine grid, and run one fixed-flux fine projection. It converges quickly, because u0 is already divergence-free at coarse level.
  - Cost: preparation + coarse solve + a short projection (§4).
  - **Decision:** if A0 is within the M1c and M3 tolerances of AΔ, A0 becomes the momentum mode. It is simpler, independent of the start, and the reversal problem below disappears. If AΔ is clearly better, the Röckle detail has earned its place.
- **The reversal problem (AΔ only).** Where momentum has reversed the coarse flow, the Röckle detail no longer fits. For example, a cavity may have moved.
  - **The diagnostic:** flag fine cells where the coarse direction changed by more than 90°, and report the fraction of receptors that fall in them.
  - **The declared variant:** damp the fine residual in those cells. It is adopted only if it improves the pattern on the development cases.
- **If corner jets prove narrower than 4 m:**
  - Case A in M1c tests this directly: corner streams of a measured 16 m-wide tall building against M0a and the measurements. M3 would show it again: the tower effect is present in the coarse field but lost at the receptors.
  - The upgrade is then a few fine-grid momentum smoothing steps in a near-ground band, in the style of H04c.
  - Its cost is assessed separately.

### 3.6 What does not change

- **Off by default.** Momentum defaults to `off`. With it off, legacy, bounded and adaptive (`pedestrian-v1`) results stay bitwise identical.
- **QES-Turb** runs on the final field as it does today. Its k-pattern weakness is shared by RANS and is outside this plan.
- **Provenance** records:
  - the momentum settings, the arm (AΔ or A0) and the coarse grid;
  - the top treatment and any padding;
  - the solver arm, the step count and the convergence status;
  - the connectivity audit and the merged-cell count;
  - the fraction of Δ retained.

## 4. Performance budget

**Re-baseline first (M0c).**
- The 7 s is from the historical validation.
- It is re-measured under QES_PHYSICS §2.2: cold and warm, three repetitions, median and p95.
- All targets below are relative to the re-measured value.

**Per direction, Case E at 2 m** (1.8–2.6 M fine cells, about 0.3–0.6 M coarse cells before any padding):

| Stage | Today | AΔ target | A0 target |
| --- | --- | --- | --- |
| Preparation | ≈ 4 s | ≈ 4 s | ≈ 4 s |
| Coarse geometry (per direction until a session API exists) | — | ≤ 0.3 s | ≤ 0.3 s |
| Diagnostic solve and turbulence | ≈ 3 s | ≈ 3 s | turbulence only |
| Coarse momentum, including any padding | — | ≤ 3 s | ≤ 3 s |
| Transfer and fine projection | — | ≤ 1 s | ≤ 2 s (one projection from a coarse-consistent start; estimate) |
| **Total** | **≈ 7 s** | **≤ 12 s target, 20 s hard limit** | **≤ 12 s target, 20 s hard limit** |

**What 3 s buys, and why it is the hinge:**
- **Cost per step (estimates).**
  - F11's unmeasured figures are about 20 WU per step and 1 ns per WU·cell. At those figures, 3 s is about 300 steps on 0.5 M cells.
  - A bandwidth estimate gives about half that.
- **Steps needed.**
  - Case E is 125 coarse cells across, so one free-stream flow-through at a CFL of about 1 is about 125 steps.
  - E5a was still changing after 1.65 flow-throughs.
  - So 150–300 steps is tight, and the budget must hold from a plain start (§3.3).
- **Measured, not assumed.** Following E5a's rule, no runtime is claimed from assumed work per cell. M1b measures both factors before anything else is built, and M4 measures the integrated stage.
- **Padding.** If M1c adopts padding, it may add 50–75 % coarse cells (estimate). They count inside the 3 s.

**At 1 m** (13–19 M fine cells, 31–37 s today):
- The coarse grid is the same as at 2 m (§3.1), so momentum costs about the same.
- The re-projection is local, but it runs on 13–19 M cells. At 20 % of 6,000 sweeps it is about 6–7 s (estimate).
- The target is ≤ 1.3× today, well inside the 120 s detail-tier target.

**Directions:**
- **Linearity in inflow speed (C5).** With fully rough walls and negligible molecular viscosity, the equations are scale-invariant in U_ref.
  - Every threshold is non-dimensional, including the stopping rule, so both speeds stop at the same step.
  - Gate: K differs by at most 1e-4 between U_ref = 2 m/s and 10 m/s. The molecular term makes the difference nonzero, so it has to be measured.
  - If the gate holds, comfort statistics still need only one solve per direction. The cost of 12–36 directions then grows by the same factor of at most 1.7×.
- **Optional warm start.** Start each direction from the neighbouring direction's coarse solution. Adopt this only if it saves at least 30 % of the steps.

**Memory:**
- About 20 coarse arrays × 0.5 M cells × 8 B ≈ 80 MB. Anderson acceleration (S2) adds up to 8 stored iterates, about 100 MB.
- That is small next to today's 0.5–1 GiB.

**The full grid as the enhanced mode.**
- If M1b cuts the step count about 3× against E5a, a full-grid 2 m solve is about 13 s (estimate).
- With preparation, that misses the 20 s fast limit, but fits the 60 s accuracy-for-time allowance (QES_PHYSICS §2.1).
- It stays the enhanced-mode candidate.

**Native multigrid for the fine projection** (review A1):
- It is no longer a prerequisite, because the coarse system is small.
- It is still the largest single speed-up at 1 m.
- With it, the whole momentum mode could become cheaper than today's legacy solve.

## 5. Phases and gates

Each phase has a gate. Failing a gate stops the line or switches to the declared fallback. There are no closure sweeps.

**Sequence:**
1. M0b, M0c, M0d and M1a, in parallel.
2. M1b, the feasibility gate.
3. M0a.
4. M1c.
5. M2.
6. M3.
7. M4, M5 and M6.

M0b runs throughout and must be done before the M3 decision.

**M0. Yardsticks**
- **M0a: an in-house full-grid reference** (after M1b, with its winning solver).
  - No budget limit. Mechanisms:
    - the dense H10 canopy;
    - Case A;
    - the isolated wall building;
    - the 30 m tower in the low-density canopy, if it fits the cell cap;
    - the small-block canopies of M2;
    - one mechanism at 1 m, for the three-layer exception (§3.1).
  - Gate (C3): converged by the §3.3 criterion, with the QES start and the plain start within 0.01 U_ref of each other at the receptors.
  - It also calibrates the stopping rule (§3.3).
  - This is the numerical truth for the coarse approximation. It also settles E5a's open question with a solver that works.
  - **Cost (estimate):** at E5a's 2.3–2.6 s per step on 1.25 M cells in NumPy, 3,000 steps take about 2 h per history.
- **M0b: an external RANS reference** (starts now; the long pole).
  - This is the review's step 0: OpenFOAM or IBOFlow through the same harness.
  - It covers the 11 M3 runs and Case A at 0°.
  - E-after SW is also run on a guideline-sized domain, which separates domain error from closure error.
  - **It is required before the M3 decision,** not only before promotion. It puts a number on "near-RANS", and the M3 decision table depends on it.
  - Its setup also prepares the 24 H09 reference runs that M6 needs.
- **M0c: timing re-baseline.** Re-measure Case E and Case D at 2 m and 1 m under QES_PHYSICS §2.2.
- **M0d: close E5a.**
  - Record in `experiments/E5A_REPORT.md` that the global-Δt solver is numerically infeasible within the pilot's budget.
  - Its remaining histories are replaced by M1b and M0a.
  - No new physical conclusion is drawn.

**M1a. Geometry audit** (a few days; geometry only)
- **Cases:** A, B, D and E (both states), at 2 → 4 m and 1 → 4 m.
- **Reported:**
  - connectivity splits, as a fraction of the fluid volume below 2 H̄;
  - the unresolved fraction of frontal area;
  - small and merged cells;
  - layers across H̄;
  - coarse cell counts with and without padding.
- **Gate:** a case with split volume above 1 % is excluded at 4 m, and the result says so.
- **If Case E is excluded:** the fast coarse line stops. Only the full-grid enhanced mode continues (M1b → M0a → M3 with the full grid).

**M1b. Solver spike and kernel benchmark** (the feasibility gate)
- **Grid:** E5a's binary-mask operators on the full grid, with no FAVOR, on the dense H10 canopy and Case A.
- **Arms:** S1, S2 and S3 (§3.3).
- **Each arm runs long,** so that its own long solve calibrates the stopping rule.
- **Measured:**
  - steps and work units to the stopping rule, from the plain start and from the QES start;
  - the convergence rate ρ.
- **Kernel benchmark:** compile the leading arm's step (numba or a small C++ kernel), and time it per step on 0.3–0.6 M cells at 4 threads.
- **Gate:** projected coarse stage = (steps from a plain start, scaled to Case E by cells across the domain) × measured seconds per step.
  - Target: ≤ 3 s.
  - Limit: ≤ 8 s, which keeps the 20 s total.
- **If it misses:** there is no fast momentum mode. The line continues only as the enhanced mode (§4) or stops.

**M1c. A coarse prototype in Python**
- Lives in `experiments/`, with no native change.
- **Build:**
  - the FAVOR restriction of QES's discrete fluxes;
  - per-axis subgrid drag and small-cell merging;
  - the chosen solver;
  - second-order advection;
  - prolongation;
  - the fixed-flux re-projection.

  Reuse `experiments/tools/mac_momentum.py` and `mac_pressure.py`.
- **Arms:** AΔ and A0 (§3.5).
- **Unit tests:**
  - restriction is exact: the coarse divergence of R(u_diag) matches the fine residual to round-off in the interior coarse cells;
  - the prolongation preserves the flux identity;
  - FAVOR operators:
    - divergence and gradient are adjoint with area fractions (D = −Gᵀ);
    - a uniform stream past a plate aligned with the flow gets no drag;
    - a manufactured solution with fractional cells;
    - with 0/1 fractions, the new operators reproduce E5a bitwise;
  - the empty domain gives Δ = 0 exactly, and preserves the profile;
  - K is invariant to U_ref;
  - a no-op test: Δ = 0 returns u_diag bitwise, with zero re-projection sweeps.
- **Mechanism tests, against M0a:**
  - the three top treatments (§3.1), on the tower mechanism and Case E-after SW;
  - a 2 m grid-origin shift of the geometry;
  - upwind against second-order advection, reporting ν_num / ν_t in canopy cells;
  - restricted ν_t from M0a against coarse ν_t in canopy cells.
- **Gates:**
  - the receptor vector RMS difference from M0a is at most 25 % of the diagnostic field's own difference, or at most 0.02 U_ref;
  - the origin shift changes receptor K by at most 0.02 at p95;
  - the step count stays within M1b's feasible budget;
  - at least 90 % of Δ retained (AΔ);
  - the connectivity audit reported.
- **Trigger:** if the coarse ν_t is more than 2× below the restricted M0a value in canopy cells, no drag law can fix it. Go to the k–ℓ variant (M3) instead of M2.

**M2. Subgrid drag by upscaling**
- **Fitting set.** It spans b/Δ = 1–5, building size against coarse cell size:
  - E1b's eight synthetic canopies: densities 0.16 and 0.36, aligned and staggered layouts, 0° and 45°;
  - small-block canopies with 6–8 m blocks, 4–6 m streets and H = 6 m, aligned and staggered, at 0° and 45°;
  - tiles of the non-AIJ `industrial_residential` geometry, which H05 already allows for training. The three H09 families stay out.
- **Fit:** one C_d, so that the coarse solution matches R(M0a) in receptor and plane vector RMS. No AIJ data are used.
- **Identifiability:** report the objective against C_d. A flat curve means C_d is not identified, and the result says so.
- **Freeze** the value afterwards.
- **Gate:** one C_d serves all cases within the M1c tolerance.
- **If no single value does:** use the scale-aware form declared now. C_d becomes a function of λ_f and of the unresolved fraction of frontal area, fitted once and frozen.
  - Array RANS shows sectional drag varying with λp and height (Santiago et al. 2008 [verify]), so this is the likely outcome.

**M3. AIJ screen** (Python, overnight)
- **Runs:**
  - F11's 11 runs: Case E at SW, SSW, E and WSW, in both states, and Case D at three directions;
  - Cases A and B at their measured directions. B's inferred V-sign flip applies.
- **Gates: F11's H11a, in full.** Baselines are recomputed on this subset (F01).
  - Case E:
    - ΔK MAE at least 20 % below the baseline;
    - |mean ΔK bias| ≤ 0.05;
    - balanced sign accuracy ≥ 0.82;
    - strongest-speed-up recall ≥ 0.70 (the tower metric);
    - |FB| ≤ 0.2 for Case E before;
    - median per-direction R ≥ 0.6 in both states.
  - Case D split fibre: R ≥ 0.55, and median angle error ≤ 25°.
  - Cases A and B are reported per region (upwind, side, wake), with no gate. They serve as mechanism evidence.
- **Observables.**
  - Gates use the raw mean-vector output (QES_PHYSICS §10.2).
  - Against the thermistors, they are labelled as a mismatched observable. The √(U² + 2k) proxy (F14), with k from QES-Turb on the final field, is reported beside them.
- **Uncertainty.**
  - Paired intervals come from resampling spatial groups and directions (QES_PHYSICS §3.4).
  - A threshold crossing whose interval spans zero is inconclusive, not a pass.
  - These gates govern. QES_PHYSICS E5a's screening gates are reported alongside but do not decide.
- **Comparators.**
  - **Full grid:** the M0a solver on the same runs and the same QES-sized domain. This splits the error into closure error and coarse-transfer error. Estimate: a 1–2 day campaign.
  - **External:** the M0b RANS.
- **Numerical confirmation** (before M4).
  - On the dense canopy and the tower mechanism, tighten the stopping and pressure tolerances, and refine the coarse grid where possible (2 m coarse cells under a 1 m fine grid).
  - At least 75 % of the error reduction must remain (QES_PHYSICS E5b). Otherwise the gain is numerically unresolved.
- **Decision** (fixed now, before any M0b result):

  | Coarse | Full grid | RANS (M0b) | Next |
  | --- | --- | --- | --- |
  | passes, ≈ full grid | passes | — | Go native (M4). |
  | fails | passes | — | Fix the transfer, using Tóth–Roe prolongation or near-ground fine smoothing. Alternatively, use the full grid as the enhanced mode, or 2 m coarse cells under 1 m runs. |
  | fails | fails | passes | The closure or the resolution is at fault. Try the one declared variant, a one-equation k–ℓ model on the coarse grid. If that also fails, the momentum line stops, and the B1/B2 zones from review §4B become the main line. |
  | fails | fails | fails the absolute gates | The gates exceed steady RANS. Score by **gap closure** instead: momentum passes if it closes ≥ 50 % of the baseline-to-RANS gap in ΔK MAE and in strongest-speed-up recall, without breaking the guardrails (QES_PHYSICS §3.5). |

**M4. Measured native cost** (before integration)
- **Build** the coarse step kernels in C++ with OpenMP, in a separate research extension, so that `src/qes_core` is untouched. M1b's kernel is the starting point.
- **Measure** the integrated coarse stage, transfer and re-projection end to end, under the §2.2 protocol at 4 threads.
- **Gate:** the measured Case E total is at most 12 s, and at worst 20 s.
- **If it misses:** offer momentum only as an explicit enhanced mode under the existing 60 s accuracy-for-time rule. It is never presented as the fast mode.

**M5. Integration**
- **API:** add `momentum="off" | "coarse"` to the unified run/Solver API. Add the native "project this given field, with these fixed-flux faces" entry point (§3.4).
- **Policy:**
  - This is a native edit, so it turns off adaptive acceptance.
  - Re-qualify `pedestrian-v1` with `check_policy_compatibility.py`.
  - Require bitwise parity when momentum is off.
- **Labelling:** momentum runs get their own policy label and *experimental* maturity, as wind profiles did.

**M6. Validation and qualification**
- **Matrix:** the full 35-run AIJ matrix at 2 m, plus the 1 m subset (H04a and H04c).
- **External reference:** compare with M0b. The H04b gate is within 0.05 in per-direction R, and a plane RMS of at most 50 % of the diagnostic field's.
- **Held-out set:** H09's intervention transfer set, untouched until this point. Its 24 RANS references are generated from M0b onward, so they are ready.
- **Cost:** native end-to-end timing against §4, under the §2.2 protocol.
- **Paper:** the results, including failures, go into the paper's §6 or a follow-up paper.

## 6. Risks

| Risk | Signal | Response |
| --- | --- | --- |
| Too many steps for the budget | M1b's projected coarse stage exceeds 3 s (target) or 8 s (limit) | The best of S1–S3; failing that, enhanced mode only (§4) |
| The QES start gives no head start | M1b: plain and QES starts need similar steps | Budgets already assume a plain start. A0 then costs less than AΔ. |
| Numerical diffusion dominates at 4 m | M1c: ν_num / ν_t ≫ 1 in canopy cells, or receptors sensitive to the scheme | Second-order advection is primary. Upwind is used only as a robustness fallback, and is reported. |
| The kept Röckle detail is mostly artefact | A0 ≈ AΔ in M1c and M3 | Adopt A0 |
| Mixing-length RANS is not accurate enough | In M3, the coarse and full-grid solutions agree but both fail while RANS passes | Try the k–ℓ variant once, then stop (M3) |
| Subgrid mixing is missing on the coarse grid | M1c: coarse ν_t more than 2× below restricted M0a | The k–ℓ variant, not a harder C_d fit |
| C_d does not transfer from the fitting set to Case E | M2's objective is flat, or C_d differs between the block sizes | The declared scale-aware form; small-block and real-geometry tiles in the fitting set |
| Grid-origin sensitivity | M1c: origin shift changes K by more than 0.02 at p95 | Per-axis subgrid areas (§3.1); if that is still too sensitive, report it as numerical uncertainty |
| The domain top distorts the tower flow | M1c: the closed top is more than 0.01 U_ref from the padded one | Open top or coarse-only padding (§3.1), counted in the budget |
| No steady state exists (shedding behind towers) | The residual plateaus and the receptors oscillate | Report the run as unconverged, with the oscillation amplitude. The coarse grid and the limiter's damping make this less likely. |
| A 4 m grid cannot represent Case E's streets | The M1a connectivity audit fails | Exclude and flag the case. Fallback: the full grid as the enhanced mode. |
| The re-projection undoes the correction | Less than 90 % of Δ retained | Tóth–Roe prolongation |
| Fine Röckle detail contradicts the coarse flow | Many receptors carry the reversal flag | The damping variant, or A0 (§3.5) |
| The gates exceed what steady RANS achieves | M0b fails the absolute M3 gates | Gap-closure scoring, fixed before M0b results (M3) |

## 7. Out of scope

- LES, gusts and k transport (review C2).
- New Röckle zones in parallel. They return only if M3 fails.
- Any change to defaults before M6 passes.

## 8. Review changes (rev 2)

Each entry is a review finding and how revision 2 answers it. The IDs MR1–MR14 avoid a clash with the F-numbers of `CLAUDE_WIND_EXPERIMENTS.md`, which this plan also cites.

- **MR1. Feasibility was tested last.**
  - The finding: E5a's step-200 result shows the QES start gives little head start, so the 300-step gate "from the QES start" was unsupported.
  - The change: M1b (solver spike and kernel benchmark) is now the first gate, budgets assume a plain start, and SIMPLEC became a competitor (§3.3, §4, §5).
- **MR2. The stopping rule depended on the start.**
  - The finding: a relative residual drop depends on the start, and a window change is not remaining error.
  - The change: an absolute residual test, a remaining-error estimate from ρ, calibration against long solves, and δK renamed (§3.3).
- **MR3. The coarse-only control was dropped.**
  - The finding: the kept sub-4 m Röckle detail may be mostly zone-edge artefact.
  - The change: arm A0 was added (§3.5, §4, M1c, M3).
- **MR4. C2 was stated but not met.**
  - The finding: QES keeps λ = 0 in its outer lateral ring and its top layer, so the re-projection re-opens the inflow and the top, and the restriction is not divergence-free there.
  - The change: the coarse domain is the fine interior, the re-projection uses fixed fluxes, and QES's discrete fluxes are restricted (§3.1, §3.4, M5).
- **MR5. The domain top is 20 m above the tower.**
  - The finding: the "M1 boundary-sensitivity check" was never defined.
  - The change: three top treatments are declared in M1c, and padding is budgeted (§3.1, §4).
- **MR6. M2's canopies were nearly resolved at 4 m.**
  - The change: the fitting set spans b/Δ = 1–5, an identifiability check is added, and the scale-aware form is declared up front (M2).
- **MR7. The drag rule depended on the grid origin, and small cells could stall convergence.**
  - The change: resolved means a fully solid coarse face; per-axis subgrid areas with the intrinsic velocity; a small-cell merge rule; an origin-shift test (§3.1, M1c).
- **MR8. First-order upwind at 4 m.**
  - The finding: its numerical viscosity likely exceeds ν_t in the canopy.
  - The change: second-order deferred correction is primary, and QES_PHYSICS E5b's 75 % numerical-confirmation gate is restored (§3.2, M3).
- **MR9. The E5a operators are binary-mask with a global Δt.**
  - The change: FAVOR and local-Δt operator tests are listed (M1c).
- **MR10. The vertical grid.**
  - The finding: at 1 m the coarse cost would have grown, and Case E at 2 m cannot have four layers across H̄.
  - The change: the coarse vertical grid is set by target thickness, and the three-layer exception is declared and checked (§3.1, M0a).
- **MR11. M3 omitted H11a gates.**
  - The finding: balanced sign accuracy, strongest-speed-up recall and the exact Case D gates were missing.
  - The change: all are listed, with observables and paired uncertainty (M3).
- **MR12. "Both fail → closure" did not follow without M0b.**
  - The change: M0b is now required before the M3 decision, and the decision table has a RANS column and a gap-closure rule (M3).
- **MR13. The measured isolated buildings were unused.**
  - The change: Cases A and B were added to M1b, M0a, M1c and M3.
- **MR14. Smaller points.**
  - a subgrid-mixing trigger for k–ℓ (M1c);
  - coarse geometry charged per direction (§4);
  - the timing re-baseline (M0c);
  - an absolute floor on M1c's relative gate;
  - M3's full-grid comparator cost stated;
  - E5a closure (M0d);
  - C1 limited to the coarse scale (§1);
  - the full grid kept as the enhanced-mode candidate (§4).

## References to check before citing

These are new to the repo:
- Hirt & Sicilian 1985 (FAVOR);
- Coceal & Belcher 2004 (canopy drag);
- Santiago et al. 2008 (sectional drag coefficients in building arrays);
- Tóth & Roe 2002 (divergence-preserving prolongation);
- Richards & Hoxey 1993 (equilibrium inflow profiles);
- Walker & Ni 2011 (Anderson acceleration);
- Van Doormaal & Raithby 1984 (SIMPLEC).

These are already cited in the repo:
- Gowardhan et al. 2011 (QUIC-CFD);
- McAdams et al. 2010 (multigrid);
- the AIJ guideline, doi:10.1016/j.jweia.2008.02.058.
