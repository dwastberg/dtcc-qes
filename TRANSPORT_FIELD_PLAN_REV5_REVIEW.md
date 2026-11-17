# Review of `TRANSPORT_FIELD_PLAN.md` revision 5

2026-11-17. This reviews revision 5 (+416/−194 lines against commit `8cc23c4`). Its factual claims were
checked against the code, and its new gates against the stored data.

**Status:** all four recommendations and the smaller points are incorporated in revision 6 of the
plan (§13), agreed by the maintainer on 2026-11-17.

## Verdict

Revision 5 is mostly a clear improvement. It removes several overclaims of revision 4, and it makes the
numerical contracts testable. One factual correction it makes is to an error of revision 4.

Four points need changing before implementation starts. Two of them, R1 and R2, would stop or
deadlock the work for reasons unrelated to physics.

| # | Issue | Effect if left as is | Recommendation |
|---|---|---|---|
| R1 | Hard topology rule (P2.4, M1a) | **Case E is rejected at M1a and the fast coarse line stops** before any momentum is solved | Keep "never join separated fluid", but give each fluid component in a coarse cell its own unknown (M1c scope) instead of rejecting the case |
| R2 | G5 non-inferiority margins against the measured interval widths | Practically unpassable: even two equally scoring models fail | Calibrate the margins on the measured paired-interval widths, now and before any P2 result |
| R3 | K_T (QES-Turb k) as the primary thermistor observable | Mean-flow gates decided by a k field known to be wrong; not computable for the Python candidate or the RANS fields | Absolute gates on mean-vector K, as they were designed; relative and non-inferiority gates under both observables; add a native "turbulence on a supplied field" hook |
| R4 | Ordering: M1c-native before M1c | Native work that A0 (now first) does not need | Move the face export behind G11 (AΔ only); put the turbulence hook of R3 in its place |

## What I verified and agree with

1. **Mixing length.** `wind.Turbulence()` defaults to `mixing_length="height"` (`src/dtcc_qes/turbulence.py:23`).
   The wall-distance closure needs `Turbulence(mixing_length="wall_distance")`; revision 4 was wrong
   here. κ is applied once, in `TURBGeneralData.cpp:144` (`Lm = vonKar × distance`), and the export
   carries `Lm` (`bindings.cpp:225`). "Never multiply by κ again" is right.
2. **Restriction.** It preserves the integrated fine continuity residual; it does not make the field
   divergence-free. Revision 4 overclaimed.
3. **Boundary classification.** Inflow is prescribed; outflow has p = 0 and zero-gradient velocity.
   Revision 4's "approach flux on every ring face" was wrong for outlets.
4. **Frontal area** as half the sum of absolute projected areas per axis is the correct count. Wall
   shear on every surface once, separate from form drag, is also correct.
5. **The ambient source** as the discrete empty-domain residual, computed once and never from the
   urban field, is correct. So is the full momentum-budget audit. This is the most important physics
   correction in revision 5.
6. **The k–ℓ variant** is now fully specified: Kato–Launder production, boundary conditions, and
   references regenerated with the same closure.
7. **Stopping.** The physical continuity limits after the final pressure solve, and the
   contraction-estimate rules, are right.
8. **Transfer.** The vector transfer error (e_abs, e_rel) replaces "90 % retained", which measured
   magnitude only. The weighted adjoint identity is right for stretched and merged grids.
9. **M1b** is a screen and M4 the proof. The 12/20 s limits are absolute.
10. **M2's fit protocol,** identifiability rule and leave-one-family-out test are good protection
    against overfitting.
11. **M0b's physical reference** is the guideline domain, with volume fields saved.
12. **Data labels.** A/B/C are relabelled "previously inspected", and H09 is not a substitute for
    measurements. Both are more honest.
13. **A0 first,** with AΔ admitted only through G11. That is simpler and appropriate.
14. **The bootstrap defaults** cited exist: `REPLICATES = 2000`, `DEFAULT_SEED = 20261115` in
    `tools/experiment_tools/statistics.py`.

## R1. The hard topology rule rejects Case E at M1a

The plan's 4 m connectivity audit was applied to the cached 2 m solid masks
(`research/transport_field/cache`), with 2 × 2 fine columns per coarse cell, below about 2 H̄:

| Case | Coarse cells with fluid | Cells with more than one fine-fluid component | Share of fluid volume |
|---|---|---|---|
| A, B, C 1H, D | 142,250–194,520 | 0 | 0 |
| E before | 102,659 | 255 | 0.12 % |
| E after | 102,302 | 255 | 0.12 % |

Revision 4's 1 % rule passed Case E. Revision 5 rejects any split cell, so Case E fails M1a, and M1a
says that stops the fast coarse line. The 1 m → 4 m audit can only add split cells.

**The principle is right.** One unknown must not join streets through a wall. Rejecting the case is the
wrong response for 0.12 % of the volume.

**Recommendation.** Make component-wise unknowns part of M1c: a coarse cell holding n fine-fluid
components carries n pressure and velocity unknowns, with faces split by component. This is standard
cut-cell agglomeration. Keep revision 5's tests (thin wall, narrow passage, pockets, origin shifts) as
the acceptance for it, and keep rejection only for cases the split representation cannot handle.

## R2. G5's non-inferiority margins are smaller than the sampling noise

G5 requires the whole paired 95 % interval to lie inside margins of R −0.02, q −0.02 and MAE 1.05×.
These are the intervals for two existing, genuinely different models: the shipped default (B0) and
`wake=3, tall_buildings=1` (B1, vector). They use revision 5's exact scheme: Case E at 2 m, 2,000
draws, seed 20261115, probes and directions resampled.

| E state | Paired difference B1 − B0 | Point | 95 % interval | Width |
|---|---|---|---|---|
| before | R | +0.024 | [−0.027, +0.082] | 0.11 |
| before | q | +0.193 | [+0.115, +0.265] | 0.15 |
| after | R | +0.164 | [+0.095, +0.237] | 0.14 |
| after | q | +0.002 | [−0.095, +0.091] | 0.19 |
| after | MAE ratio | 0.951 | [0.816, 1.129] | 0.31 |

- **The half-widths dwarf the margins:** about 0.06 for R and 0.08–0.09 for q, against 0.02.
- **To pass non-inferiority, a candidate has to be better.** It needs roughly +0.04 in R and +0.07 in q
  on every gated case and state, including each Case C height and Cases A/B.
- **Example:** B1 against B0 in E-after scores equal in q (+0.002) and fails both the q and the MAE
  margin.
- **Consequence:** G5, which M3 and M6 both require, would make almost every candidate inconclusive.
  That says nothing about whether it is better or worse.

**Recommendation.** Keep revision 5's margins on the point estimate. Require the interval bound only
against looser margins calibrated now from these measured widths: for example R ≥ −0.06, q ≥ −0.09,
MAE ≤ 1.15×.

- **Calibration data:** B0 and B1 on every gated dataset, computed and frozen in the acceptance
  manifest before any P2 score. It uses no P2 result, so it stays prospective.
- **The same check for the absolute gates of G2:** they now need the confidence bound past the
  threshold, which is stricter than H11a's point targets. Keep that, but record the baseline
  intervals so the bar is known in advance.

## R3. The primary thermistor observable depends on QES-Turb's k

Revision 5 makes K_T = √(speed² + 2 k_QES)/U_ref the primary scored quantity for the C, D and E
thermistors, and removes the vector-against-thermistor gates.

**Against it:**

- **QES-Turb's k is known to be wrong.**
  - Its upstream level is 0.31–0.44 of the tunnel's (R11).
  - Its in-city pattern has R ≈ 0.
  - In the current report, √(|U|²+2k) scores worse than |U| on Case E: q 0.08 against 0.16 before,
    FB −0.63 against −0.42.
- **The gates would be decided by an unvalidated k.** A momentum correction changes the velocity
  gradients and with them QES-Turb's k, so a mean-flow candidate could pass or fail through k.
  `QES_PHYSICS_MODEL_EXPERIMENTS.md` §10.2 required the opposite: raw mean-vector output for mean-flow
  gates, with the proxy shown separately. Revision 5 supersedes that without addressing the reason.
- **The absolute thresholds of G2 were set for mean-vector K** (F11's H11a). On K_T the baselines move
  (E-before FB −0.63), so the same numbers mean something else.
- **It cannot be computed as specified.** No binding runs QES-Turb on a supplied velocity field: the
  native module exposes `prepare`, `solve`, `_solve_trace` and `_solve_experiment`, and turbulence runs
  only inside a solve. The Python candidate of M1c and M3, and the M0b fields, therefore have no K_T
  without new native code. That code is not in M-setup or M1c-native.

**For it:** thermistors do read something close to RMS speed (§3.1), and mean-vector K penalises
correct models in sheltered areas.

**Recommendation.**

- **Absolute gates on mean-vector K,** as designed: G2, G3 and the G4 fetch gate.
- **Relative and non-inferiority gates under both observables:** G1, G5, G6, G7, G10 and G11 must pass
  with mean-vector K and with K_T. Then no result depends on the choice of observation model.
- **Keep H** for D as sensitivity, as revision 5 has it.
- **Add the hook:** a research-build native entry point, "run QES-Turb on this supplied velocity
  field", in place of M1c-native (R4), with a parity test against `solve` on an unmodified field.

## R4. Native work ordering

With A0 first, nothing in A0 needs QES's face fluxes. Its F0 = R(ambient profile) needs only the solid
mask, and its final field needs the fixed-flux projection, which `mac_pressure.Pressure` provides in
Python. M1c-native (exact face export) is needed only for AΔ.

**Recommendation.**

1. Sequence: M-setup → M0b, M0c, M1a → M1b → M0a → **turbulence hook** → M1c (A0) → M2 → M3.
2. Add the face export only if A0 passes M1c and AΔ is to be tried for G11.

## Smaller points

- **Translation test cost and resolution.** Offsets of 1 and 3 m need a fine reference at 1 m or
  finer; a 2 m mask cannot represent them. Each offset × axis × wind × block is an M0a run (up to
  2 blocks × 2 winds × 7 distinct offsets). Budget these and state the reference resolution.
- **The name "A0 solver spike" for M1b.** M1b runs on the full fine binary mask, not the coarse grid.
  "Plain-start solver spike" says what it measures.
- **P2.0, carried over from revision 4.** "Enough for M1b, M0a and M2" should read "M1b and M0a". M2
  needs M1c's coarse operators.
- **M-setup at about a week** looks tight now that it also includes the acceptance manifest, the
  evaluator with its synthetic tests, and the adapter.

## Evidence

- **Topology count:** a script over `research/transport_field/cache/*_r2.npz`, labelling each 2 × 2
  column's fluid with `scipy.ndimage.label` at each layer below 2 H̄.
- **Intervals:** B0 from `research/transport_field/cache`, B1 from
  `research/transport_field/out/options/w3tb`, with `tools.experiment_tools.statistics.resamples`
  (default replicates and seed).
- **Code facts:** `src/dtcc_qes/turbulence.py:16-35`, `src/qes_core/winds/TURBGeneralData.cpp:144`,
  `src/cpp/bindings.cpp:225` and the binding list (`bindings.cpp:302-440`).
