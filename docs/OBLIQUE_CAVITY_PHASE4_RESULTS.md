# Oblique cavity, phase 4: AIJ gate, both settings

2026-12-22. Plan: OBLIQUE_CAVITY_PLAN.md rev 3, phase 4. The campaign was declared in the plan before any run.
- **Both arms run.** After phase 3's inconclusive gate test, the user decided to run both settings.
- **Build.** `feature/oblique-cavity` at 2202441, native identity `786a7016…`, code fingerprint `75414671…`.
- **Campaign.** `PACKAGE_GATE_PHASE=cavity dtcc-sim-comparison/package_gate.py campaign`, followed by `report`.
- **Arms.** `production` (the control, `lee_cavity="legacy"`), `gated` (`reflected_gated_v1`) and `reflected` (`reflected_v1`). All use the default model and the production canyon settings.
- **Cases.** A–E at 2 m and 1 m, all 16 E directions in both states, converged settings, revised gates with margins unchanged.
- **Output.** In `dtcc-sim-comparison/output/cavity-gate/`: report.md and its CSVs, plus `changed-1e-06.csv` and `changed-0.05.csv` from `oblique_cavity_phase4_changed.py` (information).

## Verdict

| | gated | reflected |
|---|---|---|
| **Harm** (any gated row, either spacing, held-out A/B/C and tails included) | **0** | **0** |
| Not resolvable / significant beyond the margin | 14 / 5 | 21 / 8 |
| Benefit 2 m (Δq, Δ\|bias\| on development thermistor K) | FAIL: −0.004, +0.003 | FAIL: −0.009, +0.003 |
| Benefit 1 m | FAIL: −0.012, +0.002 | FAIL: −0.021, +0.002 |
| Operator check, bias views | consistent | consistent |
| Script verdict (no harm *and* benefit) | FAIL | FAIL |

- **No harm.** Neither arm harms any gated row.
- **No benefit.** Neither arm passes the AIJ benefit test. The plan expected this: the change rewrites the cavity's direction, not its speed.
- **Under the plan's proposed default rule** (no AIJ harm, a robust dtcc-sim direction benefit, no AIJ speed benefit required), both arms would qualify. That rule is still the user's decision. Under the standard rule, which requires benefit, neither does.

**Between the arms, AIJ favours the gate.** Gated has fewer flagged rows (5 against 8). The flagged rows that only reflected has are explained by the faces the gate keeps legacy:
- **Held-out C-2H.** Thermistor `K_scalar` q is flagged only for reflected, at −0.053 (2 m) and −0.044 (1 m). Mean-vector q at C-2H: production 0.300, gated 0.275, reflected 0.264 (2 m).
- **D at 22.5°.** The 1 m hits are: production 37/66, gated 36/66, reflected 30/66. R is 0.573, 0.549 and 0.487.

This runs opposite to phase 3's thin held-out dtcc-sim weak stratum, which favoured reflected on direction. AIJ measures speed, though, and dtcc-sim direction. Neither signal is strong.

## Built-in controls

- **A and B** (single buildings at 0°) are bitwise identical to production in both arms, at both spacings. So is **D's split fibre at 0°**: direction hits 15/33, u signs 21/29 and v signs 13/25 are unchanged.
- **D's 8 narrow-street probes** are unchanged at every angle: the canyon overwrites cavity cells there.
- **Cost.** The arms take 145 s at 2 m and 256 s at 1 m for 46 runs, against production's 144 s and 256 s. Peak memory is the same.

## Where the arms act (Case D)

| Spacing | Angle | Production hits / R | Gated hits / R | Reflected hits / R |
|---|---|---|---|---|
| 2 m | 0° | 30 / 0.640 | identical | identical |
| 2 m | 22.5° | 32 / 0.543 | 32 / 0.512 | 29 / 0.445 |
| 2 m | 45° | 29 / 0.570 | 28 / 0.464 | 28 / 0.464 |
| 1 m | 0° | 29 / 0.640 | identical | identical |
| 1 m | 22.5° | 37 / 0.573 | 36 / 0.549 | 30 / 0.487 |
| 1 m | 45° | 33 / 0.568 | 26 / 0.465 | 26 / 0.465 |

**D at 45°** is where both arms lose, and where gated equals reflected, since the faces there are at 45°, which is clean. All of the flagged D r rows of the gated arm come from this angle.
- **Speed after the solve.** The cavity write keeps |U|. Even so, 17 probe-directions change by more than 0.05 after the solve, in both arms. 12 of them get slower. Their mean goes from 0.465 to 0.432, against a measured mean of 0.540, so production was already too slow there on average.
- **Probes.** 7–9, 12–14, 31, 34, 35, 38, 44, 46, 47, 49, 50, 52 and 59, in the block wakes, not in the narrow streets.
- **Mechanism.** The reflected along-face flow is turned toward the next block row, and the projection takes speed out of the wake centre.

  This is a reading, not a tested mechanism. It is the same angle as the skewed-vortex D45 loss, but a different set of probes: that loss was in the narrow streets.

**D at 22.5°.** The faces are at 22.5° (weak, so legacy under the gate) and 67.5° (clean, so reflected).
- Gated moves 2 probe-directions by more than 0.05 (probes 35 and 39), and reflected moves 10–11.
- On the 7 cells where the two arms differ, the mean |error| is:

  | Spacing | Production | Gated | Reflected |
  |---|---|---|---|
  | 2 m | 0.107 | 0.104 | 0.171 |
  | 1 m | 0.118 | 0.115 | 0.182 |

## Case E

The changes are small.
- **Summed hits (2 m), production → gated → reflected.** Before: 251 → 246 → 248. After: 474 → 469 → 467.
- **At 1 m, after.** Hits go from 458 to 467 in both arms.
- **Changed cells.** At the 0.05 threshold, which is post hoc, chosen after the 1e-6 count reached nearly every cell:
  - E before: 6–9 changed probe-directions; E after: 47–60.
  - On those cells both arms *lower* the mean |error|. After, at 1 m: 0.190 → 0.167 for gated, and 0.184 → 0.166 for reflected.
  - The arms differ from each other on only 1 cell (before) and 5 cells (after).

## Held-out C (mean-vector speed)

| Spacing | Height | q: production / gated / reflected | R: production / gated / reflected |
|---|---|---|---|
| 2 m | 0H | 0.358 / 0.328 / 0.339 | 0.528 / 0.547 / 0.550 |
| 2 m | 1H | 0.306 / 0.317 / 0.339 | 0.401 / 0.425 / 0.419 |
| 2 m | 2H | 0.300 / 0.275 / 0.264 | 0.199 / 0.177 / 0.176 |
| 1 m | 0H | 0.361 / 0.331 / 0.333 | 0.523 / 0.541 / 0.545 |
| 1 m | 1H | 0.311 / 0.317 / 0.325 | 0.390 / 0.413 / 0.411 |
| 1 m | 2H | 0.294 / 0.269 / 0.261 | 0.202 / 0.180 / 0.181 |

None of these changes is harm. Only reflected's C-2H `K_scalar` q is flagged as significant beyond the margin.

## Decisions for the user

1. **The default rule** (the plan's open question, shared with D2). Under the proposed rule (no AIJ harm plus a dtcc-sim direction benefit), `reflected_gated_v1` qualifies:
   - **AIJ:** no harm, and fewer flags than `reflected_v1`.
   - **dtcc-sim:** robust direction benefit in phases 2 and 3.

   Under the standard AIJ rule, which requires benefit, neither setting qualifies, and both stay opt-in.
2. **Gated or reflected.** The evidence is split, and weak on both sides:
   - **For the gate:** AIJ D 22.5° and held-out C-2H on speed, and development dtcc-sim demo 225/270 on direction.
   - **Against it:** phase 3's held-out weak stratum on direction (129 points, below the floor).

   Recommended: `reflected_gated_v1`.
   - On AIJ it is never worse than reflected on a gated row, and reflected's extra flags fall on held-out C.
   - Its one loss to reflected is phase 3's weak stratum. That test is below its declared floor.
3. **D 45°.** Both settings lower D's 45° correlation, R 0.57 → 0.46. That is flagged but not resolvable harm, through slower wakes after the solve. It is worth knowing before a default change, and it could be diagnosed in its own step.
