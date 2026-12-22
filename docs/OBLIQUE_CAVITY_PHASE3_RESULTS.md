# Oblique cavity, phase 3: held-out dtcc-sim

2026-12-22. Plan: OBLIQUE_CAVITY_PLAN.md rev 3, phase 3. Branch `feature/oblique-cavity` at 2202441 (native
identity `786a7016…`). Script: `dtcc-sim-comparison/oblique_cavity_phase3.py`; its interpretations were
written into its docstring before its first run. Output: `dtcc-sim-comparison/output/oblique-cavity/phase3/`
(verdict.txt, gains.csv, scores.csv, pooled.csv, counts.csv; cached QES planes per case).

## Verdict

| | production | phase 3 package |
|---|---|---|
| **Candidate `reflected_gated_v1` vs `legacy`** | **PASS** (1–4) | **PASS** (1–4) |
| **Gate test** (gated vs `reflected_v1`, held-out weak stratum) | **INCONCLUSIVE**: 129 fine points < 300 | **INCONCLUSIVE**: 129 < 300 |
| `reflected_v1` vs `legacy` (information) | PASS (1–4) | PASS (1–4) |

Under the declared rule, **the gate stands on phase 2's evidence alone**, and that is recorded here. The
thin held-out weak stratum points the other way: in both held-out cases with weak points, `reflected_v1` is
better than the gate (see below). It is below the floor, so it decides nothing, but the user should know it
before phase 4.

## Before scoring

- **Held-out files.** All 10 runs (phase 3a) were checked only for: loading, case id, mesh size against their
  folder, and the solver's stop reason. All 10 stopped `converged`, with the same solver settings as the
  development runs. No field was looked at before the script ran.
- **Cost (R1 step 8), re-timed on a quiet machine** (load 1.9–3.7) before scoring: gated 0.726 s init and
  1.07 s total against legacy's 0.734 s and 1.08 s. That is −1 %, so it passes the < 2 % budget. The figures are added to
  [OBLIQUE_CAVITY_PHASE_R1_RESULTS.md](OBLIQUE_CAVITY_PHASE_R1_RESULTS.md).
- **Solves.** 30 QES solves (5 cases × 3 arms × 2 canyon settings), all converged. In every case and canyon
  setting the three arms' flags are identical.

## Candidate conditions (gated vs legacy)

Gain is positive when gated is better; "coarse/fine" are the case's two dtcc-sim meshes (demo m12.5/m6.25,
street m6.25/m4.4). Production first; the package differs only where noted.

**1. No overall harm (all-point p90).** Robustly worse in 0 of 5 cases on both settings. Robustly better
in demo-202.5 (+3.5/+4.4, production only), street +37.5 (+122/+121) and street +67.5 (+4.8/+4.6).

**2. Benefit (pooled cavity p90).**
- Production: 175.2° → 117.5° (fine, n = 17947), gain +59.9/+57.7.
- Package: 175.3° → 119.9°, gain +59.1/+55.3.
- Per case (production), cavity p90 is robustly better in 4 of 5 cases: demo-202.5, demo-247.5, street +37.5 and street +67.5. Demo-337.5 is unresolved (−0.8/+0.5). On the package, demo-202.5 is still better (+10.6/+2.7).

**3. Clean median (≥ 5°).** Pooled 148.9° → 14.7° (fine, n = 10964), gain +135.7/+134.1, on both settings.

Unlike phase 2, the benefit is not a pooling artefact. Street +37.5 holds 71 % of the clean pool, but per case the clean median is robustly better in every case:

| Case | n (fine) | legacy → gated, clean median (fine, production) | gain coarse/fine |
|---|---|---|---|
| demo-202.5 | 1643 | 88.3° → 34.3° | +43.7/+54.0 |
| demo-247.5 | 30 | 33.3° → 29.0° | +2.5/+4.3 (package: unresolved) |
| demo-337.5 | 90 | 65.4° → 62.7° | +11.6/+2.7 |
| street +37.5 | 7811 | 149.8° → 14.7° | +135.7/+135.1 |
| street +67.5 | 1390 | 176.5° → 3.6° | +172.8/+172.9 |

The street walls show the mechanism the plan was written for. Legacy's −U cavity runs the along-street flow backwards (along-face agreement 19 % and 8 %), and the reflection corrects it (97–98 %). Demo-202.5 shows it in a real district: along-face agreement rises from 59 % to 78 %.

**4. No stratum harm.** The rule is median error, per case where n ≥ 100, and pooled.

| Stratum | Case | n (fine) | gain coarse/fine, production | package | Result |
|---|---|---|---|---|---|
| weak | street +67.5 | 104 | +17.5/+4.0 | +17.5/+4.0 | not worse |
| weak | demo-202.5 | 25 | −10.0/−11.7 | −11.9/−12.2 | below 100, not tested |
| weak | pooled | 129 | +8.3/+5.7 | +8.4/+5.7 | not worse |
| taller | demo-202.5 | 364 | +11.9/+3.4 | +5.0/−7.0 | not worse |
| taller | demo-337.5 | 241 | −0.0/−0.0 | +0.1/−0.0 | not worse |
| taller | pooled | 654 | +4.6/+0.2 | +0.8/−3.2 | not worse |

Demo-247.5's taller stratum has 49 points, so it is not tested.

R2's development worry, that gated is worse than both arms on the taller stratum, does not recur on the held-out cases. The held-out taller stratum is small, though: 654 points in two cases.

## Gate test (gated vs `reflected_v1`, weak stratum)

| | n (fine) | gated → reflected_v1, median (fine) | reflected_v1 gain coarse/fine |
|---|---|---|---|
| demo-202.5 | 25 | 32.2° → 13.0° | +18.6/+19.1 |
| street +67.5 | 104 | 124.2° → 112.9° | +16.1/+11.3 |
| pooled | 129 | 112.0° → 93.1° | +22.7/+18.9 (robust) |

The numbers are the same on both canyon settings.

- **Declared result: INCONCLUSIVE.** The pool has 129 points, against a floor of 300. If the floor had been met, both legs would have pointed to "not supported": the pool is robustly better under `reflected_v1`, and so is the 1 qualifying case of 1.
- **The held-out weak points reverse phase 2's sign.** In phase 2 the weak loss came from the demo at 225° (−27°) and at 270° (−11°). Street +15° favoured reflection there. Here both held-out weak sets favour reflection:
  - **Street +67.5's end faces sit at exactly 22.5°**, the case the plan predicted from geometry. All three arms are poor there: dtcc-sim turns the flow 113–128° away from QES. This is the unmodelled weak regime of the plan's risks section. Reflection is the least wrong.
  - **Demo-202.5's 25 points** favour reflection by 19°, but they are too few to weigh.
- **Taken together.** The evidence for the gate now rests on two development demo directions. Against it stand street +15 (development) and both held-out weak sets. Neither side meets a declared bar. The plan sends the choice back to the user only on a "not supported" result, so phase 4's candidate stays `reflected_gated_v1`. The user may still choose `reflected_v1` before phase 4; see the questions below.

## Mechanical checks (information, as R2)

- **Clean stratum.** Gated equals `reflected_v1` in every case, with no metric robustly different. The gate acts as declared on clean faces.
- **Weak stratum.** Gated is *not* equal to legacy in either case. This is the same projection coupling R2 found at demo-292.5:
  - **Street +67.5** (n = 104): gated is 4° better than legacy, and along-face agreement is +12.8 pp. The 22.5° end faces sit between reflected long walls, and they take part of their flow after the solve.
  - **Demo-202.5** (n = 25): gated is 12° *worse* than legacy on the median. Too few points to diagnose.

## Stratum content

| Case (fine mesh) | all | cavity | clean | weak | taller |
|---|---|---|---|---|---|
| demo-202.5 | 33858 | 2740 | 1643 | 25 | 364 |
| demo-247.5 | 33813 | 3250 | 30 | 0 | 49 |
| demo-337.5 | 33888 | 1701 | 90 | 0 | 241 |
| street +37.5 | 32644 | 8701 | 7811 | 0 | 0 |
| street +67.5 | 33092 | 1555 | 1390 | 104 | 0 |

At 247.5° and 337.5°, most cavity points lie behind faces within 10° of the wind, or near corners, so the strata exclude them. Their cavity-point effect is small (+1.5° and +3.1° on the median).

As the risks section expected, the held-out set holds few weak faces.

## For the user before phase 4

1. **Which setting goes to AIJ.** By the declared rule, the candidate is `reflected_gated_v1`, because the gate test is inconclusive and not failed. The held-out weak evidence, thin as it is, favours `reflected_v1`. Outside the weak stratum, the two settings are indistinguishable on held-out data. Phase 4 could run both, at about twice the campaign cost.
2. **What a default requires.** This is the plan's open phase 4 question, shared with D2.
