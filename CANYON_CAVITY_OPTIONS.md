# Canyon and cavity options: what is on the table

2026-12-22. One page to support the default decision. The evidence is in the phase results under `docs/`
(OBLIQUE_CAVITY_PHASE3–5, SKEWED_VORTEX_PHASE3/5/5B/5C, CASE_D45 diagnosis).

**How to read the evidence:**
- **dtcc-sim** is trusted for direction, not for speed.
- **AIJ** (wind-tunnel data) scores speed almost only. It cannot judge direction, except Case D's split-fibre
  probes at 0°.
- **Development and held-out cases.** The dtcc-sim demo case (wind from the west) is a development case. AIJ C,
  and the dtcc-sim held-out runs, are held out.
- **"No benefit"** means the AIJ development speed score did not improve beyond its confidence interval.

## The building blocks

| Setting | Values | Status |
|---|---|---|
| `lee_cavity` | `legacy`, `reflected_gated_v1`, `reflected_v1` | gated is the new default (uncommitted) |
| `along_street_projection` | `legacy`, `signed` | signed is opt-in |
| `canyon_vortex` | `legacy`, `closed_loop_v1` | opt-in |
| Speed bound (`canyon_search="street_axis_v1"` + `along_street_profile="mw_cap_v1"`) | off, on | opt-in |
| `street_axis_v1` + `mw_v1` | | **rejected** (harm on held-out C, makes wakes faster) |

**What each setting changes:**
- **The cavity** changes the flow behind buildings (outside street canyons).
- **The canyon settings** change the flow inside detected street canyons.
- **Overlap.** Canyon cells overwrite cavity cells, so where a gap is detected as a canyon, the canyon setting
  decides the result.

## The combinations

### 1. Legacy everything (what main has committed)

- **For:**
  - fully qualified history;
  - every validation baseline is built on it.
- **Against:**
  - flow behind oblique faces runs straight back at the wall, the worst cavity error on dtcc-sim (pooled
    cavity p90 175°);
  - flow in the southeast slab gaps opposes dtcc-sim (direction error 56° at 1.75 m, 77° at 10 m; half the
    cells more than 90° off at 10 m).

### 2. Gated cavity (current uncommitted default)

- **For:**
  - **Held-out dtcc-sim** passes its declared rule: cavity p90 175° → 117°, and the clean-face median
    149° → 15°.
  - **AIJ:** no harm, fewer flags than `reflected_v1`, and no extra run time.
  - **Demo comparison:** p90 direction error 63/57/44° → 63/53/39° (1.75/5/10 m). The northeast gap improves
    (10 m: 44° → 33°).
- **Against:**
  - no AIJ benefit;
  - AIJ D 45° loses R 0.57 → 0.46 (diagnosed: no bug, spread over four probe groups);
  - the west gap gets worse at pedestrian height (72° → 81°);
  - it does nothing in the southeast gaps;
  - the gate at 22.5° rests on development cases (held-out gate test inconclusive).
- **Comfort map:** 3.7 % of cells change one class, mostly calmer.

### 3. `reflected_v1` cavity, without the gate

- **For:** better than gated on weakly oblique faces in held-out dtcc-sim (+19 robust points pooled).
- **Against:**
  - more AIJ flags than gated (21 not resolvable / 8 significant, against 14 / 5), including C-2H and D 22.5°
    at 1 m;
  - same D 45° loss;
  - no benefit.

### 4. Gated + signed tangent

- **For:**
  - **The largest direction gain found.** In the southeast gaps the error falls to 26° at 1.75 m and 34° at
    10 m; cells more than 90° off fall from 50 % to 8 % at 10 m.
  - **Demo whole map:** p90 63/53/39° → 47/31/30°.
  - **The 8 dtcc-sim rerun cases:** 264 cells robustly better, 1 worse.
- **Against:**
  - **Slower AIJ speed accuracy.** The development score falls; at 1 m the interval is below zero (−0.012).
    D thermistor hits drop.
  - **Faster gaps.** In the southeast gaps, already faster than dtcc-sim, speed rises by +0.10 to +0.16 m/s.
  - **The northeast gap.** It undoes the cavity's gain there (10 m: 33° → 40°; 1.75 m: 80° → 89°).
  - **Untested combination.** Never run on AIJ together with the gated cavity.

### 5. Gated + signed + speed bound

- **For:**
  - **Same direction gain as 4.** The bound changes no directions.
  - **Recovers most of signed's AIJ speed cost.** Development score −0.002 / −0.006, both intervals including
    zero.
  - **Fixes the along-street over-speed where streets run with the wind.** D 0° narrow streets fall from 0.65
    to 0.51 U_H (measured 0.32). Held-out C's q and R improve at every height.
  - **No harm on AIJ** under the current per-direction gate.
- **Against:**
  - no AIJ benefit;
  - same northeast-gap loss as 4;
  - +1–3 % run time;
  - **AIJ D 45° adds to the gated cavity's loss** (campaign below: R 0.46 → 0.39).
  - A pooled C-2H |bias| flag appears only under the old pooled view; it was a cancellation artefact and is
    referred, not counted.

### 6. Signed + closed-loop circulation (phase 3 package), with or without the bound

- **For:**
  - **Best direction at 10 m in the street gaps.** On demo-270 the median error is 10°, against 40° with
    signed alone: the closed loop removes the cross-street error above pedestrian height.
  - **The circulation improves held-out AIJ C** and E's correlation.
- **Against:**
  - **No AIJ benefit:** 1 m interval below zero, −0.011.
  - **Closed loop alone moves directions away from dtcc-sim**, so it only makes sense with signed.
  - **Untested combinations.** Never run with the bound or with the gated cavity.

### 7. Speed bound alone

- **For:**
  - **AIJ C and D 0° speed improve**: the clearest AIJ speed gain of any option.
  - **No harm under the per-direction gate.**
- **Against:**
  - no direction change at all;
  - AIJ benefit fails at 2 m (+0.007, interval from −0.001), and at 1 m it depends on the thermistor view.

## Summary

| Option | Direction (dtcc-sim) | Speed (AIJ) | Harm | Tested as a whole |
|---|---|---|---|---|
| 1 legacy | worst | reference | — | yes |
| 2 gated cavity | better behind buildings | neutral, D 45° loss | none | yes |
| 3 reflected cavity | slightly better than 2 on weak faces | neutral, more flags | none | yes |
| 4 gated + signed | much better in canyons | slightly worse | none | no (parts yes) |
| 5 gated + signed + bound | as 4 | about neutral, better along streets | none | no (parts yes) |
| 6 signed + closed loop (± bound) | best at 10 m | slightly worse | none | no (with bound or gated cavity) |
| 7 bound alone | unchanged | better along streets, benefit just misses | none | yes |

**Recommendation.** Option 5 is the strongest candidate if direction is what matters, and it is the only one
that improves direction without a speed-accuracy cost. Before it becomes the default it needs one AIJ run as a
whole, against option 2, with the gate declared beforehand, plus the dtcc-sim held-out cases. If 10 m direction
in street gaps matters as well, option 6 with the bound should run in the same AIJ campaign as a second arm.

## Campaign: option 5 against option 2 (declared 2026-12-22, before any run)

**Arms.** Each arm runs at 2 m and 1 m on A–E, with all 16 E directions in both states: 2 arms × 2 spacings ×
46 runs = 184 runs.
- **Control:** `production`, which is now the default package with the gated cavity (option 2).
- **Candidate:** `signed_bound`, the default plus `along_street_projection="signed"`,
  `canyon_search="street_axis_v1"` and `along_street_profile="mw_cap_v1"` (option 5).

**Settings.** The converged settings of the earlier gates: velocity stop, grid relaxation and a 20,000-iteration
cap. Script: `PACKAGE_GATE_PHASE=combo package_gate.py campaign|report`. Output:
`dtcc-sim-comparison/output/combo-gate/`.

**Pass rule.** These are the phase 5c rules unchanged, so the result compares directly with 5c (the same
pair of settings on the legacy cavity):

1. **No harm on A–E at either spacing** under the current gates: paired bootstrap, margins q/R 0.03,
   |bias| 0.02 per direction, tail 0.03. The pooled |bias| view and the √(|U|² + 2k) operator check are
   reported; a disagreement between views is referred, not counted.
2. **Development benefit at both spacings.** The interval of mean Δq over the D/E rows must lie above zero, with
   no |bias| harm.
3. **Direction against dtcc-sim.** Already on record: phase 5c, and the 2026-12-22 demo rerun with the gated
   cavity. It is not rescored here.

**Verdict.**
- **1 and 2 pass:** option 5 is a default candidate.
- **1 passes and 2 fails:** the same outcome as the gated cavity, with no harm and no measured speed benefit. The
  default decision then goes to the user, on the direction evidence (item 3).
- **1 fails:** option 5 stays opt-in.

**Reported for information, not gated:**
- **Interaction.** Is the change from adding signed + bound on the gated cavity the same as on the legacy
  cavity (5c)? Compared on the development benefit, D per angle and C per height.
- **D 45°.** Does the candidate add to the gated cavity's loss, R 0.57 → 0.46?
- **D 0° narrow-street speeds**, against 0.32 measured.
- **Cost:** run time and memory.

No constant, threshold or setting is changed after the runs.

## Campaign results (2026-12-22)

**Runs.** All 184 runs converged on code fingerprint `6ce976d5…`. Report: `dtcc-sim-comparison/output/combo-gate/report.md`.

**Verdict, by the declared rule: no harm (1) and no benefit (2)**, the same outcome as the gated cavity, so the
default decision goes to the user on the direction evidence.

| Rule | Result |
|---|---|
| 1. No harm | **Pass.** 0 harm at either spacing; A and B unchanged. C-2H \|bias\| improves per direction (−0.030) and worsens on the pooled view (+0.038 to +0.041). That is the cancellation artefact already seen in 5b and 5c, so it is referred. 11 flags are not resolvable, none significant; most are improvements (C-1H q +0.044, D split-fibre R +0.059). |
| 2. Development benefit | **Fail.** Δq +0.001 [−0.010, +0.012] at 2 m and −0.004 [−0.015, +0.007] at 1 m; Δ\|bias\| −0.003 and −0.004. The √(\|U\|² + 2k) check agrees. |

Informational:

**Interaction.** The effects add up and do not cancel:
- **Benefit.** On the legacy cavity (5c) the development benefit was −0.002 / −0.006; on the gated cavity it is
  +0.001 / −0.004.
- **D 45° losses add up.** R falls from 0.570 on legacy to 0.464 with the gated cavity, −0.106 (5c's
  signed + bound alone gave −0.068), and to 0.386 with gated + signed + bound. The sum of the two separate losses
  is −0.174; the combination loses −0.184. Hits fall 29 → 25 at 2 m and 33 → 23 at 1 m.

**D per angle**, from gated to gated + signed + bound:

| Angle | Spacing | Hits | R | Bias |
|---|---|---|---|---|
| 0° | 2 m | 30 → 34 | 0.640 → 0.694 | +0.094 → +0.073 |
| 22.5° | 2 m | 32 → 32 | 0.512 → 0.522 | — |
| 45° | 2 m | 28 → 25 | 0.464 → 0.386 | — |
| 0° | 1 m | 29 → 32 | — | — |
| 22.5° | 1 m | 36 → 36 | — | — |
| 45° | 1 m | 26 → 23 | — | — |

**D narrow streets**, mean speed against the measured value:

| Angle | Measured | Gated | Gated + signed + bound | Hits |
|---|---|---|---|---|
| 0° | 0.32 | 0.65 | 0.51 | 0 → 2 |
| 45° | 0.34 | 0.13 | 0.40 | 0 → 6 |

**Why D 45° drops while its narrow streets get closer.** The loss is outside the narrow streets.

**Cost.**
- Total time: +3 % at 2 m (150 → 155 s) and +4 % at 1 m (266 → 277 s).
- Peak memory does not compare between the processes (the control's 1 m peak is higher).

## Decision (2026-12-22)

**The user made option 5 the default:** gated cavity + signed tangent + bound. Nothing is committed.

**Python resolution.** With `wake=2` and no `wake_blend`, `wind.Parameterizations()` resolves:
- `along_street_projection="signed"`, `canyon_search="street_axis_v1"` and `along_street_profile="mw_cap_v1"`;
- this needs `street_canyon=1` and no `canyon_end_fade`; otherwise the three resolve to `"legacy"`;
- an explicit `canyon_search="legacy"` leaves the profile `"legacy"`.

**What stays legacy.**
- The native `ModelSettings` defaults and the reference model stay legacy.
- A payload without these fields reads as legacy.
- `canyon_vortex` (closed loop) stays opt-in.

**Validation.** `REFERENCE_PARAMETERIZATIONS` pins the three settings to legacy. `PRODUCT` equals the new default.

**Still open:**
- the held-out dtcc-sim cases for option 5;
- Michelstadt;
- `pedestrian-v1` re-qualification (as before);
- the terrain branch. `canyon_search="street_axis_v1"` assumes flat ground; this branch has no terrain, but
  the default must be checked when terrain is merged.

## Re-check after the bound clamp and the courtyard fix (declared 2026-12-22, before any run)

Two native fixes landed on main after the campaign above (RELEASE_REVIEW.md S1, S2; main `2f9c998`, merged
into develop `8a514c9`):
- **Bound clamp.** On a street turned against the grid the bound could raise or reverse a face component;
  it now only moves a face toward zero. Grid-aligned streets are unchanged.
- **Courtyard fix.** The tall-building zone measures its reach from the outer ring and turns its sectors about
  the outer ring's vertex mean. Towers without a courtyard whose vertex mean lies inside are unchanged.

Builds: **before** = develop `fff25a2` (identity `1f92f9b1…`; the `786a7016…` in its CHANGELOG was stale), **after** = develop `8a514c9` (identity
`c33b8162…`). Both are built the same way (AppleClang 17 Release, Python 3.13) in their own worktrees.

**A. The declared campaign again** (`PACKAGE_GATE_PHASE=fixes`, output `dtcc-sim-comparison/output/fixes-gate/`).
The combo arms, settings and rules 1 and 2 above, unchanged, on the after build: option 5 (`signed_bound`)
against option 2 (`production`, now set to the legacy canyon explicitly because the default carries option 5).
The same campaign runs on the before build as the reference for B.

**B. Before against after, AIJ.** For each arm, the after build against the before build, under the same
gates: paired bootstrap, margins q/R 0.03, |bias| 0.02 per direction, tail 0.03, on A–E at 2 m and 1 m.

**C. Before against after, dtcc-sim direction** (`fixes_check.py`). The default model at 1 m on the 8
reference cases and the demo case, after against before, with reference_check's robustness rule (same sign on
every mesh, beyond dtcc-sim's own mesh change and the minimum effect). Direction is primary; speed is
information only.

**Pass rule for the fixes.**
1. **A:** option 5 still has no harm against option 2 (rule 1). Rule 2 (benefit) is reported; it failed before
   and is not expected to change.
2. **B:** no harm, after against before, for option 5 at either spacing.
3. **C:** no robustly worse direction cell on the reference cases, and no worse demo direction p90 at any of
   the three heights beyond 1 degree.

**If one fails**, the fixes stay (they remove a physical defect: a cap that raises speed, and a zone inside a
building), and the failure is reported to the user with its cause before the release. No constant, threshold
or setting is changed after the runs.

## Re-check results (2026-12-22)

All 368 runs (184 per build) converged; code fingerprints `da9a5961…` (before) and `1f83aba0…` (after).
Reports: `dtcc-sim-comparison/output/fixes-gate/report.md` (A), `output/fixes-check/aij/<arm>/report.md` (B),
`output/fixes-check/reference/summary.md` and `output/fixes-check/demo-summary.csv` (C). The before build's
records are in the `dtcc-qes-before` worktree (`dtcc-sim-comparison/output/fixes-gate/`).

**Verdict: the fixes pass all three rules.**

| Rule | Result |
|---|---|
| A. Option 5 against option 2 on the after build | **Pass, unchanged.** 0 harm, 11 not resolvable, none significant; the pooled C-2H \|bias\| view is referred as before (per direction −0.030, pooled +0.038). Benefit still fails: Δq +0.001 [−0.010, +0.012] at 2 m, −0.004 [−0.015, +0.007] at 1 m, the same values as the original campaign. |
| B. After against before, AIJ | **Pass.** 0 harm and 0 unresolvable rows for both arms at both spacings. Option 2: everything but Case E is bitwise identical (the courtyard fix touches only Case E's buildings), and E's scores move by less than 0.0001. Option 5: A and B bitwise identical; the largest change on any gated score is −0.0008 (E-before K_scalar q at 1 m). Case D 45° unchanged (R 0.386, hits 25 / 23). Cost unchanged. |
| C. After against before, dtcc-sim | **Pass.** 0 robustly better, 0 robustly worse, 1380 unresolved cells. The seven street cases are bitwise identical; the demo planes change by 0.002–0.005 m/s on average (max 0.74 m/s at single points). Demo p90 direction error 47.03 → 47.20°, 30.80 → 30.84°, 29.88 → 29.87° at 1.75 / 5 / 10 m; median within 0.02°; speed bias +0.005 m/s (information). |

The reference set has 13 case folders (six demo directions and seven streets), not the 8 named in the
declaration; all 13 were scored.
