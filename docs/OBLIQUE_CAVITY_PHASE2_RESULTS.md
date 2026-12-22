# Oblique cavity, phase 2: dtcc-sim development scoring

2026-12-21. Build: `feature/oblique-cavity` 990cf24. Plan: OBLIQUE_CAVITY_PLAN.md rev 2, phase 2.
Script: `dtcc-sim-comparison/oblique_cavity_phase2.py`. Output: `dtcc-sim-comparison/output/oblique-cavity/phase2/`
(scores.csv, gains.csv, pooled.csv, wall.csv, control.csv, verdict.txt).

## Final verdict, after phase 0d (2026-12-21)

Phase 0d's dtcc-sim meshes (street +15° and +45° at 4.4 m, 1.9 h and 1.3 h) arrived and the script was re-run
unchanged. The QES solves came from its cache; only the new meshes were sampled. All 7 cases are now mesh-paired.

**Declared development verdict: PASS, on both canyon settings.** As predicted below, condition 3 passes by
pooling weight alone. The demo faces still lose.

| Condition | production | phase 3 package |
|---|---|---|
| 1. Cavity p90 robustly better in ≥ 5 of 7, worse in none | **PASS**: 7 of 7 (+6.5 to +107°) | **PASS**: 6 of 7, demo 270° unresolved |
| 2. All-point p90 not robustly worse anywhere | **PASS**: better in 6, street +15° unresolved (+0.5°) | **PASS**: better in 5, demo 270° and street +15° unresolved |
| 3. Weak and taller not robustly worse (pooled medians) | **PASS**: weak 58.5 → 60.4° (coarse +1.3, fine −1.9: signs differ); taller unchanged from below | **PASS**: weak 56.2 → 54.8° (+5.4 / +1.4); taller unchanged |
| 4. Clean pooled median gains ≥ 5° | **PASS**: 128 → 23° (+105) | **PASS**: 129 → 23° (+106) |

- **Street +45°** is the clearest case so far. Cavity median 156 → 17°, reversed 75 → 6 %, cavity speed ratio
  0.43 → 0.57. All of its cavity is in the clean stratum. dtcc-sim runs along the wall in the wind's sense at
  91–99 % of clean points at every height. Reflected does so at 60–91 %; legacy at 2–12 %.
- **Street +15°** is mesh-stable (fine weak median 75.3 → 64.7°, coarse 75.3 → 64.1°).

### The condition 3 pass is a weighting effect

- **The weak pool is now 76 % street +15°.** It holds 3289 of 4333 fine-mesh points. The demo's 1044 weak
  points are unchanged, and on their own they are still robustly worse by the margins below: demo 225° −27°
  fine, demo 270° −11° fine on production.
- **Per case, the weak stratum is robustly worse in 2 of 4 cases.** Those are both real-city cases. It is
  better in street +15° (+10.6° fine) and in demo 292.5°, which has only 31 points.
- **Street +15°'s gain is not evidence for the reflection mechanism.** In dtcc-sim, its weak face sits in a
  cross-street vortex. The flow is toward the wall at 1.75–5 m (72–75 % of points) and away from it at
  10–14 m (70–94 %).
  - The along-face share is small, and where it exists it runs slightly more often *against* the wind's sense
    (17 %) than with it (6–12 %): the same sign as the demo faces.
  - After the solve, both QES fields are dominated by the along-face component. Legacy runs against the wind's
    sense at 51–64 % of points, reflected with it at 70–95 %.
  - Both models are 55–75° off. Reflected is about 11° less wrong. That comes from the shape of the angle
    distribution, not from matching dtcc-sim's direction.
- **Conclusion.** Under the declared rule, phase 2 passes. On the physics, the weak-face regime (≤ 22.5°) has no
  case in which reflection matches dtcc-sim's flow pattern. The faces that decide it either run against the
  wind's sense (demo) or are vortex-dominated (street +15°).

### Bearing on revision 3 (gated at 22.5°)

- **What the gate gives up.** On the development cases it would forfeit only street +15°'s 11°, which is not a
  mechanism gain, and demo 270° b5's 34 m face.
- **What it removes.** The 50–80° losses on demo 225° b2 and b10 and on demo 270° b5's 28 m face.
- **Condition 1.** Street +15°'s cavity is 94 % weak, so under the gate it would return to about legacy. That
  would leave 6 of 7 better on production and 5 of 7 on the package, still at or above the threshold. This is
  an estimate, not a run.
- **Scoring.** These development numbers cannot score revision 3; phase 3's held-out cases would.

## Provisional verdict, before phase 0d (superseded)

**Declared development verdict: FAIL, on both canyon settings, on condition 3 only.**

- The weak-obliquity stratum is robustly worse with `reflected_v1`: the pooled median goes from 30° to 47°
  on production, and from 31° to 46° on the phase 3 package.
- Conditions 1, 2 and 4 pass by wide margins.
- The verdict is **provisional**. Phase 0d has not run, so street +15° and +45° have one dtcc-sim mesh and are not
  in the verdict. The plan names street +15° as the decisive weak-obliquity case.

| Condition | production | phase 3 package |
|---|---|---|
| 1. Cavity p90 robustly better in ≥ 4 of 5, worse in none | **PASS**: 5 of 5 (+6.5 to +49°) | **PASS**: 4 of 5, demo 270° unresolved (−1.2° fine) |
| 2. All-point p90 not robustly worse anywhere | **PASS**: better in 5 of 5 (+2 to +17°) | **PASS**: better in 4, demo 270° unresolved |
| 3. Weak and taller strata not robustly worse by ≥ 2° (pooled medians) | **FAIL**: weak 30.0 → 47.5° (coarse −14, fine −18); taller 56 → 53° | **FAIL**: weak 30.8 → 46.1°; taller 55 → 55° |
| 4. Clean pooled median gains ≥ 5° | **PASS**: 116 → 26° (+91) | **PASS**: 119 → 25° (+93) |

- **Control, street 0°.** `reflected_v1` equals legacy exactly: max |difference| 0 m/s on both canyon settings,
  with identical flags.
- **Convergence.** Every solve converged, with the same iteration counts to within ±25.

### How the rules were applied

These interpretations were declared in the script's docstring before its first run:

- **Mask.** dtcc-sim's own calm mask, per mesh (≥ 0.5 m/s). Cavity points and strata come from the legacy
  flags of each canyon setting; the flags are identical under both `lee_cavity` settings.
- **Strata.** As in plan §4, with phase 0's 12 m wall distance.
- **Robust difference.** The same sign on both meshes, and |gain| ≥ 2° or 2 pp on the finer mesh. dtcc-sim's own
  mesh noise is reported but not used.
- **Pooling.** Case metrics pool the plane heights. Cross-case pools take each mesh-paired case's coarser and
  finer mesh separately.
- **Condition 4.** A fine-pool gain ≥ 5° with the same sign on the coarse pool.

## The size of the benefit

Fine mesh, production, all plane heights pooled. Each cell is legacy → reflected.

| Case | Cavity median | Cavity reversed | Cavity speed ratio | All-point median |
|---|---|---|---|---|
| demo 225° | 55 → 31° | 28 → 20 % | 0.40 → 0.44 | 5.9 → 5.7° |
| demo 270° | 53 → 48° | 26 → 27 % | 0.61 → 0.55 | 6.6 → 6.4° |
| demo 292.5° | 68 → 24° | 43 → 17 % | 0.54 → 0.53 | 6.1 → 5.9° |
| street +30° | 126 → 30° | 70 → 15 % | 0.64 → 0.89 | 17.7 → 15.6° |
| street −30° | 126 → 30° | 70 → 15 % | 0.64 → 0.88 | 17.6 → 15.6° |
| street +15° (m4.4) | 76 → 67° | 44 → 38 % | 0.62 → 0.71 | 14.6 → 14.9° |
| street +45° (m4.4) | 156 → 17° | 75 → 6 % | 0.43 → 0.57 | 11.8 → 9.5° |

- **The change survives the projection.** Phase 0 measured the initial field: clean median 78–90° (legacy)
  against 18–29° (reflected). After the solve it is 116° against 26°.
- **Wall shares** (wall.csv). In the clean stratum dtcc-sim runs along the wall in the wind's sense at 59–94 % of
  points: demo 225° and the ±30° streets, at 1.75–10 m. Reflected does so at 84–94 %, legacy at 5–10 %.
- **Speed is information only.** In the cavity it is unchanged or slightly closer to dtcc-sim; the overall
  ratio is unchanged.

## How the weak stratum fails

The fine pool has 1044 weak points: demo 225° 354, demo 270° 659 and demo 292.5° 31. The loss is concentrated on
a few faces, and at those faces dtcc-sim runs the legacy way.

Medians at 1.75 m and 5 m, production, fine mesh:

| Face | Points | dtcc-sim along with / against the wind's sense / toward the wall | Legacy | Reflected |
|---|---|---|---|---|
| demo 225° b2: 28.6 m face at 21.5°, H 20 m; its other lee face is 16 m at 68° | 108 | 0–7 / 69–80 / 7–16 % | 18–20° | 73–119° |
| demo 225° b10: a stepped footprint of alternating 22° and 68° segments, 10 m face | 54 | 0 / 100 / 0 % on 39 points, toward on 15 | 15–43° | 28–34° |
| demo 270° b5: 27.9 m face at 21°, the second of two parallel weak faces | 145 | 0 / 32 / 68 % | 22–24° | 98–99° |
| demo 270° b5: 34.3 m face at 21° | 163 | 24–30 / 18–25 / 44–57 % | 60–72° | 31–34° |
| demo 270° b4, b6, b7: 47–57 m faces at 15–20° | 154 | with or toward | 11–27° | 9–29° (tie) |
| street +15°: 120 m face at 15° (one mesh) | 1865 | 6–10 / 18 / 71–76 % | 58–61° | 52–55° |

What this shows:

- **The phase 0 tie has split.** Before the solve the weak stratum was a tie (50–57° against 53–60°). After it,
  some faces go clearly to legacy and others to reflected. The pooled stratum is decided by which faces the demo
  happens to contain.
- **The losses are on faces where the flow is not reflection-like.** At demo 225° b2 and b10, and on one face of
  demo 270° b5, dtcc-sim runs *against* the wind's along-face sense: legacy's −U has the right sense there.
- **The pattern fits a transition, not a defect.**
  - At 0° the near-face lee flow spreads both ways from the wake axis.
  - At 45° it runs one way along the whole face, which is where reflection is right.
  - At ≤ 22° the face is still in the first regime, so part of it runs against the wind's sense.
  - Which part depends on where the wake axis meets the face, and neither model represents that.
  - This is an interpretation, not a tested mechanism.
- **On the long, unobstructed weak face** (street +15°), both models are about 55° off, and dtcc-sim is mostly
  *toward* the wall. Reflected is 5–6° better there.

### Other harm, below the declared conditions

- **Taller-neighbour stratum, demo 225°:** 65 → 87° (b-complex beside the 23–25 m towers). It is better at
  demo 270° (60 → 48°) and demo 292.5° (46 → 20°). Pooled, it is not robustly worse.
- **Clean stratum, demo 270° at 1.75 m:** 40 → 55° (production), 42 → 64° (package). At this height dtcc-sim runs
  toward the wall at 57 % of points. At 5 m and 10 m, reflected is better.
- **The phase 3 package at demo 270°:** cavity and all-point p90 are unresolved, not better.

## What phase 0d would change (written before it ran; confirmed above)

Street +15° has 3263 weak points on its one mesh, three times the current pool. Once it is mesh-paired it
joins the pool, and its 5–6° gain is likely to outweigh the demo loss and turn condition 3 into a pass.

That would be a pass by pooling weight. The demo faces above would still lose by 50–80°. The declared rule
allows it, but this file records that the loss is real and where it is.

## Decision for the user

The plan requires every condition to hold. It does not say what follows a condition 3 failure; it says only
that condition 4 stops the plan. Options:

1. **Wait for phase 0d and apply the rule as declared.** The verdict is then likely to pass on pooling, with the
   demo loss recorded. Phase 3 (held-out) then decides.
2. **Stop.** Keep `reflected_v1` opt-in, and record the strong clean-stratum gain and the weak-face loss.
3. **Revision 3, gated at the declared stratum boundary.** Keep legacy on lee faces at ≤ 22.5° and reflect only
   above it.
   - The boundary was declared in revision 2 as a reporting stratum, before phase 2. It was not chosen on these
     numbers.
   - It gives up the reflected gain on demo 270° b5's 34 m face and on street +15°.
   - Development scores would be re-run on the same cases and could no longer count as evidence. Phase 3's
     held-out cases would be the real test.
   - You chose an ungated model after phase 0, so this is your decision.

Recommendation: **option 3**, scored first on the held-out cases.

- The gain where the model applies is large and consistent: the clean median gains about 90°, and the cavity
  reversed share falls from 70 % to 15 % on the ±30° streets.
- The failure is confined to the weak-face regime, which the plan already separated before phase 2.
- Option 1 would pass a model that is wrong by 50–80° on identifiable faces.

**User decision (2026-12-21):** wait for phase 0d. Then re-run this script with street +15° and +45°
mesh-paired, and reconsider revision 3 (gated at 22.5°), which the user considers the most likely final
solution. Phase 3 waits for that decision.

**Re-scored after phase 0d (2026-12-21):** declared verdict PASS, with condition 3 passing by pooling weight
(see the top of this file). Revision 3 is put back to the user. Phase 3 has not started.

## Phase R2 (plan rev 3): development consistency check of `reflected_gated_v1` (2026-12-21)

- **Build.** 2202441.
- **Script.** `dtcc-sim-comparison/oblique_cavity_r2.py`. Its expectations were declared in its docstring
  before its first run.
- **Output.** `dtcc-sim-comparison/output/oblique-cavity/r2/`: checks.txt, gains.csv, scores.csv, pooled.csv.
- **Not evidence.** The gate was chosen on these cases. The boundary and the tolerance are not changed on
  these numbers.

### Declared expectations

| Expectation | Result |
|---|---|
| E3. Street 0° control: gated equals legacy exactly | **holds**, on both canyon settings: max difference 0, flags equal |
| E4. The 0.01° tolerance moves no development point | **holds**: 0 points in every case; gated flags equal legacy everywhere |
| E1. Weak stratum: gated not robustly different from legacy, per case, in any of the six metrics | **holds in 3 of 4 cases** on each setting. Demo 225° is −1.6°, demo 270° +0.2°, street +15° +0.2° (fine median). **Fails at demo 292.5°** (31 points): gated is *better* than legacy by 9° median and 9° p90, on both settings |
| E2. Clean stratum: gated not robustly different from `reflected_v1`, per case | **holds in 6 of 7 cases** on each setting. Medians are within ±1.1° everywhere; the streets are identical. **Fails on p90** at demo 292.5° (production, +5.9° better) and at demo 225° (package, +3.6° better) |

**Diagnosis of the E1 and E2 failures.** The cause is projection coupling, not the gate's selection.
- R1 showed the demo 292.5° weak points sit in cells written as legacy: 50 of 60, none reflected.
- After the solve, the reflected neighbouring faces (at 43–46°) pull the flow at building 3's 13° face toward
  dtcc-sim: 26° → 16°.
- The clean p90 differences are the same coupling seen from the other side.
- Both failures go in gated's favour, and both are small populations or tails. Even so, they are failures of
  the declared expectation. They show that the gate is local only to within such coupling.

### The taller-neighbour stratum: gated is worse than both settings

This is information, not a declared expectation. Fine-mesh pooled medians:

| | legacy | `reflected_v1` | `reflected_gated_v1` |
|---|---|---|---|
| production | 56.1° | 52.6° | **64.3°** (coarse −3.4°, fine −8.2° against legacy: robustly worse) |
| phase 3 package | 55.0° | 54.7° | **65.5°** (−5.2°, −10.5°) |

Per case (production, gated against legacy, coarse/fine):
- demo 225°: −6.6/−17.8;
- demo 270°: −20.5/−17.8;
- demo 292.5°: +30.4/+26.1.

At demo 270°, gated is 29° worse than `reflected_v1`.

**Diagnosis.** This is the gate's selection, not coupling. Each point's gated error equals the error of the
setting its cell was written with. Fine mesh, production, median error:

| Points (nearest face) | Face angle | Gated cell | legacy | reflected | gated |
|---|---|---|---|---|---|
| demo 270°, b17 and b19 (7.5 m, beside taller buildings) | 20.9° | legacy | 87°, 116° | **28°, 26°** | 86°, 118° |
| demo 225°, the same b17 and b19 | 24.1° | reflected | **41°, 23°** | 91°, 73° | 91°, 73° |
| demo 225°, b9 | 21.5° | legacy | 90° | **37°** | 93° |
| demo 225°, b10 | 21.8° | legacy | **60°** | 103° | 58° |
| demo 270°, b10 and b12 | 23.3–23.5° | reflected | **67°, 60°** | 92°, 111° | 91°, 112° |

- **What the table shows.** Near a much taller building, face angle does not predict which direction is
  right. The same two small buildings want reflection at 20.9° and the reversed wind at 24.1°. That is phase
  0's finding, and §7's: the flow there follows the taller neighbour's pressure field.
- **Why the gate decides at random here.** The development faces in this stratum cluster at 21–24°, right at
  the boundary.
- **The outcome.** On these cases the gate picked the losing setting more often than either fixed setting
  does. As a result, phase 2's condition 3 **fails** for gated against legacy on the taller stratum (below),
  where it had passed for `reflected_v1`.

### Phase 2's four conditions for gated against legacy (information)

| Condition | production | phase 3 package |
|---|---|---|
| 1. Cavity p90 better in ≥ 5 of 7 | PASS, 6 of 7; street +15° unresolved, since its cavity is 94 % weak | PASS, 5 of 7; demo 270° and street +15° unresolved |
| 2. All-point p90 not robustly worse | PASS | PASS |
| 3. Weak and taller not robustly worse | **FAIL**: weak 58.5° → 58.5° (no change), taller 56° → 64° | **FAIL**: weak 56.2° → 56.8°, taller 55° → 66° |
| 4. Clean median gains ≥ 5° | PASS, 128° → 23° | PASS, 129° → 23° |

### What this means

- **The gate does what it was declared to do on the weak stratum.** The 50–80° losses at demo 225° b2/b10 and
  demo 270° b5 are gone, and the clean gain is kept in full.
- **It moves the risk into the taller-neighbour stratum.** There, the faces sit near the boundary and the
  angle carries no information.
- **Phase 3's per-case taller no-harm condition** (≥ 100 points, against legacy) is now the most likely way
  for the gated candidate to fail on the held-out cases. That condition was declared in rev 3 before R2 ran.
- **Phase 3 is unchanged.** It runs as declared.
