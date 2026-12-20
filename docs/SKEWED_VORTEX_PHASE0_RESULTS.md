# Skewed vortex plan, phase 0: dtcc-sim direction reference results

**Date: 2026-12-18.** These are the results of phase 0 of the [skewed vortex plan](SKEWED_VORTEX_PLAN.md) (revision 2). They score eight QES street-canyon variants against twelve new dtcc-sim runs. Direction is the primary measure and speed is information only, as the plan specifies. Raw outputs are in `dtcc-sim-comparison/output/reference/`: `summary.md`, `reference-checks.csv`, `scores.csv`, `verdicts.csv`, `profiles.csv` and `reversal.csv`.

## Summary

1. **dtcc-sim can be used as a direction reference** in every region tested. Its directions change by at most 1.2° (median) between the 6.25 and 4.4 m street meshes, and by at most 4.9° between the 12.5 and 6.25 m demo meshes. The mirrored ±30° streets agree within 1.1°.
2. **The signed tangent is the dominant correction.** It is robustly better in 296 region–height–metric cells and robustly worse in 7, all of them under 3 pp. At pedestrian height, the median direction error in the street core falls from 129° to 8°. In the demo-270 gaps it falls from 61° to 12°. The original tangent points the along-street flow the wrong way in every case where the canyon is applied, for both signs of obliquity.
3. **Without the tangent fix, the closed-loop circulation moves QES directions further from dtcc-sim.** With the original tangent, `closed_loop_v1` (skew 1×) is worse than production in every canyon case: at 1.75 m, demo-270 gaps go from 61° to 72° and the street core from 129° to 137°. Phase 1 as planned would integrate this combination alone.
4. **The circulation has the right shape.** With the signed tangent it fixes the upper canyon, where the legacy vortex keeps return flow up to the roof. At 10 m in the demo gaps the error drops from 42° to 9°, and at 14 m in the street core it drops by 33°. Near the ground the result is mixed: better in the street core and demo gap 3, worse in demo gaps 1–2 and at the downstream street end.
5. **QES applies no canyon at larger obliquities.** The canyon search only reaches as far as the upwind building's wake length, Lr, measured along the wind. At street +45° and in the demo gaps at 225° and 292.5°, QES therefore uses no canyon model. dtcc-sim still shows return flow near the ground and along-street flow there, and QES errs by 21–32° (median).

## 1. Reference quality

All twelve runs converged (Newton reason 3, 6–12 iterations). Nine needed the retry with `ksp_max_it` = 2000. The fine street mesh is 4.4 m (6.25/√2) instead of 3.125 m. At 3.125 m the street mesh has 2.28 M cells, and dtcc-sim's serial ILU(2) preconditioner exhausted 32-bit PETSc indices after using 20 GB. The change was made before any fine street result existed. A √2 step is a weaker mesh check than a 2× step.

| Check | Result | Threshold |
|---|---|---|
| Street ±30°, 6.25 vs 4.4 m, median direction change | 0.3–1.2° in every region and height | ≤ 15° |
| Demo 225/270/292.5°, 12.5 vs 6.25 m, gaps | 2.4–4.9° | ≤ 15° |
| Along-street sign agreement between meshes | 99–100 % | ≥ 85 % |
| Mirrored −30° against +30° | 0.2–1.1° | ≤ 15° |

Caveat: in a 20 m gap, 6.25 and 4.4 m give only 3–5 cells across. Agreement between the two meshes shows the field is stable, not that it is accurate. A robust difference requires only a small margin, because dtcc-sim's own mesh change is often near zero. The cell counts below therefore include negligible differences, and the effect sizes matter more. Plan revision 3 adds a minimum effect of 2° or 2 pp to the robust test. Rescored with it:

- signed against original tangent: 264 better, 1 worse (296 / 7 without the floor);
- signed + closed loop against signed + legacy: 80 better, 53 worse (114 / 119 without);
- original + closed loop against production: 47 better, 151 worse.

`analyse` now applies the floor by default.

### What dtcc-sim shows

- **Return flow near the ground at every angle.** At the centre of the street core, the cross-street flow is −0.75 to −1.0 m/s near the ground for 0–45°.
- **Reversal height.** The cross-street flow reverses at 10–11 m (0.62–0.69 H). The value is the same at 6.25 and 4.4 m.
- **Along-street sign.** In the canyon, the along-street flow has the sign of the wind's along-street component at every height and every angle. In the demo gaps, 94–100 % of points agree, at 225°, 270° and 292.5°, on both meshes.
- **Along-street speed** in the street (information only). It is roughly constant with height inside the canyon and close to the free-stream along-street component. At +30° it is 2.1 m/s at 1 m and 2.4 m/s at roof height. There is no attenuation inside the canyon.

## 2. Median direction error (degrees, finest dtcc-sim mesh)

Streets ±15° and 0° have a single mesh, so their verdicts are unresolved by construction. "Up" and "down" are the street ends where the along-street flow enters and leaves.

### 1.75 m

| Case, region | Production (original, legacy) | Original + closed loop | Signed, off | Signed, legacy | **Signed + closed loop** | Signed + loop50 |
|---|---:|---:|---:|---:|---:|---:|
| demo-270 gaps | 61 | 72 | 45 | 12 | **11** | 8 |
| demo-270 gap 1 / 2 / 3 | 38 / 46 / 68 | 61 / 58 / 78 | 46 / 58 / 38 | 28 / 8 / 12 | **36 / 16 / 7** | 35 / 5 / 8 |
| street +30 core | 129 | 137 | 20 | 8 | **3** | 12 |
| street +30 up / down end | 25 / 101 | 26 / 110 | 8 / 39 | 7 / 12 | **7 / 22** | 8 / 15 |
| street −30 core | 129 | 137 | 20 | 8 | **3** | 13 |
| street +15 core | 97 | 106 | 33 | 17 | **10** | 18 |
| demo-225 / demo-292.5 gaps | 29 / 21 | same | same | same | same | same |
| street +45 core / down end | 6 / 49 | same | same | same | same | same |

### 10 m

| Case, region | Production | Original + closed loop | Signed, off | Signed, legacy | **Signed + closed loop** |
|---|---:|---:|---:|---:|---:|
| demo-270 gaps | 120 | 171 | 8 | 42 | **9** |
| street +30 core | 159 | 177 | 8 | 9 | **11** |
| street +15 core | 143 | 171 | 10 | 23 | **16** |

## 3. Decision rules (predeclared 2026-12-17)

| Rule | Outcome |
|---|---|
| **Signed tangent:** robust gain in along-street sign and median direction in the gaps of demo-225 and demo-270, and in the street ±30° core and ends, with no robust loss | **Met** for demo-270 (every gap and height) and for the street ±30° core and both ends (every height). **Not testable** for demo-225: QES applies no canyon in those gaps, so all variants are identical there (largest difference 0.4 pp). The mirrored street −30° tests the opposite along-street sign and passes. |
| **Circulation:** at 1.75 and 5 m, skew 1× robustly improves cross-street sign agreement over Off with the same tangent; no robust loss of w sign agreement at the street ends | **Met** wherever the canyon is applied: +2 to +99 pp with either tangent. No w loss at the ends: with the signed tangent all 16 end cells are robustly better; with the original, 12 are better and 4 unresolved. |
| **Profile shape:** reversal height in the street core | dtcc-sim 0.62–0.69 H (10–11 m, mesh-stable for ±30°). Skew 1× 0.53–0.56 H, loop50 0.47 H, legacy none (return flow up to the roof). Skew is closest but about 2 m too low. |

The signed-tangent rule's demo-225 clause cannot be met as written. The plan named demo-225 to test a reversed along-street sign. The street −30°/+30° pair tests the same thing, in a case where the canyon is applied, and passes. **On 2026-12-18 you accepted that substitution.** [Plan revision 3](SKEWED_VORTEX_PLAN.md) applies these results.

## 4. Findings in detail

### 4.1 The tangent

- **Original:** −1.7 to −2.5 m/s along the street at +30°, opposite to dtcc-sim's +2.0 to +2.65 m/s. The sign is wrong at both +30° and −30°, as the source analysis predicted (`abs()` of a quantity that is always −|sin θ|).
- **Signed:** +2.0 to +2.8 m/s, within about 10 % of dtcc-sim inside the canyon (information only).
- The 7 robust losses against the original are all under 3 pp.

### 4.2 The circulation, given the signed tangent (pairs added after the results)

`signed_skew25-1x` against `signed_100` gives 114 robust gains and 119 robust losses, but most are under 1 pp. Effects of at least 2° or 2 pp:

- **Gains.** Upper canyon: demo gaps 2–3 at 10 m improve by 32–44°, and the street core at 14 m by 33°, with cross-street agreement up 30–100 pp. The street core at 1.75 m improves by 5°, and w agreement near the ground rises 10–20 pp.
- **Losses near the ground in demo gaps 1–2** at 1.75–5 m: median worse by 6–10°, p90 by 30–37°, and 6 pp more reversed points. At 1.75 m its return flow is 20–40 % weaker than dtcc-sim's in all three gaps: −0.68 to −0.85 m/s against −1.05 to −1.23. The legacy vortex gives −1.23 to −1.69: right in gap 1 and 30–60 % too strong in gaps 2–3.
- **Losses at the downstream street end** at 1.75–5 m: 7–10° worse. Every QES variant has forward cross-street flow there (+1.0 to +1.4 m/s), where dtcc-sim has a weak return (−0.2). The 1× virtual wall closes the loop before the street end. dtcc-sim keeps it to the end.
- **Losses at 10 m in the street core:** cross-street agreement is 100 pp worse, because the loop reverses at 8.5 m and dtcc-sim at 10.7 m.

Loop50 is not better than skew: 38 gains against 53 losses. Its near-ground return is closer to dtcc-sim, but it reverses lower (0.47 H) and loses at 10 m.

### 4.3 The canyon detection limit

The canyon decision trace of `PolyBuilding::streetCanyon` for the reference street:

| Angle | Lr (search length along the wind) | Distance to the facing wall along the wind (20 m / cos θ) | Canyon applied |
|---|---:|---:|---|
| 30° | 23.7 m | 23.1 m | yes, with a 2.5 % margin |
| 45° | 14.8 m | 28.3 m | no: no facing wall is found |

Lr comes from the wake model (`PolygonWake.cpp:87`). It falls with obliquity for long blocks, while the distance along the wind grows as W/cos θ. Detection therefore switches off abruptly, just above 30° for this street. In the demo, at 225° and 292.5°, the three gaps get no canyon, and the canyon covers 6–7 k cells against 63 k at 270°.

Where the canyon is not applied, dtcc-sim still shows canyon flow. QES has these errors:

- along-street speed 0.3–0.6 of dtcc-sim's (information only);
- along-street sign agreement 64–82 %;
- near-ground return flow mostly missing: −0.04 to −0.42 m/s against −0.6 to −1.16;
- median direction error 21–32° at pedestrian height in the demo gaps, and 49° at the downstream end of street +45°.

The same gaps get a canyon at 270° and none at 225°. That is a discontinuity between adjacent comfort-map directions.

### 4.4 Along-street speed (information only)

This is relevant to phase 3, step 3. With the signed tangent, the QES/dtcc-sim ratio of the along-street component near the ground is:

- 1.05 in the street core;
- 0.8–1.3 in the demo-270 gaps;
- 1.4–1.5 at 10 m in the demo gaps.

dtcc-sim shows no in-canyon deceleration of the along-street flow at pedestrian height. It does not support the hypothesis that an along-street jet that is too strong explains the Case D 45° loss. It cannot rule it out either, since speed is not trusted.

## 5. Recommended next steps for dtcc-qes

1. **Revise the plan (revision 3) so that the tangent and the circulation travel together.**
   - Make the signed tangent a co-candidate, not a research flag: it passes phase 0 wherever it can be tested.
   - Integrate `along_street_projection = legacy | signed` in phase 1 next to `canyon_vortex`.
   - Gate **signed + closed_loop_v1** as the package in phase 2. Keep signed + legacy and original + closed_loop_v1 as controls.
   - Don't let the circulation alone become a default. It agreed better with AIJ, but here it moves directions further from dtcc-sim in every canyon case.
   - This needs your decision on the demo-225 clause (section 3).
2. **Explain the Case D 45° loss with the signed tangent before the package gate.** Check probe by probe whether those canyons are detected at all, since section 4.3 shows detection is marginal at that obliquity. Then check whether the loss sits where the canyon switches on and off. Drop the in-canyon attenuation (phase 3, step 3) unless the probes call for it: dtcc-sim gives no support for it near the ground.
3. **Make canyon detection independent of the wake length (new track).**
   - First, measure canyon coverage per gap for the demo's 16 directions. This needs only QES runs and takes minutes.
   - Then search for the facing wall up to a geometric limit measured perpendicular to the face, using an H/W regime bound declared from the literature (skimming or wake-interference flow, Oke 1988), not Lr along the wind.
   - Development data: street +45° and the demo gaps at 225° and 292.5°.
   - Before scoring, add held-out dtcc-sim cases at directions not yet used, such as 247.5° and 202.5° on the demo and +37.5° on the street.
   - The change affects many cells, so it also needs the AIJ gates.
4. **Do not tune the vortex to dtcc-sim.** Record the reversal height (0.55 H against 0.62–0.69 H) and the return strength (20–40 % weak in the demo gaps). Act on them only if a literature value or the AIJ probes agree. dtcc-sim resolves the canyon with 3–5 cells, so its speeds and its exact reversal height are not targets. The downstream end, where every variant misses the weak return, is a candidate for later review of the 1× end closure. It is not a blocker.
5. **Analysis tool.** Before the next use, declare a minimum effect (for example 2° or 2 pp) for a robust verdict, so that the counts stop including negligible differences. The three signed-baseline pairs in `reference_check.py` are marked as added after the results.
6. **Optional, a stronger reference.** A 3.125 m street mesh needs MPI (the ILU blocks are split per rank) or a 64-bit-index PETSc. It would strengthen the reversal-height comparison, but it isn't needed for the direction verdicts above.

## Reproduce

```bash
# dtcc-sim machine, in qes-compare/
python run_reference.py --keep-going
# here, after copying reference/ to dtcc-sim-comparison/output/reference/
.venv/bin/python dtcc-sim-comparison/reference_check.py qes      # under an hour
.venv/bin/python dtcc-sim-comparison/reference_check.py analyse --minimum-effect 0   # as scored here
```
