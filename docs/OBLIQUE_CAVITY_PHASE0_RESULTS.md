# Oblique lee cavity: phase 0 results

2026-12-21. Plan: [OBLIQUE_CAVITY_PLAN.md](../OBLIQUE_CAVITY_PLAN.md), phase 0. Build: `feature/canyon-package` at 8ce7050, default model, production canyon settings. Nothing in `src/` changed.

Scripts:
- `dtcc-sim-comparison/oblique_cavity_check.py` (0b);
- `dtcc-sim-comparison/oblique_cavity_coverage.py` (0c).

Output: `dtcc-sim-comparison/output/oblique-cavity/`.

## Verdict (re-evaluated 2026-12-21: see "Re-evaluation" below)

**The declared count fails, but how it fails does not count against `reflected_v1`.**

- **The declared rule fails:** 4 cases counted, where 5 of 7 are required. Demo 270° reads 59 %, and street +15° and +45° have one dtcc-sim mesh only.
- **The reflected direction is closer to dtcc-sim than the legacy reversed direction** at 72–100 % of stable points, in every case and at every height, except demo 270° at 1.75 m and 5 m (49 % and 60 %).
- **Demo 270°'s failure has two identifiable causes. Neither is a place where the legacy cavity is right:**
  1. About half its points sit beside a building more than 1.5 times taller. There the along-face flow is set by that neighbour, and **both** directions are poor.
  2. Most of the rest are behind faces at about 21° to the wind. There, the legacy and reflected directions are about equally good.
- **Where neither cause applies (about 80 % of all stable points),** the along-face flow runs with the wind at 91–94 % of points. The reflected direction has a median error of 18–29°, against 78–90° for legacy.
- **`layered_v1` is dropped.** The literature does not support it. In dtcc-sim, the reflected direction is also better than legacy at 1.75 m.
- **The earlier statement "ungated `reflected_v1` should not be built … wrong behind compact buildings" is withdrawn.** The compact-plan concern rested on an inferred [M] cube topology, not on data. In dtcc-sim, short lee faces (L/H < 2) with no taller neighbour still favour the reflected direction (median error 41–48° against 85–108°).

**Recommendation:** revise the plan (revision 2, declared before any further run) to take ungated `reflected_v1` to phases 1–2. Phase 2's scores *after the projection* decide; held-out cases confirm. This departs from the declared phase 0 rule, so it is the user's decision.

*Superseded first reading:* the reflected cavity was "right at strong obliquity and wrong at weak obliquity". The re-evaluation shows that weak obliquity is a tie rather than a loss, and that most of the failing points are explained by taller neighbours instead.

## 0b. dtcc-sim mechanism check

**Points** (per the plan, clarified before the run):
- QES cavity points (flag 4) within 12 m of a wall;
- the nearest wall taken from the footprint polygons, using buildings taller than the plane only, with corner points excluded;
- a lee face (n·d > 0) turned more than 10° from the wind;
- dtcc-sim stable at the point: both of its two finest meshes moving, within 15° of each other, and |v·t| ≥ 0.25 m/s with the same sign.

"Same sense" means the along-wall component runs in the wind's own along-face direction (t is oriented so that d·t > 0).

### Per case

At 5 m, along-wall points only. Meshes are dtcc-sim's two finest.

| Case | Meshes | Median face angle | Stable points | Toward wall | Along wall (n) | **Same sense** | QES same sense |
|---|---|---|---|---|---|---|---|
| demo 225° | 6.25 / 12.5 m | 25° | 655 | 9 % | 89 % (585) | **79 %** | 8 % |
| demo 270° | 6.25 / 12.5 m | 21° | 368 | 22 % | 76 % (279) | **59 %** | 32 % |
| demo 292.5° | 6.25 / 12.5 m | 43° | 686 | 3 % | 96 % (657) | **87 %** | 32 % |
| street +30° | 4.4 / 6.25 m | 30° | 900 | 12 % | 88 % (790) | **94 %** | 3 % |
| street −30° | 4.4 / 6.25 m | 30° | 906 | 11 % | 88 % (800) | **94 %** | 4 % |
| street +15° | 6.25 m only | 15° | (not eligible) | 65 %* | (245)* | **36 %*** | – |
| street +45° | 6.25 m only | 45° | (not eligible) | 1 %* | (1824)* | **97 %*** | – |
| street 0° | – | – | no oblique lee face | – | – | – | – |

\* finest mesh only, without the stability check. Information, not counted.

QES (production, legacy cavity) mostly runs in the opposite sense (3–32 %), as the reversed cavity predicts.

**Height** (`layered_v1` condition), same-sense share at 1.75 m against 5 m:

| | demo 225° | demo 270° | demo 292.5° | street +30° | street −30° |
|---|---|---|---|---|---|
| 1.75 m | 66 % | 47 % | 80 % | 90 % | 91 % |
| 5 m | 79 % | 59 % | 87 % | 94 % | 94 % |
| 10 m | 97 % | 87 % | 94 % | 97 % | 98 % |

The toward-wall share falls with height in every case: at 1.75 / 5 / 10 m it is 10–38 % / 3–22 % / 0–2 %.

### By face angle

Stable points of all eligible cases pooled. Each cell is the same-sense share of along-wall points, with n.

| Face angle | 20–25° | 25–30° | 30–35° | 35–40° | 40–50° | 60–80° |
|---|---|---|---|---|---|---|
| 1.75 m | 35 % (459) | 93 % (1265) | 94 % (90) | 98 % (169) | 74 % (462) | 56 % (176) |
| 5 m | 46 % (407) | 95 % (1787) | 96 % (95) | 99 % (194) | 82 % (454) | 80 % (133) |
| 10 m | 76 % (118) | 98 % (1767) | 99 % (87) | 100 % (169) | 91 % (314) | 100 % (123) |

At 5 m, per case:
- the 20–25° faces read 45 % (demo 225°) and 48 % (demo 270°);
- the 25–40° faces read 95–99 % in every case that has them.

**Caveat on the transition.** The 20–25° faces come from the demo alone, and most of the 25–30° faces from the street cases. The transition angle is therefore partly confounded with geometry, and it is **not** a constant to take from these data (dtcc-sim is not a tuning target). An obliquity threshold would need a published source (0a).

**Wall distance** (5 m, all eligible cases): same sense 68 % within 2 m, 83 % at 2–4 m, 91 % at 4–8 m, 93 % at 8–12 m.

## 0c. Coverage

**dtcc-sim development cases:**
- Every demo and ±30°/45° street cavity is mostly behind oblique faces: 74–99 % of flag-4 points within 12 m of a wall.
- Street 0° has none, so the change is zero there by construction.

**AIJ** (2 m, default model; zone flags only, solved for one iteration). Probe-directions in a cavity behind a face turned more than 10° from the wind, using a grid estimate of the nearest wall:

| | Probe-directions | Cavity | Behind an oblique face |
|---|---|---|---|
| D 0° | 78 | 28 | 0 (16 behind a perpendicular face) |
| D 22.5° | 78 | 32 | 23 |
| D 45° | 78 | 24 | 18 |
| E before (16 directions) | 1280 | 102 | 59 (4.6 %) |
| E after (16 directions) | 1280 | 151 | 77 (6.0 %) |

The change can touch at most 18 % of D's probe-directions and 5–6 % of E's. It cannot move D at 0° or the 0° split-fibre direction (a built-in control), nor A and B, whose single buildings at 0° have perpendicular lee faces. Held-out C has not been counted.

## 0a. Literature

Tags: **[V]** full text or figure read; **[A]** abstract or secondary citation only.

**Read in full:**
- Nelson et al., "Improvements to a fast-response urban wind model" (QUIC-URB), which reproduces Snyder's (2005) wind-tunnel vectors;
- Wang & Lam (2021, *Atmosphere* 12, 1579).

**Not accessible:** Hoxey/Short/Richards (2002) beyond the abstract; Castro & Robins (1977); Becker, Lienhart & Durst (2002); Martinuzzi & Tropea (1993); Snyder (2005) itself; Duong et al. (2024, JFM DNS of a 45° cube) beyond the abstract.

**Citation correction.** The plan cites Becker et al. as *Exp. Fluids* 33. The paper with that title is *JWEIA* 90, 265–279 (2002).

| Source | What it shows | Bearing on the plan |
|---|---|---|
| Snyder (2005), in Nelson et al., Figs 2–3 [V] | Block about 4H × 1H, wind at 45° to the wide face, z ≈ 0.1H. Along most of the wide lee face, flow runs **along the face toward the trailing corner**, close to the reflected wind. The shear layer from the leading end reattaches on the lee face, "splitting the cavity in two". There is a small reversed bubble near the leading end, and reversed flow behind the trailing corner. | Supports `reflected_v1` on **long lee faces at 45°**, **near the ground**. |
| Nelson et al. [V] | QUIC's cavity "does not reattach on the downwind face … a new algorithm that allows the cavity to be split will need to be developed". The Fackrell length was derived for perpendicular flow only. | The split cavity is a known, unsolved gap in this model family. |
| Cube at 45° (Duong et al. 2024 abstract [A]; topology inferred, not read) | Reversed ground-level flow toward the body. For a compact plan, the wake is likely one bubble behind the rear corner, with flow spreading **outward** along both lee faces: the opposite of reflected. | Reflection is **not** supported on compact blocks. |
| Wang & Lam (2021) [V] | Elongated low-rise block at 0–67.5°, speed contours only. The near-wake effect is "almost the same for 22.5° and 45°", and lateral deflection is mainly at 45° and above. | No near-face direction data. No threshold. |
| Castro & Robins (1977); Snyder & Lawson (1994) [A, secondhand] | Conflict: at 45° the bubble is smaller with the same reattachment point, or reattachment is about 15 % longer. | Strength and extent: §6 of the plan, not here. |
| CEDVAL (Hamburg) [V] | No single-building oblique case is published. | No independent direction test available. |

**What the literature supports:**
- **(a) Along-face lee flow in the wind's sense:** for **wide or elongated** buildings at 45°, along most of the long lee face, with one dataset at one height. It is not supported, and likely wrong, on compact plans. No data cover 22.5–30°.
- **(b) A reversed near-ground layer under along-face flow** (`layered_v1`): **not supported**. Snyder's near-ground (0.1H) vectors on the wide lee face run along the face, not reversed. Reversal is confined *in plan* to the trailing-corner bubble, not to a layer near the ground.
- **No source gives a numerical threshold**, either for face angle or for face aspect ratio.

### Mechanism check suggested by the literature (post hoc, information only)

The stable points of 0b were reassigned by the nearest lee face's length over its building's height (L/H), and by position along the face (0 at the leading end, 1 at the trailing end). These categories were chosen after reading the literature, not declared in advance; they do not change the verdict.

| Same sense (along-wall points) | L/H < 1 | 1–2 | 2–4 | > 4 |
|---|---|---|---|---|
| 1.75 m | 42 % (184) | 48 % (245) | 78 % (1015) | 89 % (1206) |
| 5 m | 57 % (170) | 56 % (210) | 86 % (1081) | 94 % (1650) |
| 10 m | 87 % (103) | 94 % (124) | 96 % (847) | 97 % (1552) |

- **Position along the face, at 5 m:** the leading quarter reads 75 % (412); the rest 86–89 %.
- **Pooled, the pattern matches the literature.** Long lee faces carry the wind-sense along-face flow, short faces do not, and the leading end is weaker (Snyder's small bubble).
- **Per case the pattern is noisy.** Demo 270°'s 2–4 bin reads 52 %, and demo 225°'s > 4 bin reads 0 % (n = 23).
- **Face angle and face length are confounded.** The street cases are all L/H > 4 at 30°, and the demo's 20–25° faces are mostly short.

## Re-evaluation: which cases fail, and how

Scripts:
- `oblique_cavity_failures.py`: per-point table and maps;
- `oblique_cavity_faces.py`: per-face table;
- `oblique_cavity_writer.py`: cavity writer from the native wake trace;
- `oblique_cavity_split.py`;
- `oblique_cavity_neighbours.py`.

Output: `output/oblique-cavity/{failure-points*.csv, faces.csv, figures/}`.

The pass/fail count only asks whether the along-face *sign* agrees. The candidate's question is narrower: is the reflected vector, −(d·n)n + (d·t)t, closer to dtcc-sim than the legacy vector −d? Both are scored against dtcc-sim's direction at every stable point. The categories below (cavity writer, taller neighbour, face angle, face length) were chosen **after** seeing the failures. They explain the result; they are not declared rules.

### Legacy against reflected, per case

Median direction error, with the share of points where reflected is closer:

| Case | 1.75 m | 5 m | 10 m |
|---|---|---|---|
| demo 225° | 78° / **37°** (72 %) | 89° / **38°** (81 %) | 121° / **61°** (95 %) |
| demo 270° | **52°** / 67° (49 %) | 83° / **78°** (60 %) | 156° / **100°** (85 %) |
| demo 292.5° | 95° / **26°** (79 %) | 110° / **32°** (85 %) | 134° / **54°** (91 %) |
| street ±30° | 76° / **17°** (91–92 %) | 89° / **29°** (94 %) | 139° / **79°** (97–98 %) |
| street +15°* | 40° / **21°** (58 %) | 46° / **28°** (57 %) | 155° / **125°** (75 %) |
| street +45°* | 118° / **29°** (95 %) | 121° / **32°** (97 %) | 134° / **44°** (99 %) |

\* finest mesh only, information.

At 10–14 m both directions are poor. There, dtcc-sim has little or no reversed flow at all inside QES's cavity: that is the cavity extent and strength problem of plan §6, not a direction question.

### Where demo 270° fails

Maps: `figures/oblique-demo-270-5.png`, `figures/zoom-failures.png`. The faces at 5 m that read against the wind are b12 s1 and b9 s3 (0 % same sense), b5 s2 (0 %, 63 % toward the wall) and b5 s1 (39 %).

- **Not misattribution.** The native wake trace confirms that the face's own building wrote 83–86 % of the demo cavity points and 100 % of the street points. Demo 270° restricted to own-building points still reads 60 %.
- **b12 s1 and b9 s3: flow set by a taller neighbour.**
  - At 270° and at 292.5°, dtcc-sim's flow along these faces runs north. It goes out of the passage between b12 (H 9) and b9 (H 12), and along b9's east face, toward the tall b0/b1 complex (H 23–25) and its low-pressure side and lee.
  - At 225°, north is the wind's own along-face sense, and b9 s3 reads 100 % same sense. That is at 10 m only; lower down it has too few stable points. The flow along this face appears to run north whatever the wind direction, set by the neighbourhood.
  - The legacy direction (west) scores better here only because it is about 90° from the observed flow (north), while the reflected direction (southwest) is about 125–135° off. Neither is right.
- **b5 s2 and b4 s1: weak obliquity.**
  - The faces are at 15–21°. The near-ground flow points mostly toward the wall (63–79 %), the reversed recirculation of a nearly perpendicular face.
  - At b5 s2 legacy is clearly better (median 19–21° against 58–60°). At b4 s1 reflected is better (22–23° against 52–53°): the flow there is toward the wall but turned with the wind.

### Pooled over all cases

Own-building stable points, neighbours within 30 m:

| Regime | 1.75 m: same sense / toward wall | 1.75 m: median legacy / reflected | 5 m: same sense / toward wall | 5 m: median legacy / reflected |
|---|---|---|---|---|
| **No neighbour > 1.5 H, face angle > 22.5°** (2700 points per height) | 91 % / 31 % | 78° / **18°** | 94 % / 10 % | 90° / **29°** |
| No taller neighbour, face angle ≤ 22.5° | 41 % / 47 % | 50° / 53° | 47 % / 37 % | 57° / 60° |
| Neighbour > 1.5 × the face's building | 45 % / 4 % | **66°** / 82° | 60 % / 0 % | 127° / **92°** |

- **Weak obliquity is a tie.** The flow is mostly toward the wall, and both candidate vectors are about 20° from it.
- **Beside a much taller neighbour, neither direction is right.** A per-face rule cannot capture that flow; it needs the taller building's zone (the tall-building model or momentum).
- **The neighbour split is robust to its post-hoc choices.**
  - Radius 20 / 30 / 45 m: same sense next to a taller neighbour 71 / 60 / 60 %, against 81–99 % for the other bins.
  - Ratio bins 1.25 / 2.0: below 1.25× 85–89 %; 1.25–2× 54–65 %; above 2× 43–59 %.
  - The effect is monotonic in the neighbour's relative height.
- **Face length in the clean regime.** Short faces (L/H < 2) read 64 % / 74 % same sense at 1.75 m / 5 m, against 93–97 % for longer faces. Reflected is still closer (median 41–48° against 85–108°). The earlier L/H table was mostly the neighbour and angle effects: the short faces are often small buildings beside taller ones.

### What changes

- **demo 270°** fails because of what it contains: 46 % of its points are beside the H 23–25 complex, and its row faces are at about 21°. Without the taller-neighbour points it reads 65 %, at the threshold, with reflected still closer (45° against 56°).
- **The completed street pair would add one more passing case.** On their finest meshes, street +45° reads 97 % and street +15° reads 36 %; with the second mesh, the count would likely be 5 of 7.
- **The literature's compact-plan caution is not seen in dtcc-sim.** Snyder's long-face case is the clean regime above. Neither source gives data on taller neighbours.

## What this means for the plan

**Recommendation (revised after the re-evaluation):**

1. **Revision 2 of the plan, declared before any further run.**
   - Take ungated `reflected_v1` to phases 1 and 2, and drop `layered_v1`.
   - Phase 2 must report, per declared category, after the projection: faces next to a building more than 1.5 times taller, faces at ≤ 22.5°, and the rest. This checks that the tie and the neighbour cases do not turn into losses once the solver has acted. The categories are taken from this re-evaluation and are declared as reporting strata, not gates.
2. **Run the 4.4 m dtcc-sim meshes for street +15° and +45°** to complete the declared data. +15° is the only weak-obliquity long face without neighbours.
3. **Record the taller-neighbour failure as a separate problem.** The along-face flow is driven by a taller neighbour's pressure field, and no per-face cavity can represent it. It belongs with the tall-building zone or the momentum plan.
4. **Optional:** the Hoxey/Short and Castro & Robins sources through inter-library loan, for a second measured geometry.

Phase 0's declared condition remains failed as written. Going on requires the user's agreement to revision 2.
