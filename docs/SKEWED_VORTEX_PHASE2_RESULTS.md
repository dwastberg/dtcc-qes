# Street canyon package: phase 2, the Case D 45° loss

2026-12-18. Plan: [SKEWED_VORTEX_PLAN.md](SKEWED_VORTEX_PLAN.md) revision 3, phase 2. Integrated build (`457d79f0…`, branch `feature/canyon-package`), which reproduces the prototype's AIJ records bit for bit ([phase 1](SKEWED_VORTEX_PHASE1_RESULTS.md)).

## Summary

**The loss is mostly class (a): a speed effect inside detected canyons.** By the plan's rule, an along-street attenuation becomes a candidate third setting with its own gate. It is not part of this package. Phase 3 can interpret its gate.

- **Where the loss is.** Almost all of it sits in **8 of the 66 thermistor probes**: probes 1–4 and 75–78, inside or within 2 m of two street canyons.
  - These canyons are written by buildings 41/32 and 42/34.
  - Their hits fall from 3 to 1 of 8. The other 58 probes lose 1 hit at 2 m and 2 at 1 m.
  - The 8 probes cause about 80 % of the correlation loss. Overall r falls 0.570 → 0.507. Without them it falls 0.530 → 0.517.
- **What the tangent does there.** In every one of these canyons, the signed tangent reverses the legacy along-street flow.
  - **Production:** the along-street component (x) at the 8 probes ranges from −1.26 to +1.07 m/s, so the speeds partly cancel.
  - **Signed:** every one turns with the wind, +1.3 to +3.4 m/s.
- **Pattern against level.** Inside the canyon the signed tangent gets the spatial pattern right and the level wrong.

  | | Correlation across the 8 probes | Mean speed (U_H, thermistor units) |
  |---|---|---|
  | Measured | — | 0.341 |
  | Production | −0.14 | 0.294 (0.86 × measured) |
  | Signed | **0.65** | 0.463 (**1.36 × measured**) |

  The pooled correlation falls because these 8 probes move from a slight under-prediction to a 36 % over-prediction while the other 58 stay put.
- **Detection.** Both canyons are detected with little margin. The facing wall is 15 m along the wind (14.5 m on the 1 m grid), against Lr = 15.7 m and a search reach of 16 m. This does not change the class. The phase 5 rule (perpendicular distance against Lr at perpendicular incidence) would keep these canyons, so the speed effect would remain.
- **Same on both grids, with either circulation.** The results agree at 2 m and 1 m, and for both legacy and closed-loop circulation. The circulation changes these probes by at most 0.01.

## Method

Script: [`case_d45.py`](../dtcc-sim-comparison/case_d45.py). Outputs are in `dtcc-sim-comparison/output/case-d45/`: `runs/`, `canyons.csv`, `probes.csv` and `summary.json`.

- **Runs.** Case D at 0°, 22.5° and 45° on the 2 m and 1 m grids, with the `velocity-d` campaign settings. There are four arms:
  - production: legacy tangent, legacy circulation;
  - signed: signed tangent, legacy circulation;
  - closed: legacy tangent, `closed_loop_v1`;
  - package: signed tangent, `closed_loop_v1`.

  All 24 runs converged.
- **Scores.** These are the sign check's own:
  - thermistor rows pass through the instrument operator √(|U|² + floor) (`gates.instrument_view`);
  - a hit is an error within 25 % of the measurement or within 0.05;
  - r is the gates' correlation.

  The overall numbers reproduce the sign check: 29 → 26 of 66 and r 0.570 → 0.507 at 2 m; 33 → 29 and 0.568 → 0.505 at 1 m.
- **Canyon map.** For each 45° probe, the map records:
  - whether the probe cell carries the canyon flag (6);
  - whether a canyon cell lies within 2 m at the probe level, and the distance to the nearest one.

  The canyon decision trace observes each probe cell, plus the nearest canyon cell of each probe within 2 m. It traces every building, in batches below the 100 k decision limit. For the ray that wrote the cell, it gives:
  - the building;
  - Lr and the search reach ceil(Lr/dxy)·dxy;
  - the along-wind distance to the facing wall, 0.5 · x_id · dxy;
  - whether cos(canyon_dir − along_dir) < 0, which means the signed tangent reverses the legacy one there.
- **No measured direction.** At 45° the thermistors measure speed only (split-fibre directions exist at 0° only). The (a)/(b) split therefore rests on speed and on the spatial pattern, as the plan allows.

## Scores at 45°

| Grid | Probes | Production | Signed | Closed | Package |
|---|---|---|---|---|---|
| 2 m | all 66 | 29, r 0.570, bias −0.049 | 26, r 0.507, bias −0.025 | 29, r 0.569 | 26, r 0.505, bias −0.024 |
| 2 m | 8 near canyon | 3, r −0.141, bias −0.047 | 1, r 0.654, bias +0.122 | 3, r −0.178 | 1, r 0.676, bias +0.127 |
| 2 m | 58 away | 26, r 0.530 | 25, r 0.517 | 26, r 0.530 | 25, r 0.517 |
| 1 m | all 66 | 33, r 0.568, bias −0.049 | 29, r 0.505, bias −0.024 | 33, r 0.568 | 29, r 0.503, bias −0.024 |
| 1 m | 8 near canyon | 3, r −0.134, bias −0.047 | 1, r 0.658, bias +0.124 | 3, r −0.132 | 1, r 0.673, bias +0.129 |
| 1 m | 58 away | 30, r 0.530 | 28, r 0.517 | 30, r 0.529 | 28, r 0.516 |

## Per-probe table (45°, 2 m)

Speeds are in U_H, in thermistor units. "Hit" lists the arms that hit: P production, S signed, C closed, K package. In the plan's classes, (a) is inside a detected canyon, where the loss is a speed effect; (c) is outside canyons.

| Probe | Measured | Production | Signed | Package | Hit | Canyon (building) | Wall / reach | Class |
|---|---|---|---|---|---|---|---|---|
| 1 | 0.393 | 0.267 | 0.495 | 0.501 | — | in (41) | 15 / 16 m | reversed; signed too fast, error slightly smaller |
| 2 | 0.231 | 0.320 | 0.333 | 0.339 | — | in (32) | 15 / 16 m | reversed; both too fast |
| **3** | 0.342 | 0.297 | 0.474 | 0.479 | P C → none | in (41) | 15 / 16 m | **(a)**, signed too fast |
| 4 | 0.202 | 0.260 | 0.370 | 0.376 | — | in (32) | 15 / 16 m | reversed; signed too fast |
| 75 | 0.389 | 0.262 | 0.488 | 0.487 | — | 2 m (42) | 15 / 16 m | reversed; error slightly smaller |
| **76** | 0.304 | 0.312 | 0.576 | 0.575 | P C → none | 2 m (34) | 15 / 16 m | **(a)**, signed too fast |
| **77** | 0.335 | 0.345 | 0.447 | 0.457 | P C → none | in (42) | 15 / 16 m | **(a)**, signed too fast |
| **78** | 0.533 | 0.288 | 0.522 | 0.531 | none → S K | in (34) | 15 / 16 m | **(a)**, signed fixes an under-prediction |
| **72** | 0.516 | 0.627 | 0.665 | 0.658 | P C → none | 8.2 m away | — | **(c)**, through the solve |

**1 m.** The same 8 probes and the same changes, with the facing wall at 14.5 m against the 16 m reach. Probe 56, 22 m from any canyon, also loses its hit. It moves from 0.295 to 0.286 against a measured 0.385, so it falls just past the hit limit (about 0.288). That is a (c) solve effect.

**Classes of the hit changes:**

| Grid | Changed hits | (a) | (c) |
|---|---|---|---|
| 2 m | 5 | 4: probes 3, 76, 77 lose a hit, 78 gains one | 1 (probe 72) |
| 1 m | 6 | the same 4 | 2 (probes 56 and 72) |

No probe gives evidence for (b), which would need the legacy direction to explain the measurements better.

## Classification and decision

- **(a) in-canyon speed effect: the dominant class.**
  - Four of the five changed hits at 2 m are in these canyons, and so are four of six at 1 m.
  - So is most of the correlation drop.
  - The signed tangent turns the along-street flow with the wind, as dtcc-sim shows in every tested canyon. It reproduces the pattern across the 8 probes (r 0.65, against −0.14 for legacy), but it is 36 % too fast on average.
  - The legacy tangent's lower speeds match the mean only because opposing along-street flows cancel. They do not match the pattern.
- **(b) evidence for the legacy direction: none.** With no measured direction, (b) would have to show as legacy reproducing the pattern, and it does not.
- **(c) outside canyons, through the solve: 1–2 probes,** with small speed changes (≤ 0.04).
- **Detection margin: recorded, not a class.** The covering canyons sit 1–1.5 m inside the search reach. The phase 5 detection rule would keep them, so it would not remove the loss.

**Decision (plan rule "mostly (a)").**
- An **along-street attenuation** becomes a candidate **third setting**, with its own gate. It must use a canopy-type profile whose constant is taken from the literature and declared before any scoring.
- It is not part of the package, and this case must not be used to choose its constant.
- Phase 3 proceeds with the package as defined.

This agrees with two earlier observations:
- the review's finding F3, that the signed along-street magnitude has no in-canyon deceleration (roof speed × a log factor);
- the demo, where dtcc-sim's along-street speed at 10 m is about 40 % lower than signed QES (information only).

It does not agree with phase 0's street core, where QES/dtcc-sim was 1.05 at pedestrian height. Any attenuation candidate must therefore be checked on both.

## Limits

- **Small sample.** Eight probes in two canyons of one case and one direction. The loss is small in absolute terms (3 hits of 66), and the classification rests on speed and pattern, not on measured direction.
- **Instrument units.** The 36 % excess is in thermistor units, √(|U|² + floor). The excess in vector speed is larger.
- **Fragile detection.** The canyons are detected 1–1.5 m inside the reach, so small geometry or direction changes switch them on or off. The D 45° score is sensitive to detection whatever the tangent.
- **22.5° has no canyon here.** There production over-predicts several of these probes (for example 0.69 against 0.32 at probe 3). If phase 5 adds canyons at 22.5°, these probes are where an attenuation would also be tested.

## Reproduce

```sh
.venv/bin/python dtcc-sim-comparison/case_d45.py runs      # 24 runs into output/case-d45/runs/{arm}
.venv/bin/python dtcc-sim-comparison/case_d45.py canyons   # canyons.csv
.venv/bin/python dtcc-sim-comparison/case_d45.py analyse   # probes.csv, summary.json
```
