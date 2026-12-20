# dtcc-sim comparison rerun on the current build

2026-12-20.

**What was rerun:**

- The demo comparison (`compare.py` report with `figures.py`).
- The phase 0 reference check (`reference_check.py analyse`), for the 8 cases that have dtcc-sim runs:
  - the demo at 225°, 270° and 292.5°;
  - the idealized street at 0°, +15°, ±30° and +45°.

  The 10 held-out dtcc-sim cases have not been run yet.

**Arms:** five arms on the installed build (native identity `b788f119`):

- production;
- the phase 3 package (signed + closed loop);
- phase 5 search only;
- the phase 5 package;
- the phase 5b bound.

Direction is primary; speed is information only. The thresholds and the robust-change rule are the ones declared in phase 0: same sign on every dtcc-sim mesh, larger than dtcc-sim's own mesh change, and at least 2° or 2 percentage points.

**Files:**

- Driver: `dtcc-sim-comparison/rerun_current.py`.
- Summary figure: `rerun_figure.py`.
- Output: `dtcc-sim-comparison/output/rerun-current/`:
  - `demo/<arm>/` holds the five report figures and `planes.pdf` per arm;
  - `reference/` holds the scores, verdicts and summary;
  - `gap-direction.png` is the summary figure.

The saved prototype results are untouched.

## Has production changed?

No. Production on the current build reproduces the 17 and 18 December prototype planes exactly (largest difference 0.0 m/s) in all 8 cases, and in the demo report. Any improvement comes from the opt-in canyon settings.

## Robust direction changes against production

| Arm | Better | Worse | Unresolved |
|---|---:|---:|---:|
| Phase 3 package | 280 | 7 | 583 |
| Phase 5 search only | 403 | 39 | 428 |
| Phase 5 package | 403 | 39 | 428 |
| Phase 5b bound | 0 | 0 | 870 |

These count region–height–metric cells. Only the five cases with two dtcc-sim meshes can give a robust verdict: demo 225°, 270° and 292.5°, and street ±30°.

## Street gaps (finest dtcc-sim mesh)

| Case, 1.75 m | Production | Phase 3 package | Phase 5 package | Phase 5b bound |
|---|---|---|---|---|
| demo-270: sign agrees / median error | 26 % / 59° | 96 % / 10° | 98 % / 10° | 26 % / 59° |
| demo-225 | 72 % / 30° | 72 % / 30° | 96 % / 19° | 72 % / 30° |
| demo-292.5 | 76 % / 21° | 76 % / 21° | 99 % / 7° | 76 % / 21° |
| street+15 | 32 % / 75° | 99 % / 9° | 98 % / 9° | 32 % / 75° |
| street±30 | 35 % / 113° | 99 % / 5° | 99 % / 6° | 35 % / 113° |
| street+45 | 79 % / 9° | 79 % / 9° | 99 % / 5° | 79 % / 9° |
| street+0 | 31 % / 18° | 18 % / 16° | 31 % / 18° | 31 % / 18° |

- **The signed tangent fixes the reversed along-street flow wherever production's search finds a canyon:** demo-270 and street +15° and ±30°. The closed loop comes with it in the phase 3 package. At 10 m in demo-270 the median error falls from 119° to 10°. In the southeast-gap detail (`demo/<arm>/figures/05-southeast-flow.png`) the circled probe goes from 132° to 9° off dtcc-sim.
- **The street-axis search also reaches the oblique streets production never treats:** demo 225° and 292.5°, and street +45°. It includes the signed tangent. In demo-270 at 10 m, though, it is worse than the phase 3 package: 40° median error against 10°. The legacy cross-street vortex it keeps leaves a westward component, 55° off at the circled probe.
- **The bound does not change direction.** It caps the along-street speed and keeps its sign. In production's canyons, which it does not touch, the sign is still reversed.
- **street+0 (wind along the street normal):** the phase 3 package lowers the along-street sign agreement at 1.75–10 m (31 % → 18 %), as in phase 0.

## Speed (information only)

Over the whole demo plane:

| Arm | Speed bias at 1.75 / 5 / 10 m | p90 direction error at 1.75 / 5 / 10 m |
|---|---|---|
| Production | +0.36 / +0.57 / +0.67 m/s | 63° / 57° / 44° |
| Phase 3 package | +0.32 / +0.54 / +0.65 m/s | 44° / 30° / 23° |
| Phase 5 package | +0.42 / +0.62 / +0.71 m/s | 47° / 33° / 32° |
| Phase 5b bound | essentially production | essentially production |

## Against the AIJ gates

| Arm | dtcc-sim (direction) | AIJ (speed against measurements) |
|---|---|---|
| Phase 3 package | Improves direction strongly where production's search finds canyons | No harm, no benefit (phase 3) |
| Phase 5 search and package | Improve direction in oblique streets | Harm on held-out C: faster wakes (phase 5) |
| Phase 5b bound | No direction change | No harm under the per-direction gate; the 2 m benefit fails (phase 5b) |

No arm wins on both. The combination of the signed tangent and the bound was declared and run as phase 5c ([results](SKEWED_VORTEX_PHASE5C_RESULTS.md)). It has the direction fix (264 better, 2 worse) and no AIJ harm, but no AIJ benefit.
