# Phase 5 implementation and mechanism checks

2026-12-19. This implements the phase 5 package declared in the [plan](SKEWED_VORTEX_PLAN.md#phase-5-declared-2026-12-19-before-any-run) and runs the mechanism checks it requires before any score. **Nothing has been scored.** The AIJ campaign and the dtcc-sim comparison come next; the dtcc-sim held-out cases need runs first.

- **Branch:** `feature/canyon-package`, uncommitted, on top of phase 1.
- **Build:** native identity `b4e6779b` (phase 3 used `457d79f0`; its `.so` is kept in `build/phase3-installed/`).
- **Check script:** [`phase5_checks.py`](../dtcc-sim-comparison/phase5_checks.py). Coverage uses [`canyon_coverage.py --canyon-search street_axis_v1`](../dtcc-sim-comparison/canyon_coverage.py).

## Summary

1. **Legacy is unchanged.** With both settings at `legacy` the phase 1 fixtures pass bit for bit (`tests/test_canyon_package.py`). CTest passes 67/67.
2. **With the wind normal to the street, the new search is the legacy search.** On the idealized street at 0°, canyon flags are identical and velocities agree to 2.2e-5 m/s (8.4 m/s peak). The comparison is with the legacy search plus the signed tangent, which `street_axis_v1` implies.
3. **The profile is the formula.** At every write traced around the 8 Case D probes, the native factor equals the Maison et al. (2022a) formula evaluated with scipy's Bessel functions, to 2e-8.
4. **The 8 Case D probes get the along-street speed the diagnosis computed.** The values are within 0.004 U_H at 0°, 22.5° and 45°, except where the local reference wind is weaker; see below.
5. **Coverage:**
   - Case D has canyons at all three angles.
   - The demo's three gaps have canyons in all 16 directions, against 2 with the legacy search.
   - Held-out C has canyons at 22.5° and 45°, where it had almost none.

Two implementation points were settled by these checks, before any score:

- **Street width and height for the profile come from the geometry.** The first build used the search's s and the rasterized canyon top, as the profile spec said. On Case D's 2 m grid that gave W = 8 m and H = 11 m for a 10 m × 10 m street, and an along-street speed 0.08 U_H below the diagnosis at 0°. The profile now uses:
  - W, the distance from the search line's start to the matched facing face, along that face's normal (the plan's "distance along n to the facing wall");
  - H, the lower of the two roofs.

  s is still used for the vortex, the closed loop and the shorter-downstream rule, unchanged. Without a matched facing face the profile falls back to s and the canyon top.
- **Faces normal to the wind keep the wind frame.** The face normal comes from `atan2` in float and was 4e-8 rad off the wind. Search points that lie on cell faces then moved one cell, and the idealized street at 0° differed by up to 2.7 m/s. A face within legacy's own perpendicular tolerance (0.01°) of the wind now uses the wind frame. That makes the declared identity exact.

## What was built

| Part | Where |
|---|---|
| Settings `canyon_search` (`legacy`, `street_axis_v1`) and `along_street_profile` (`legacy`, `mw_v1`); native codes 0/1; same restrictions as phase 1, plus flat ground | `parameterizations.py`, `WindModelInputs.h`, `wind_config.h`, `model_inputs.cpp`, `bindings.cpp`, `WINDSGeneralData.cpp` |
| Unqualified under the adaptive pedestrian policy; outside the research canyon contract | `pedestrian_policy.cpp`, `canyon_contract.h` |
| The search in a per-face frame. Legacy keeps the wind frame and Lr; `street_axis_v1` uses the face normal and Lr⊥. The legacy per-face loop is reused, with its arithmetic unchanged. | `StreetCanyon.cpp` |
| Lr⊥: the existing Fackrell formula with the footprint measured in the frame of the face normal. `wakeLength` now calls the same helper. | `PolygonWake.cpp` (`fackrellLength`, `normalWakeLength`) |
| The along-street profile, I0 and K0 by Abramowitz and Stegun (error below 1e-7 against scipy) | `AlongStreetProfile.h` |
| Trace event `profile` (z, H, W, phi, factor, matched); `axis_frame` (normal, reach) | `StreetCanyon.cpp` |
| Tests: validation, native messages, payloads, metadata, the identity, parallel detection, the profile slowing a parallel street | `tests/test_canyon_package.py` (34 pass) |

## Mechanism checks

### Identity, wind normal to the street

| Case | Flags | max \|Δ velocity\| |
|---|---|---|
| Idealized street, 0°, 2 m, legacy search + signed against `street_axis_v1` | identical (4,800 canyon cells) | 2.2e-5 m/s |

### Case D trace, 2 m, phase 5 package

At all 8 probes (1–4 and 75–78) the canyon is found with W = 10 m, H = 10 m, and φ equal to the wind angle. Along-street speed in U_H, at the two layers around the probes:

| Angle | z | Written (6 of 8 probes) | Diagnosis (U_ref 0.666) | Native factor − formula |
|---|---|---|---|---|
| 0° | 2 m | 0.310 | 0.308 | 1e-8 |
| 0° | 4 m | 0.396 | 0.392 | |
| 22.5° | 2 m | 0.407 | 0.404 | 2e-8 |
| 22.5° | 4 m | 0.471 | 0.467 | |
| 45° | 2 m | 0.392 | 0.389 | 1e-9 |
| 45° | 4 m | 0.427 | 0.424 | |

At 0° and 45° all 8 probes have the values shown. The small excess comes from the reference wind above the street, 0.671 instead of 0.666 U_H.

At 22.5°, probes 75 and 77 get 0.176 and 0.209 at 2 m, because their reference cells above the street carry only 0.29 and 0.35 U_H. These probes lie downwind of the tower at that angle. The profile scales with the local reference wind, as the legacy profile does, so this is the specified behaviour, not a bug.

### Coverage

AIJ, probe-directions in a canyon cell, legacy → `street_axis_v1`:

| Case | 0° | 22.5° | 45° |
|---|---|---|---|
| D, 2 m (78 probes) | 8 → 24 | 0 → 24 | 6 → 24 |
| D, 1 m | 8 → 24 | 0 → 20 | 6 → 20 |
| C, 2 m (3 heights, 360) | 66 → 132 | 7 → 132 | 0 → 132 |
| A, B | 0 → 0 | | |

| Case E, 2 m, all 16 directions (1,280) | Legacy | `street_axis_v1` |
|---|---|---|
| Before | 44 | 139 |
| After | 52 | 171 |

Demo, canyon share below the lower roof in gaps 1 / 2 / 3:

| Wind | Legacy | `street_axis_v1` |
|---|---|---|
| 0°–135° (from the northeast half) | 0 except 67.5° and 90° | 1.00 / 0.13 / 0.57 |
| 157.5° (94° obliquity) | 0 / 0 / 0 | 0.77 / 0.09 / 0.41 |
| 180°–315° | 0 except 247.5° and 270° | 1.00 / 1.00 / 1.00 |
| 337.5° (−86°) | 0 / 0 / 0 | 0.77 / 0.77 / 0.76 |

The partial cover of gaps 2 and 3 for wind from the northeast half comes from the shorter-downstream rule (z/s < 0.65 where the facing block is lower), which the plan kept unchanged. Legacy shows the same pattern at 67.5°.

### Interactions noted, not changed

- **Sidewall.** With the wind along a street, the street walls are also the blocks' side walls, and the sidewall model, which runs after the canyon, keeps the cells beside them. On the idealized street at 180°, the canyon covers all of the street's middle but only 10 % and 75 % of the two columns nearest each wall. Legacy has the same sidewall cells there.
- **Reference wind.** As in legacy, U_H is the wind in the cell above the canyon top at mid-street. It includes the wakes of other buildings, as at probes 75 and 77 above.

## Next

1. You run the 10 held-out dtcc-sim cases (`run_reference.py --only demo-247.5 demo-202.5 demo-337.5 street+37.5 street+67.5`).
2. Run the AIJ campaign with the four declared arms (control, package, search only, profile only): 46 runs per arm and spacing, 368 in all, about 30 min. Apply the gates and the operator check.
3. Score the dtcc-sim direction on the development and held-out cases by the phase 0 rule.
