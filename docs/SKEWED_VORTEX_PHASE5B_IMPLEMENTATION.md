# Phase 5b: the capped along-street profile, implementation

2026-12-20. This implements the [phase 5b declaration](SKEWED_VORTEX_PLAN.md#phase-5b-the-along-street-profile-as-an-upper-bound). The mechanism checks below are done. No score has been computed: neither the AIJ campaign nor Michelstadt has been run.

## What was built

**Setting.** `along_street_profile="mw_cap_v1"` (native 2), Python and native, with the same messages:

- it requires `canyon_search="street_axis_v1"`: "along_street_profile=mw_cap_v1 requires canyon_search=street_axis_v1";
- otherwise the phase 5 restrictions apply: street_canyon=1, no canyon_end_fade, no wake=3 or wake_blend, flat ground;
- it is unqualified under the adaptive policy and outside the research contract, like the other phase 5 settings.

**Canyon stage** (`WINDSGeneralData.cpp`, `StreetCanyon.cpp`). With `mw_cap_v1` the stage runs `PolyBuilding::streetCanyon` twice over all buildings, selected by `WGD->canyonPass`:

1. **Pass 1** is production's canyon stage: the legacy search and log profile, with the user's `along_street_projection` and `canyon_vortex`, and closed-loop edges collected as usual. Every u and v face it writes is marked (`canyonWrittenU/V`).
2. **Snapshot** `u0` and `v0`.
3. **Pass 2** is the `street_axis_v1` search with the mw_v1 profile, the same frames, reach and geometric W and H as phase 5. Instead of writing, each qualified horizontal face that pass 1 did not mark gets a candidate:
   - a = (u, v̄)·t, where the face's own component comes from the snapshot and the transverse one is the mean of the four neighbouring faces of the other component;
   - a' = sign(a) · min(|a|, B), with B the phase 5 along-street speed;
   - new = own + (a' − a) · t_own.

   The candidate with the smallest |a'| per face is kept (`canyonBoundU/V`), so the result does not depend on building order. Pass 2 writes no w, no cell flag, no circulation edge and no canyon width.
4. **Apply** the kept candidates, then free the pass state.

A trace event `bound` records building face, ray, k, the face index, axis, own, new, a, B, a production flag, x_id, the transverse value, and the face's i and j.

**Clarification to the declaration** (made during implementation, before any run, and recorded in the plan): "never raises the speed" holds for the face vector (own plus averaged transverse component). On an oblique street the stored component alone can grow; on a grid-aligned street it cannot.

**Other files:**

- `WindModelInputs.h`, `wind_config.h`, `parameterizations.py`: the third value, its validation and the docstring.
- `CHANGELOG.md`.
- `tests/test_canyon_package.py`: messages, a native rejection test, a test that the result equals production at 270°, and a test that at 180° it equals phase 5 and is slower than production.
- `dtcc-sim-comparison/phase5_checks.py bound`: the Case D trace check.
- `package_gate.py`: phase `5b` arms (production, bound) writing to `output/phase5b-gate`.

## Mechanism checks

| Check | Result |
|---|---|
| Idealized street, wind normal (270°): flags and velocities vs production | bit-identical |
| Idealized street, wind along (180°): flags vs production; v below 3 m vs phase 5 | flags identical; v equal to phase 5 within 0.01 m/s (mean 2.742 vs production 3.039) |
| Case D trace, all candidates: largest rise of face-vector speed | 1e-14 / 1.2e-7 / 3.4e-7 m/s at 0 / 22.5 / 45° (float rounding) |
| Case D trace: change where \|a\| ≤ B | exactly 0 |
| D 0°, 8 narrow-street probes, 2 m: along-street speed / U_H | 0.575 → 0.310 at every probe (the phase 5 value; production writes no canyon there) |
| D 22.5° | capped at 75 (0.18 → 0.175), 77 (0.26 → 0.21) and 78 (0.53 → 0.41); 1–4 and 76 already below the bound |
| D 45° | most probe faces belong to production's canyons and are skipped (233,208 skipped candidates); elsewhere capped from 0.406 to 0.392 |
| Candidates at D (0 / 22.5 / 45°) | 1,012,224 / 691,536 / 691,536, of which capped 561,130 / 155,904 / 34,208 |
| Cost, D 0° at 2 m (most candidates), two runs each | 1.29 / 1.27 s production, 1.31 / 1.32 s bound (about +3 %) |

## Suite results

Native identity `b788f119`.

- **pytest:** 1970 passed, 8 skipped, 1 deselected (`test_network_demo_uses_current_dataset_request`, which fails on the committed demo since b9b45ac).
- **CTest:** 67/67.
- Legacy fixtures and the phase 3 and phase 5 tests are unchanged.

## Next steps

1. **AIJ phase 5b campaign** (`PACKAGE_GATE_PHASE=5b package_gate.py campaign`, about 15–20 min): production and bound at 2 m and 1 m, the revised gates and the operator check. Held-out C is harm-only, with its caveat.
2. **Michelstadt:** [harness plan](MICHELSTADT_HARNESS_PLAN.md). Step 0 needs you: the data password and agreement from the Hamburg lab.
3. **dtcc-sim held-out runs** (the 10 listed in `reference_cases.py --list`): direction only.
4. A default decision needs all three. Without Michelstadt, the bound can only be opt-in.
