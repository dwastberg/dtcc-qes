# Canyon coverage across wind directions (phase 5, step 1)

**Date: 2026-12-18.** These results come from step 1 of phase 5 of the [street canyon plan](SKEWED_VORTEX_PLAN.md). They measure where the **production** canyon search applies a canyon, on the current build (`b9b45ac`).

- **Script:** [`canyon_coverage.py`](../dtcc-sim-comparison/canyon_coverage.py).
- **Outputs:** `dtcc-sim-comparison/output/canyon-coverage/demo.csv`, `aij-probes.csv` and `aij-summary.csv`.
- **Method:** canyon cells carry flag 6 in `WindResult.cell_flags`. The flags are set before the solve, so they do not depend on convergence. The upwind block's wake length Lr and its search outcomes come from the canyon decision trace.

## Summary

1. **The demo's three southeast gaps get a canyon in 2 of the 16 comfort directions** (247.5° and 270°), and in part at 67.5° and 90°. The other 12 directions leave all three gaps without any canyon model.
2. **The wake-length limit is necessary.** Every gap with more than 1 % canyon cells has Lr ≥ W/|cos(obliquity)|. At 225° Lr is 21–25 m against 26–28 m along the wind, and at 292.5° it is 16–18 m against 31–34 m. Lr itself ranges from 8.6 to 62 m with direction.
3. **A second rule also switches canyons off: the shorter-downstream rule.** When the downstream building is lower than the upwind one, the search rejects cells where z/s < 0.65 (`StreetCanyon.cpp:318`). Here z is the cell's own face height and s the along-wind gap. The demo blocks differ by 0.3–1.5 m in height, so this rule decides several gaps:
   - 90°, gaps 2–3: 0 % coverage, although Lr reaches;
   - 67.5°, gap 2: 7 %;
   - 45°, gap 3;
   - 270°, gap 1: 64 % instead of about 90 %.
4. **AIJ Case D has canyons at 0° and 45°, but none at 22.5°.** At 45°, 6 of 78 thermistor probes lie in canyon cells and 8 within 2 m, on both grids. The 45° tangent loss is therefore in detected canyons. Phase 2 should look first for a speed or direction effect at these probes, not a detection boundary.
5. **AIJ Case C has canyons almost only at 0°.** At 22.5° only the 2H state has any (7 probes), and at 45° there are none. **Case E** has 2–5 of 80 probes in canyon cells in every direction. **A and B** have none.

## Demo, three southeast gaps

These are canyon shares of the fluid cells below the lower roof. Obliquity is measured from the gap normal. The along-wind distance is W/|cos(obliquity)|, with gap widths W of 23.4, 25.4 and 24.6 m.

| Direction | Obliquity | Gap 1 | Gap 2 | Gap 3 | Lr of the upwind blocks (m) | Along-wind distance (m) |
|---:|---:|---:|---:|---:|---|---|
| 0 | −108° | 0 | 0 | 0 | 8.6–9.2 | 74–80 |
| 22.5 | −131° | 0 | 0 | 0 | 12.9–15.2 | 36–39 |
| 45 | −153° | 0 | 0 | 0 | 22.7–27.7 | 26–28 |
| **67.5** | −176° | **1.00** | 0.07 | **0.57** | 46–62 | 23–25 |
| **90** | 162° | **0.90** | 0 | 0 | 29.6–30.7 | 25–27 |
| 112.5 | 139° | 0 | 0 | 0 | 16.0–16.7 | 31–34 |
| 135 | 117° | 0 | 0 | 0 | 9.5–10.0 | 52–57 |
| 157.5 | 94° | 0 | 0 | 0 | 9.5–11.9 | > 300 |
| 180 | 72° | 0 | 0 | 0 | 8.6–8.7 | 74–80 |
| 202.5 | 49° | 0 | 0 | 0 | 12.3–13.9 | 36–39 |
| 225 | 27° | 0 | 0 | 0 | 21.4–25.0 | 26–28 |
| **247.5** | 4° | **0.98** | **1.00** | **1.00** | 43–54 | 23–25 |
| **270** | −18° | **0.64** | **0.90** | **0.93** | 29.6–33.1 | 25–27 |
| 292.5 | −41° | 0 | 0 | 0 | 16.0–17.7 | 31–34 |
| 315 | −63° | 0 | 0 | 0 | 9.5–10.5 | 52–57 |
| 337.5 | −86° | 0 | 0 | 0 | 9.2–10.1 | > 300 |

Canyon flow is expected to fade as the wind turns parallel to the street (157.5°, 337.5°). It is not expected to vanish at 225°, 292.5°, 45° or 112.5°. Phase 0 found canyon flow in dtcc-sim at 225° and 292.5°: return flow near the ground, and along-street flow with the wind's sign.

## Implications for phase 5

- **The search limit and the shorter-downstream rule both measure the gap along the wind**, and both act as on/off thresholds. Step 2 must treat them together: fixing only Lr would still leave gaps such as 90° gaps 2–3 uncovered.
- The shorter-downstream rule compares the cell's own height z with s. Its source comment says it "will not work above terrain". Step 2 should establish whether H here was meant to be the building height. If z is used, low cells are rejected first whenever the downstream roof is lower, by any amount.
- **The width s that enters ψ and r** is measured along the wind: s = ½(x_max − x_min)Δ on the search line (`StreetCanyon.cpp:229`). At obliquity it is W/cos θ, so the closed-loop amplitude min(H, s) and the fraction across the gap are along-wind quantities too. This is consistent within one canyon, but it changes the profile's scale with direction.
- **Coverage on the AIJ cases is small at oblique angles** (C has none at 45°). A fix that extends coverage will mostly be judged on E, D 45° and the dtcc-sim cases. The held-out dtcc-sim directions in step 3 matter for that reason.
