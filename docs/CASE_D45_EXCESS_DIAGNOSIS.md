# Case D 45°: why the signed tangent looks too fast

2026-12-19. Follows [phase 3](SKEWED_VORTEX_PHASE3_RESULTS.md) and the [along-street profile review](ALONG_STREET_PROFILE_PLAN.md). Explanation only: nothing here selects a model, a constant or a gate. Data: the phase 3 records (integrated build, converged settings, 2 m and 1 m) and the AIJ tables. Script: [`case_d45_excess.py`](../dtcc-sim-comparison/case_d45_excess.py).

## Summary

**The D 45° loss of the signed tangent is mostly made by the thermistor operator's constant floor. Underneath it is a real over-speed in these streets, which QES shows at every wind angle and which is largest where QES applies no canyon at all.**

1. **The 8 probes sit in narrow streets.** Probes 1–4 and 75–78 are in the 10 m wide, x-running streets between rows of 40 m × 40 m blocks 10 m tall (H/W = 1).
2. **QES is too fast there at every angle,** while it is close at the other 58 probes:

   | Angle | Wind relative to these streets | Canyon applied here | Measured (mean of 8) | QES / measured, 8 probes | Other 58 |
   |---|---|---|---|---|---|
   | 0° | along the street | no | 0.32 | 2.18 | 1.13 |
   | 22.5° | 22.5° to the street | no (not detected) | 0.32 | 1.56 | 0.90 |
   | 45° | 45° to the street | yes | 0.34 | 0.86 production, 1.37 signed | 0.89 |

   At 0° the split fibre measures a mean speed of 0.18–0.30 U_H at probes 1, 3, 75 and 77. QES gives 0.55–0.82, about the approach flow (0.575 at 2 m) or more.
3. **At 45° production is right by accident.**
   - Its reversed tangent makes the along-street flow at these probes run both ways and nearly cancel: mean speed 0.126, about 0.37× what the thermistors read.
   - The operator H(|U|) = √(|U|² + 0.0667) cannot read below 0.258, so it lifts these near-zero speeds to 0.294 and turns them into hits.
   - The signed tangent gives a mean speed of 0.38, about 1.11× the thermistor reading, which the floor turns into 0.46 (1.37×).
4. **The floor is a mean, not a property of these streets.** It was fitted as the average of thermistor² − vector² over the 33 split-fibre points at 0°. Point by point that difference runs from −0.010 to 0.194. At the narrow-street probes 1 and 3 it is 0.006 and 0.001: there the thermistor reads the mean speed.
5. **The phase 3 verdict at D depends on the operator.**

   | View of the thermistor rows | 8 probes at 45°: production → signed hits | Package benefit (D, E before, E after) 2 m | 1 m |
   |---|---|---|---|
   | H(\|U\|), constant floor (declared) | 3 → 1 | Δq −0.004 [−0.013, +0.003], fail | −0.011 [−0.021, −0.003], fail |
   | Raw mean-vector K | 1 → 6 | **+0.014 [+0.005, +0.023], pass** | **+0.012 [+0.001, +0.023], pass** |
   | √(\|U\|² + 2k), QES's own turbulence | 3 → 5 | +0.002 [−0.006, +0.010], fail; \|bias\| −0.008 | +0.001 [−0.008, +0.010], fail; \|bias\| −0.005 |

   On the D row alone the package's Δq is −0.015 through the floor and +0.030 [+0.010, +0.054] on raw K (2 m).
6. **The literature profile points at the real defect.** The Wang / Maison (2022a) along-street profile for a 10 m × 10 m street, with no adjustment, gives 0.31 at 0°, 0.40 at 22.5° and 0.39 at 45° (U_H = the approach flow at QES's reference cell, 0.666). QES gives 0.55–0.82 at 0°. At 45° the profile equals what the signed tangent already writes (0.385). The large error at these probes is the missing slowdown in streets more nearly parallel to the wind, where QES detects no canyon. That is phase 5 territory.

The declared phase 3 verdict stands: the package fails. What changes is the reason. The failure does not show that the signed tangent is too fast at 45°. It shows that the gate's thermistor operator rewards the near-zero speeds of the reversed tangent in these sheltered streets.

## 1. The streets

Case D blocks are 40 m × 40 m and 10 m tall, in rows at y = −70…−30, −20…20 and 30…70, so the x-running streets between rows are 10 m wide. Probes 1 and 3 are at (−55, 25) and (−45, 25), probes 2 and 4 at y = −25, and probes 75–78 at x = 55 and 65 in the same two streets. All are at 2 m.

The wind directions map to meteorological 270°, 247.5° and 225°: at 0° the wind blows along +x, down these streets. At 0° the thermistor values at probes 2, 4, 76 and 78 are mirrored copies of 1, 3, 75 and 77, so 0° has four independent probes here.

## 2. Velocity at 45° (mean of the 8 probes, U_H units)

| Arm | u (along street) | v (across) | w | \|U\| | H(\|U\|) | Measured thermistor |
|---|---|---|---|---|---|---|
| Production, 2 m | −0.004 | −0.036 | +0.020 | 0.126 | 0.294 | 0.341 |
| Signed, 2 m | +0.374 | −0.029 | +0.021 | 0.380 | 0.463 | 0.341 |
| Package, 2 m | +0.377 | −0.034 | +0.008 | 0.387 | 0.468 | 0.341 |
| Package, 1 m | +0.380 | −0.021 | +0.011 | 0.389 | 0.470 | 0.341 |

- **Production:** the along-street flow cancels, with per-probe u ranging from −0.19 to +0.16.
- **Signed:** the along-street part is the canyon model's own value, U_ref · cos 45° · ln(z/z0)/ln(z_ref/z0) = 0.666 × 0.707 × 0.82 ≈ 0.385. The pressure solve leaves it nearly unchanged. Cross-street and vertical parts are small.

## 3. The thermistor floor at the split-fibre points (0°)

| Probe | Thermistor | Split-fibre \|U\| | Local thermistor² − \|U\|² |
|---|---|---|---|
| 1 | 0.195 | 0.177 | 0.006 |
| 3 | 0.197 | 0.194 | 0.001 |
| 75 | 0.450 | 0.302 | 0.111 |
| 77 | 0.450 | 0.189 | 0.167 |
| All 33 points | | | −0.010 to 0.194, median 0.065; the constant is their mean, 0.0667 |

The floor stands in for turbulence, and turbulence varies along these streets. At the upwind end of the streets (probes 1, 3) the thermistor reads the mean speed. Downstream of the open space around the tower (75, 77) it reads well above it. A constant floor is unbiased over the 33 points by construction, but at any one point it can be wrong by a factor of 30. Where a model's mean speed is near zero, the floor alone decides whether that point scores a hit.

## 4. What the literature profile gives in these streets

Along-street speed at 2 m from Maison et al. (2022a, eq. 18–28): H = W = 10 m, z0s = 0.001 m (QES's `wall_roughness`), U_H = 0.666, no adjustment.

| Angle | Wang / Maison | QES (mean speed at the probes) | Measured |
|---|---|---|---|
| 0° | 0.31 | 0.55–0.82 (probes 1, 3, 75, 77) | 0.18–0.30 split-fibre \|U\|; thermistor 0.19–0.45 |
| 22.5° | 0.40 | 0.50 through the thermistor operator | thermistor 0.32 |
| 45° | 0.39 | 0.38 signed | thermistor 0.34 |

The profile's along-street slowdown is strongest when the wind runs along the street. That matches where QES is most wrong (2–3× at 0°), and it moves QES most of the way to the measurements there. QES applies nothing at 0° and 22.5° in these streets because its canyon search runs along the wind and finds no facing wall. At 45° the profile and the signed tangent agree, and the remaining difference to the thermistors (0.38 against 0.34, 1.11×) is inside the hit tolerance wherever the local floor is near zero, as at probes 1 and 3.

## What this means

- **For phase 3:** the rule was declared and is not changed after the fact; the package fails. This diagnosis shows the failure rests on the constant instrument floor at 8 sheltered probes, not on evidence against the signed tangent. On raw mean speed the package would pass at both spacings. On QES's own √(|U|² + 2k) it is level, with |bias| better.
- **For the thermistor operator:** the constant floor is a weak instrument model in sheltered, low-turbulence spots. It hides near-zero mean speeds. A floor that varies with local turbulence would be physically better; QES's own k (the √(|U|² + 2k) row, already gated) is one choice. Changing the operator is a gate change. Declared now, it would apply from the next model change on.
- **For the model:** the big error at these probes is the missing slowdown in streets nearly parallel to the wind (2–3× at 0°, 1.6× at 22.5°). That needs canyon detection at all angles (phase 5) plus the Wang / Maison along-street profile, gated together.

## Reproduce

```
.venv/bin/python dtcc-sim-comparison/package_gate.py campaign   # if the phase 3 records are missing
.venv/bin/python dtcc-sim-comparison/case_d45_excess.py
```

Output: `dtcc-sim-comparison/output/case-d45-excess/summary.json`.

## Decision, 2026-12-19

The constant floor stays the gated conversion. A declared **operator check** is added for future gates: every thermistor verdict is also taken on √(|U|² + 2k) with QES's own k, and a verdict that differs between the two is reported as operator-dependent and referred with both views (`aij/gates.py: operator_check`, `docs/validation.md`). QES's k was not made the gated conversion because it is 0.3–0.4× the measured k at the split-fibre points and barely correlated with it (r ≈ 0.1). With measured k, √(|U|² + 2k) reads the thermistors best (r 0.95, 91 % hits, against 0.87 and 76 % for the floor).

Applied to the phase 3 records, without changing that verdict: package and signed are consistent (both views fail). The closed-loop arm alone is operator-dependent at 2 m (benefit +0.003 [0.000, +0.006] through the floor, +0.008 [+0.001, +0.016] on √(|U|² + 2k)) and fails both views at 1 m.
