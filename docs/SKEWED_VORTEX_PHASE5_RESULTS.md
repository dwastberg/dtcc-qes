# Phase 5 AIJ campaign: results

2026-12-19. This is the campaign declared in the [plan](SKEWED_VORTEX_PLAN.md#phase-5-declared-2026-12-19-before-any-run), run on the [implemented build](SKEWED_VORTEX_PHASE5_IMPLEMENTATION.md) (native identity `b4e6779b`):

- 4 arms × 2 spacings × 46 runs = 368 runs, all converged;
- converged settings (velocity stop, grid relaxation, 20,000-iteration cap);
- the revised gates plus the operator check.

Script: `PACKAGE_GATE_PHASE=5 package_gate.py`. Output: `dtcc-sim-comparison/output/phase5-gate/`.

## Summary

**The phase 5 package fails:**

- It does **harm on held-out Case C**: |bias| at 0H, at both spacings, in both the mean-speed and the √(|U|² + 2k) rows.
- It **fails the development benefit**: mean Δq −0.010 [−0.027, +0.007] at 2 m and −0.021 [−0.039, −0.003] at 1 m, with |bias| worse by 0.007.
- The operator check finds the package's verdicts consistent under both thermistor views.
- Production stays the default. No constant is revised.

**What it does:**

- It reduces the over-speed it was built for, but only partly. At D 0°, in the 8 narrow-street probes, the mean speed falls from 0.654 to 0.483 U_H, against 0.18–0.30 measured by the split fibre. D 0° improves: 30 → 33 hits, R 0.640 → 0.699, bias +0.094 → +0.072.
- It also makes the flow faster wherever the new search adds canyons in place of building wakes. Case E's bias rises (+0.208 → +0.218 before, +0.113 → +0.124 after) and its hits fall (251 → 231, 474 → 455).
- Held-out C becomes faster at every height:
  - 0H bias +0.003 → +0.049;
  - R falls at 1H (0.401 → 0.253) and 2H (0.199 → 0.108);
  - q rises at 1H and 2H (0.306 → 0.422, 0.300 → 0.361).

**Attribution:**

- **The search arm** carries the harm: C 0H |bias| at 2 m, and E-before R on √(|U|² + 2k) at 1 m, which is operator-dependent. It also fails the benefit (Δq −0.017 / −0.026, both intervals below zero).
- **The profile:**
  - added to the search, it takes back part of the over-speed (C 0H bias +0.083 → +0.049; D 0° narrow streets 0.636 → 0.483);
  - on its own it changes almost nothing (Δq +0.000 / +0.001), as expected, because legacy detects only canyons at φ ≥ 45°.
- A and B are bitwise identical in every arm.

## Where the extra speed comes from

Mean |U| / U_ref at 2 m, package (and search alone) minus production, split by whether a probe newly lies within 2 m of a canyon cell under `street_axis_v1`:

| Case | Probes newly near a canyon | Change | Other probes | Change |
|---|---|---|---|---|
| E (16 directions × 2 states) | 331 | +0.056 (search +0.069) | 2,229 | +0.008 (+0.008) |
| C (every state and angle) | 469 | +0.002 (+0.077) | 611 | +0.107 (+0.153) |
| D (3 angles) | 56 | −0.021 (+0.010) | 178 | +0.017 (+0.019) |

The canyon model writes the along-street wind as the reference wind above the street, times cos φ and a height factor, and it overwrites whatever the wake model wrote there. With the legacy search, canyons are found only where the wind crosses the street, and the cavity there is the canyon. At oblique and parallel angles the new search puts canyon flow into space the wake model had slowed. In E that space is mostly near the new canyons. In C, an array of blocks, the faster channels change the solved field across the array.

The profile slows only the along-street part, by its own factor. It does not restore the wake's shelter.

## Case D

| Angle | Production hits / R | Package hits / R | 8 narrow-street probes, mean speed: production → package (measured thermistor) |
|---|---|---|---|
| 0°, 2 m | 30 / 0.640 | 33 / 0.699 | 0.654 → 0.483 (0.323) |
| 22.5°, 2 m | 32 / 0.543 | 31 / 0.536 | 0.414 → 0.427 (0.320) |
| 45°, 2 m | 29 / 0.570 | 27 / 0.481 | 0.126 → 0.415 (0.341) |
| 0°, 1 m | 29 / 0.640 | 31 / 0.699 | 0.653 → 0.478 |
| 22.5°, 1 m | 37 / 0.573 | 36 / 0.575 | 0.409 → 0.423 |
| 45°, 1 m | 33 / 0.568 | 27 / 0.467 | 0.125 → 0.406 |

- **0°:** the written along-street speed (0.31 U_H, traced) rises to 0.48 in the solved field. The pressure solve and the sidewall cells beside the walls add speed.
- **22.5°:** the gain at the probes is lost. The mean speed there does not fall, because the reference wind was already the weaker local one, and the search adds canyon flow elsewhere.
- **45°:** the phase 3 result repeats. The signed along-street flow replaces production's cancelling flow, and the constant floor counts the cancelled flow as hits.

## What this leaves

The plan's decision rule is met: the package is not a default candidate. The settings stay experimental and opt-in, and `profile` alone is never a candidate.

The dtcc-sim held-out runs are no longer needed for this decision. They would only inform a later design.

A redesign would be new work, not a revision of this package. The obvious one is a canyon model in oblique and parallel streets that only slows the along-street flow already there, for example the profile as an upper bound, and keeps the wake's shelter. This campaign has now shown held-out C's response to canyon flow at oblique angles. A design built on that finding should be judged on new held-out data (dtcc-sim, or another AIJ-type case), not on C alone.

## Reproduce

```
PACKAGE_GATE_PHASE=5 .venv/bin/python dtcc-sim-comparison/package_gate.py campaign
PACKAGE_GATE_PHASE=5 .venv/bin/python dtcc-sim-comparison/package_gate.py report
```
