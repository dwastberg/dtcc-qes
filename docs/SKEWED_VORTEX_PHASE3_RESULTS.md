# Street canyon package: phase 3, the AIJ gate

2026-12-19. Plan: [SKEWED_VORTEX_PLAN.md](SKEWED_VORTEX_PLAN.md) revision 3, phase 3. The campaign and its gates were declared in the plan ("Campaign declared 2026-12-19") before any run. Integrated build (`457d79f0…`, branch `feature/canyon-package`, harness fingerprint `53f7e128…`).

## Summary

**The package does not pass. By the declared rule it does not go to phase 4, and the default stays legacy.**

- **No harm anywhere.** No arm harms any gated score at either spacing: mean speed, turbulence-sensitive rows or windy tails, on held-out A, B and C or on development D and E.
- **No benefit.** The package's mean Δq over the development rows (D thermistor, E before, E after) is slightly negative at both spacings, and its interval lies below zero at 1 m:

  | Arm | 2 m mean Δq [95 %] | 1 m mean Δq [95 %] | Mean Δ\|bias\| 2 m / 1 m | Verdict |
  |---|---|---|---|---|
  | Package (signed + closed_loop_v1) | −0.004 [−0.012, +0.003] | −0.011 [−0.020, −0.002] | +0.004 / +0.004 | fail: no benefit |
  | Signed + legacy circulation | −0.007 [−0.016, +0.000] | −0.012 [−0.021, −0.004] | +0.005 / +0.005 | fail: no benefit |
  | Original tangent + closed_loop_v1 | +0.003 [+0.000, +0.006] | +0.002 [−0.001, +0.004] | −0.002 / −0.001 | fail: interval not above zero (never a candidate) |

- **Attribution: the tangent costs the benefit; the circulation earns what there is.**
  - **The signed tangent** lowers speed hit rates on development data. Case D 45° loses 3 of 66 hits at 2 m and 4 at 1 m (the phase 2 probes). Case E gets slightly faster: |bias| +0.003 in both states and at both spacings, with intervals excluding zero but far below the 0.02 margin. E is already too fast (instrument bias +0.21 before, +0.11 after). On held-out C it changes almost nothing.
  - **The circulation** improves held-out C clearly and E's correlation, and leaves D's thermistors unchanged. On its own it misses the benefit rule narrowly (2 m interval starts at 0.000). It is never a default candidate (phase 0: with the original tangent it moves directions away from dtcc-sim).
- **The plan's fallback does not apply.** The plan made signed + legacy a candidate if the package failed *because of the circulation*. It fails because of the tangent, and signed + legacy fails the same rule.
- **What the AIJ data can and cannot judge.** The AIJ cases measure speed, except Case D's 33 split-fibre probes at 0°, where the tangent changes nothing. The tangent's case rests on direction (phase 0: street core direction error 129° → 8°), which AIJ cannot score. AIJ says only that the tangent costs a little speed accuracy and harms nothing beyond the margins.

## Gate results

Revised gates (`validation/aij/gates.py`): paired bootstrap over probes, 2,000 resamples, seed 20261204; margins q and R 0.03, |bias| 0.02, tail 0.03, slow share 0.05.

- **Harm:** 0 for every arm at both spacings.
- **Not resolvable** (interval wider than the margin; reported, not gated): package 7, signed 1, closed 6. None is significant beyond its margin.
  - D split fibre q −0.061 [−0.152, 0.000], package and closed, both spacings: probes 15 and 31 (below).
  - C 1H |bias| −0.023 [−0.029, +0.023], package and closed: an improvement with a wide interval.
  - E √(|U|² + 2k) R +0.036 to +0.054 at 2 m, package and closed: improvements.
  - D √(|U|² + 2k) slow share at 1 m, package and signed: point change 0.000.
- **A and B are bitwise identical to production** in every arm (K, U, W and k), as expected: they have no canyons.

Selected development rows (Δ against production; intervals in [gates.csv](../dtcc-sim-comparison/output/package-gate/gates.csv)):

| Row | Spacing | Package Δq | Package ΔR | Signed Δq | Signed Δ\|bias\| | Closed Δq | Closed ΔR |
|---|---|---|---|---|---|---|---|
| D thermistor (instrument) | 2 m | −0.015 | −0.009 | −0.015 | +0.008 | 0.000 | −0.001 |
| D thermistor (instrument) | 1 m | −0.020 | −0.009 | −0.020 | +0.008 | 0.000 | −0.001 |
| E before (instrument) | 2 m | 0.000 | +0.017 | −0.004 | +0.003 | +0.004 | +0.010 |
| E before (instrument) | 1 m | −0.010 | +0.004 | −0.007 | +0.004 | +0.002 | +0.003 |
| E after (instrument) | 2 m | +0.002 | +0.014 | −0.002 | +0.003 | +0.004 | +0.011 |
| E after (instrument) | 1 m | −0.002 | +0.007 | −0.009 | +0.004 | +0.003 | +0.006 |
| E before √(\|U\|² + 2k) | 2 m | +0.003 | +0.054 | +0.001 | +0.002 | +0.011 | +0.051 |
| E after √(\|U\|² + 2k) | 2 m | −0.002 | +0.036 | −0.007 | +0.003 | +0.009 | +0.040 |

## Held-out C (mean-vector speed)

| Height | Spacing | Production q / R | Package q / R | Signed q / R | Closed q / R |
|---|---|---|---|---|---|
| 0H | 2 m | 0.358 / 0.528 | 0.378 / 0.527 | 0.358 / 0.528 | 0.378 / 0.527 |
| 1H | 2 m | 0.306 / 0.401 | **0.314 / 0.440** | 0.306 / 0.401 | 0.314 / 0.440 |
| 2H | 2 m | 0.300 / 0.199 | 0.328 / 0.205 | 0.294 / 0.197 | 0.333 / 0.209 |
| 0H | 1 m | 0.361 / 0.523 | 0.375 / 0.522 | 0.361 / 0.523 | 0.375 / 0.522 |
| 1H | 1 m | 0.311 / 0.390 | **0.317 / 0.429** | 0.311 / 0.390 | 0.317 / 0.429 |
| 2H | 1 m | 0.294 / 0.202 | 0.336 / 0.207 | 0.297 / 0.201 | 0.333 / 0.211 |

Through the thermistor operator (the gated row) the package gains Δq +0.025/+0.058/+0.017 at 0H/1H/2H on 2 m and +0.028/+0.061/+0.022 on 1 m; at 1H the R gain is +0.038 and +0.037 with intervals above zero. This reproduces the pre-phase-0 C evidence on the integrated build at both spacings. The tangent leaves C almost unchanged.

## Case D

Thermistor hits per angle, through the instrument operator (66 probes each):

| Spacing | Angle | Production | Package | Signed | Closed |
|---|---|---|---|---|---|
| 2 m | 0° | 30 | 30 | 30 | 30 |
| 2 m | 22.5° | 32 | 32 | 32 | 32 |
| 2 m | 45° | 29, R 0.570 | 26, R 0.505 | 26, R 0.507 | 29, R 0.569 |
| 1 m | 0° | 29 | 29 | 29 | 29 |
| 1 m | 22.5° | 37 | 37 | 37 | 37 |
| 1 m | 45° | 33, R 0.568 | 29, R 0.503 | 29, R 0.505 | 33, R 0.568 |

The 45° loss is the one explained in [phase 2](SKEWED_VORTEX_PHASE2_RESULTS.md): 8 probes in two detected canyons, where the signed along-street flow has the right pattern but is 36 % too fast.

Split fibre at 0° (33 probes; a direction hit is an angle error of at most 30°; a sign counts where the measured component is at least 0.05 U_H):

| Spacing | Arm | Direction hits | Speed hits | u sign | v sign |
|---|---|---|---|---|---|
| 2 m | production / signed | 15 | 10 | 21/29 | 13/25 |
| 2 m | package / closed | 15 | 8 | 20/29 | 13/25 |
| 1 m | production / signed | 15 | 8 | 21/29 | 13/25 |
| 1 m | package / closed | 15 | 6 | 19/29 | 13/25 |

The tangent changes nothing at 0°. The circulation changes three probes:

- **Probe 15** (measured u −0.052, v +0.182, speed 0.204 U_H): the circulation reverses u (−0.040 → +0.014 at 2 m, −0.027 → +0.019 at 1 m) and slows the probe to 0.139 U_H, so it loses its speed hit and u sign. Its direction error grows from 3° to 22° (2 m), still a hit. This is the reversal recorded in the earlier vortex checks.
- **Probe 31** (measured 0.603): 0.754 → 0.757 U_H against a tolerance edge of 0.754. A marginal loss.
- **Probe 5, 1 m only:** u −0.031 → +0.004 (measured −0.061); the direction error improves from 21° to 14°.

## Other evidence the plan asked to publish

- **Phase 0 verdicts on the integrated build:** carried over. Phase 1 showed the integrated build bit-identical to the prototype on all 8 phase 0 cases ([phase 1](SKEWED_VORTEX_PHASE1_RESULTS.md)).
- **Comfort-map rims, runtime and memory:** phase 1's comfort and cost checks. No new rims; open-ground steps fall in all 16 directions; +240 MiB per worker on the demo.
- **AIJ cost in this campaign** (solver wall time recorded by the harness, 46 runs per arm):

  | Spacing | Production | Package | Signed | Closed |
  |---|---|---|---|---|
  | 2 m total | 153 s | 148 s | 157 s | 157 s |
  | 1 m total | 257 s | 263 s | 258 s | 262 s |
  | 1 m peak memory | 5.85 GiB | 6.00 GiB | 5.84 GiB | 6.01 GiB |

  All 368 runs converged under the velocity stop rule.

## What this leaves

The declared rule is a speed-accuracy benefit on D and E. The package meets every no-harm condition but not that one, because the tangent trades a little speed accuracy for direction accuracy that AIJ does not measure. The open choices are the user's:

1. **Gate an along-street attenuation with the package.** This is phase 2's candidate third setting: a canopy-type attenuation of the along-street component, with its constant taken from the literature and declared before scoring. It targets the mechanism found here (signed along-street flow too fast at D 45°, E slightly faster). The tension: dtcc-sim shows no such deceleration at pedestrian height in the street core (QES/dtcc-sim speed ratio 1.05 with the signed tangent, phase 0), and C, the held-out case, barely responds to the tangent, so a confirmation would rest mostly on development data.
2. **Keep legacy as the default.** The package stays an opt-in research setting. It is implemented, tested and costs little.
3. **Revisit the rule for direction-only corrections.** For example, accept no-harm on AIJ plus robust dtcc-sim direction gains. This changes a rule after seeing results, so it would need to be declared as a new rule and applied from the next change on.

## Reproduce

```
.venv/bin/python dtcc-sim-comparison/package_gate.py campaign   # 368 runs, about 30 min on an M4 Pro
.venv/bin/python dtcc-sim-comparison/package_gate.py report
```

Outputs in `dtcc-sim-comparison/output/package-gate/`: `runs/<arm>/<case>/`, `report.md`, `gates.csv`, `benefit.csv`, `d-angles.csv`, `d-split-fibre.csv`, `c-heights.csv`, `identical.csv`, `cost.csv` and `campaign.log`.
