# How vortex strength changes with height

**Recommendation. Keep the production solver unchanged.** In the southeast streets, the closest match to dtcc-sim was a signed along-street projection and a vortex that starts at 50% strength and decreases linearly to zero at the canyon top. This improves the match most at pedestrian height. It still produces excess southward flow at 10 m and worsens direction at several AIJ Case D probes.

## What was tested

All experiments used a copy of QES b9b45ac compiled in a temporary directory. In the [existing canyon calculation](../src/qes_core/winds/StreetCanyon.cpp#L232), the reference cell is one cell above the highest qualifying level. I used the lower face of that cell as the local canyon height H above flat ground. The profiles act on the imposed velocity at the dimensionless height η = z/H. They leave the roof reference, geometry, masks and mass-conservation solver unchanged.

| Profile | Fraction of the imposed vortex retained | Depth average |
|---|---|---:|
| Full | 1 | 100% |
| Linear | 1 − η | 50% |
| Shelf | Full below 0.25H, smooth decline to zero at 0.75H | 50% |
| Early cutoff | max(0, 1 − η/0.6) | 30% |
| Half-linear | 0.5 × (1 − η) | 25% |

The shelf uses 1 − 3t² + 2t³, with t = 2η − 0.5 clipped to [0, 1]. Each taper multiplies both horizontal return flow and vertical circulation at the corresponding staggered face elevations. The vertical component uses the face height, while the horizontal components use the layer centre. All profiles were tested with the original and [signed](SIGN_CHECK.md) tangents. The depth averages describe the continuous scale factor, not the solved wind or its kinetic energy.

I added the half-linear profile after the first demo runs to test redistribution at the same depth-average strength as the earlier fixed 25% result. Its performance on this demo is exploratory. Linear and shelf have matching fixed 50% controls. The early cutoff has no exact match in the previous fixed sweep.

## Why weakening flow aloft can strengthen it near the ground

In the two-building test the blocks are 16 m tall and 20 m apart. The inflow is 30° north of east. All 14 solves converged. The test checks the six velocity faces of each of 480 central cells against an independent calculation using their physical heights. The along-street velocity stayed unchanged before mass conservation at each fixed sign. The cross-street and vertical velocities matched the expected multipliers to within 0.000002 m/s.

| Signed case | At 1.75 m just before the solve | At 1.75 m after | At 10 m just before | At 10 m after |
|---|---:|---:|---:|---:|
| Full | −4.775 | −1.199 | −4.775 | −0.939 |
| Linear | −4.253 | −1.696 | −1.791 | +0.252 |
| Fixed 25% | −1.194 | −0.233 | −1.194 | −0.082 |
| Half-linear | −2.126 | −0.804 | −0.895 | +0.228 |

Numbers are mean eastward velocity in m/s. The trace isolates the change between the last construction stage and the mass-conservation correction. With the linear taper, the near-ground velocity starts less negative than full strength but ends more negative. The correction couples heights. Interpolating the best fixed strength at each height cannot predict the final result.

## Flat LOD1 demo

The analysis uses the same bounds, matched profile, 1 m QES grid and dtcc-sim export as the [fixed-strength study](VORTEX_CHECK.md). It resampled the existing tetrahedral field without running dtcc-sim. All 14 demo runs converged, and the six full, fixed 50% and fixed 25% fields reproduced their saved samples exactly. There are 854 shared gap points at 1.75 m and 872 each at 5 and 10 m.

### Vector agreement

Horizontal vector RMSE in m/s includes calm points. The pooled error takes the square root after averaging the three plane mean squared errors with equal weights.

| Profile | Original, gaps pooled | Signed, gaps pooled | Signed 1.75 m | Signed 5 m | Signed 10 m | Signed whole area pooled |
|---|---:|---:|---:|---:|---:|---:|
| Full | 2.345 | 1.578 | 1.245 | 1.437 | 1.963 | 1.411 |
| Fixed 50% | 1.928 | 1.062 | 0.841 | 0.966 | 1.320 | 1.368 |
| Linear | 2.007 | 1.162 | 1.261 | 1.115 | 1.102 | 1.374 |
| Shelf | 2.175 | 1.421 | 1.469 | 1.598 | 1.162 | 1.393 |
| Early cutoff | 1.940 | 1.125 | 1.252 | 0.967 | 1.139 | 1.370 |
| Fixed 25% | 1.837 | 0.996 | 0.944 | 0.941 | 1.096 | 1.363 |
| Half-linear | 1.810 | **0.922** | **0.797** | **0.927** | **1.027** | **1.359** |

At equal mean strength, signed half-linear reduced gap RMSE by 7.5% relative to signed fixed 25%. The whole-area improvement was only 0.3%. Outside the gaps, the change was below 0.001 m/s. At the higher 50% mean strength, both the linear and shelf tapers increased pooled gap error relative to a constant multiplier.

![Imposed height profiles, mean cross-street velocities and vector errors](output/height-vortex/profiles.png)

### What changed in the gaps

The cross-street axis is perpendicular to each downstream west wall, positive toward that wall. Along-street is positive toward the south end. With signed half-linear, mean cross-street velocities at 1.75, 5 and 10 m were −0.801, −0.435 and −0.003 m/s. The dtcc-sim values were −0.893, −0.591 and +0.066. At 10 m the mean along-street velocity was still +1.549 m/s versus +0.903 in dtcc-sim.

At the original 10 m probe (320020, 6397842), the horizontal vector changed from (−1.900, +0.319) to (+0.430, −1.640) m/s. The dtcc-sim vector is (+0.635, −0.999). On the same 592 moving gap points at 10 m, the median absolute direction difference was 123.1° for the production control, 16.2° for signed fixed 25% and 11.8° for signed half-linear. The half-linear profile with the original tangent gave 164.4°. All 14 QES variants and dtcc-sim must reach 0.5 m/s to enter this direction comparison.

| 10 m westward fraction, including calm | West gap | Middle gap | East gap | Combined |
|---|---:|---:|---:|---:|
| dtcc-sim | 57.1% | 6.6% | 0.9% | 19.2% |
| Signed fixed 25% | 42.5% | 23.4% | 13.6% | 25.3% |
| Signed linear | 28.6% | 18.2% | 9.8% | 18.1% |
| Signed half-linear | 22.6% | 9.6% | 6.0% | 12.0% |

The middle and east gaps benefit most at 10 m. Half-linear underestimates westward flow in the west gap and slightly increases its vector error from 1.071 to 1.073 m/s. At 1.75 m it improves vector error in all three gaps relative to signed fixed 25%.

![Horizontal velocity at the three demo heights](output/height-vortex/flow.png)

## AIJ wind-tunnel checks

### Case D directions

I ran all three Case D inflows with the current velocity stopping rule on both 2 m and 1 m grids. All 60 runs converged. The 33 measured split-fibre vectors cover the 0° inflow only. Both sign conventions give the same directional results at the precision below. The table uses the signed variants and the original full-strength control.

| Profile | Median error at 2 m | Within 30° at 2 m | Median error at 1 m | Within 30° at 1 m |
|---|---:|---:|---:|---:|
| Full | 40.4° | 15 | 41.0° | 15 |
| Fixed 50% | 40.4° | 13 | 42.5° | 12 |
| Linear | 40.4° | 15 | 41.0° | 15 |
| Shelf | 40.4° | 14 | 41.0° | 15 |
| Early cutoff | 40.4° | 15 | 41.0° | 14 |
| Fixed 25% | 53.6° | 12 | 56.1° | 12 |
| Half-linear | 40.4° | 12 | 45.2° | 12 |

The nearly unchanged 2 m median hides three lost hits. At both resolutions, probes 5, 6 and 15 move outside 30° under half-linear. The mean direction error across all 33 probes rises from 64.4° to 67.0° at 2 m and from 65.2° to 68.0° at 1 m. The 1 m normalized horizontal vector RMSE rises from 0.330 to 0.332. These are descriptive checks, separate from the formal speed criteria.

| Previously identified probe | 2 m full → half-linear | 1 m full → half-linear |
|---|---:|---:|
| 5 | 27.1° → 40.4° | 21.3° → 45.2° |
| 6 | 20.7° → 33.6° | 22.6° → 35.4° |
| 15 | 3.3° → 34.4° | 7.4° → 38.6° |
| 16 | 82.9° → 103.8° | 84.6° → 103.3° |

The linear profile preserves the overall count at both resolutions, yet the 1 m error at probe 5 improves to 0.6° while probe 15 worsens to 16.8°. The thermistor hit count across the three inflows is insensitive to the tested height profiles. Original and signed respectively give 91 and 88 hits out of 198 at 2 m, then 99 and 95 at 1 m. The oblique measurements constrain speed only.

At probe 15 on the 1 m grid, the measured eastward velocity divided by the reference speed is −0.052. Signed full strength predicts −0.027. Signed half-linear predicts +0.063. The angular deterioration corresponds to a real reversal in the predicted eastward component.

### Historical speed campaign

I used the [repository criteria](../docs/validation.md#acceptance-gates-for-model-changes), with the instrument correction for thermistors. A speed ratio is a hit within 25% of the observation or within 0.05 in speed ratio. The development score weights D thermistor, E before and E after equally. The paired bootstrap uses 2,000 resamples over probes, retaining every direction for each selected probe. Intervals are per comparison, without adjustment for testing multiple candidate profiles.

All 46 configurations at 2 m, including all 16 directions in both E states, ran under each of ten settings. All 460 historical runs reached the 2,000-iteration cap without satisfying the multiplier-change tolerance. These are matched screening results. The 60 velocity-rule runs above address convergence for D only. The 46 production controls reproduced the archived AIJ velocities exactly. Across both campaigns all 104 full-strength controls reproduced the prior fixed study’s probe data, including both sign conventions.

Changes are **percentage points relative to the original full-strength control**. Brackets give 95% intervals.

| Profile | Original tangent | Signed tangent |
|---|---:|---:|
| Full | Baseline | −0.739 [−1.587, +0.037] |
| Linear | +0.104 [−0.052, +0.286] | −0.661 [−1.521, +0.098] |
| Shelf | +0.078 [−0.078, +0.260] | −0.609 [−1.465, +0.156] |
| Early cutoff | +0.208 [−0.026, +0.469] | −0.427 [−1.292, +0.365] |
| Half-linear | +0.156 [−0.078, +0.417] | −0.479 [−1.301, +0.287] |

**None passed the development benefit test.** Every interval includes zero. No variant triggered a formal harm finding for speed hit rate, correlation, absolute bias or either windy-tail metric. Ten individual changes were too uncertain to judge. These criteria do not cover the Case D direction errors.

- Compared with signed fixed 25%, signed half-linear gained just 0.026 percentage points [0.000, +0.078]. The original tangent lost 0.104 points [−0.209, −0.026] at the same matched strength. A lower demo error does not imply a corresponding AIJ gain.
- The largest gain versus the production control was the original early cutoff. It added eight hits across the two Case E states. With the signed projection, the same cutoff improved the score by 0.313 points over signed full strength but remained below the production control.
- The isolated controls A and B were unchanged. In held-out C at 1H, half-linear increased hits from 130 to 154 out of 360 with either tangent. Case C is excluded from selection by the existing validation protocol.

![Historical AIJ hit rates and Case D direction checks](output/height-vortex/aij.png)

## Interpretation

The height distribution matters, even when the average strength stays fixed. The signed half-linear profile is a useful candidate for a separate validation case. A general change would require stronger evidence. In particular, the good 10 m cross-street average masks a poor match in the west gap and an along-street speed excess. Oblique vector measurements at several relative heights could distinguish a height-profile problem from an excessive tangential speed. The current AIJ thermistors cannot do that.

## Reproduction

The [comparison driver](vortex_check.py) uses the [experimental height profiles](height_vortex.py) and the existing isolated build helper. It uses only the local comparison data, QES build dependencies and the AIJ validation directory from develop (d7636fc here). From the repository root, run

```sh
.venv/bin/python dtcc-sim-comparison/vortex_check.py study --height --validation-dir .worktrees/openfoam-slope/validation
```

The optional matched AIJ tables use the earlier [fixed-strength campaign](VORTEX_CHECK.md) after checking both full-strength controls for identical probe data. Without that archive, run the same command without `--height` first to reproduce those tables. The demo recomputes its fixed controls. Use the same height option with `score` to rescore cached runs or `plot` to regenerate the figures.

- [Ideal canyon traces](output/height-vortex/ideal.csv), [demo by height and gap](output/height-vortex/demo.csv), [pooled errors](output/height-vortex/pooled.csv), [street components](output/height-vortex/components.csv) and [original probe](output/height-vortex/probe.csv).
- [AIJ speed scores](output/height-vortex/2m-scores.csv), [development benefits](output/height-vortex/2m-benefit.csv) and [matched fixed controls](output/height-vortex/2m-matched.csv).
- [Converged Case D angles](output/height-vortex/velocity-d-angles.csv), [individual probe vectors](output/height-vortex/velocity-d-vectors.csv) and [matched direction checks](output/height-vortex/velocity-d-matched.csv).

In the CSVs, the scale column holds either a profile name or a constant fraction. In the ideal traces, the tall_buildings row is the final stage before projection. The direction columns in the inflow breakdown are meteorological. The AIJ tables above use the wind-tunnel inflow labels.
