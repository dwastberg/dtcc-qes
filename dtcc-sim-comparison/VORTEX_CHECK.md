# Cross-street circulation in QES

The southeast streets need two separate checks. Does the wind go the right way **along** the wall? How strongly does it circulate **across** the street? Reducing circulation without correcting the along-street sign can improve the speed comparison while making the direction worse.

## Experiment

I tested the original and [signed along-street projection](SIGN_CHECK.md) at 100%, 75%, 50%, 25% and 0% of the original cross-street amplitude. The control is the original projection at 100%. The scale multiplies the magnitude used by both the horizontal and vertical vortex terms. At 0% the canyon still writes the along-street component, labels the cells and participates in the subsequent mass-conservation solve.

The test used [the existing temporary build](canyon_components.py) of QES b9b45ac. All variants used the same binary. The production source and installed extension were unchanged.

### How the imposed flow differs from the solved flow

[StreetCanyon.cpp](../src/qes_core/winds/StreetCanyon.cpp#L488) uses the wind above the canyon as its reference. It applies a log-height factor to the tangent. The horizontal cross-street return flow instead follows a parabola across the gap, with amplitude proportional to the magnitude of the reference wind normal to the wall. There is no explicit height decay in that horizontal term. The [vertical velocities](../src/qes_core/winds/StreetCanyon.cpp#L577) use the same cross-street magnitude. The reference cell, wall match and final mass-conservation step can all affect the resulting vertical profile.

In the 20 m north–south street between two 16 m high blocks with wind turning 30° north of east, I checked all six native velocity faces of 480 central cells. At each of the ten settings the horizontal cross-street and vertical velocities scaled as requested to within 0.000002 m/s, while the along-street component was unchanged at a fixed sign. All runs converged.

| Signed tangent, 10 m | Imposed cross-street | Solved cross-street | Solved along-street |
|---|---:|---:|---:|
| 100% | −4.813 | −0.939 | +2.696 |
| 50% | −2.406 | −0.368 | +2.698 |
| 25% | −1.203 | −0.082 | +2.699 |
| 0% | 0.000 | +0.204 | +2.700 |

Values are means in m/s, positive east and north respectively. Even with the imposed vortex suppressed, the solved flow can cross the street.

## Comparison with dtcc-sim

The ten QES runs used the saved flat LOD1 case, matched inlet profile and 1 m grid. All converged. The script resampled the existing dtcc-sim tetrahedra and checked both the reference and the original QES result against the saved comparison planes. This is a comparison between models. The wind-tunnel tests below provide the independent measurements.

### The 10 m discrepancy

Across 872 shared points, dtcc-sim predicts 19.15% westward flow. Vector RMSE uses all shared horizontal vectors, including calm points. The direction medians below use the **same 614 points** whose speeds are at least 0.5 m/s in dtcc-sim and all ten QES runs.

| Vortex retained | Original RMSE (m/s) | Signed RMSE (m/s) | Original west | Signed west | Original median angle error | Signed median angle error |
|---:|---:|---:|---:|---:|---:|---:|
| 100% | 2.704 | 1.963 | 89.1% | 79.5% | 122.5° | 43.4° |
| 75% | 2.428 | 1.621 | 89.9% | 75.9% | 128.9° | 36.4° |
| 50% | 2.196 | 1.320 | 90.6% | 65.0% | 138.6° | 27.0° |
| 25% | 2.023 | 1.096 | 90.5% | 25.3% | 151.7° | 17.3° |
| 0% | 1.926 | 1.001 | 88.4% | 9.7% | 168.4° | 10.6° |

At (320020, 6397842), dtcc-sim gives (+0.635, −0.999) m/s. QES starts at (−1.900, +0.319). With the signed tangent at 50%, the eastward component is still negative (−0.240). At 25% it turns positive (+0.126, −1.742) and at 0% it reaches (+0.492, −1.595). Even the last case is too fast toward the south.

![Horizontal wind and eastward component in the southeast gaps](output/vortex-check/flow.png)

### The preferred strength changes with height

I projected each gap’s vectors onto axes perpendicular and parallel to the west wall of the downstream building. Positive cross-street flow is toward that wall. Positive along-street flow is toward the south end of the gap. These are geometric projections of the final field, including the mass correction.

| Height | Shared gap points | Mean cross-street, dtcc-sim | Signed 100% | Signed 50% | Signed 25% | Signed 0% |
|---|---:|---:|---:|---:|---:|---:|
| 1.75 m | 854 | −0.893 | −1.434 | −0.723 | −0.367 | −0.011 |
| 5 m | 872 | −0.591 | −1.230 | −0.608 | −0.297 | +0.014 |
| 10 m | 872 | +0.066 | −1.152 | −0.536 | −0.228 | +0.080 |

All values in m/s. At 10 m even the signed 0% case predicts mean along-street flow of +1.540 m/s versus +0.903 in dtcc-sim. That remaining excess cannot be fixed by weakening the vortex further.

| Height | Original 100% gap RMSE | Lowest gap RMSE | Best tested setting | Whole-plane RMSE at that setting, original → candidate |
|---|---:|---:|---|---:|
| 1.75 m | 2.031 | 0.841 | Signed 50% | 1.313 → 1.186 |
| 5 m | 2.249 | 0.941 | Signed 25% | 1.480 → 1.349 |
| 10 m | 2.704 | 1.001 | Signed 0% | 1.678 → 1.524 |

The westmost gap still favors 25% at 10 m. The other two favor 0%. Giving each height equal weight in the mean squared vector difference, **signed 25%** is the best single demo setting tested. Gap RMSE drops from 2.345 to 0.996 m/s, whole-plane RMSE from 1.498 to 1.363 m/s, and RMSE outside the three gaps from 1.409 to 1.388 m/s. The improvement is concentrated in these streets.

![Error and mean cross-street velocity by height](output/vortex-check/heights.png)

## AIJ wind-tunnel measurements

### Speed

I ran the 46 historical configurations for each of the ten settings at 2 m spacing, including all 16 directions before and after construction in Case E. The original controls reproduced all 46 archived probe velocity arrays exactly. Both 100% controls matched the prior sign study. All 460 historical solves reached the fixed budget of 2,000 iterations without satisfying the multiplier-change tolerance. The separate Case D check below uses the current velocity stopping rule.

I used the [repository criteria](../docs/validation.md#acceptance-gates-for-model-changes). A speed ratio counts as a hit when its absolute error is at most 0.05 or 25% of the observation. The thermistor comparisons use the existing instrument correction. The development score averages the hit rates of D thermistor, E before and E after with equal weight. Each interval comes from 2,000 paired bootstrap resamples over probes, keeping each probe’s wind directions together. These intervals are per comparison, without adjustment for trying multiple strengths.

Changes in the table are percentage points relative to the **original projection at 100%**. The brackets give 95% intervals.

| Retained | Original tangent | Signed tangent |
|---:|---:|---:|
| 100% | Baseline | −0.739 [−1.587, +0.037] |
| 75% | +0.078 [−0.052, +0.208] | −0.635 [−1.476, +0.130] |
| 50% | +0.104 [−0.078, +0.313] | −0.661 [−1.519, +0.078] |
| 25% | **+0.260 [+0.026, +0.547]** | −0.505 [−1.321, +0.261] |
| 0% | **+0.365 [+0.077, +0.703]** | −0.401 [−1.233, +0.377] |

The two positive intervals in bold passed the 2 m speed criteria. No variant triggered a formal harm finding on hit rate, correlation, absolute bias or the two windy-tail measures. Twelve individual score changes were too uncertain to judge. In the smaller fast subset, no change passed the benefit test.

- **A and B**, the single-building controls, were unchanged. In held-out C the hit rate for 1H rose from 36.1% to 41.1% with the signed projection at half strength.
- **D thermistor** stayed at 91/198 hits for the original projection and 88/198 for the signed projection at every strength. Reducing the vortex did not recover the three lost hits.
- **E** supplied the entire gain in the original 25% and 0% variants. They added 10 and 14 net hits respectively across 2,560 comparisons. The signed 25% variant gave 250/1,280 before and 475/1,280 after, versus 251 and 474 for the original control.
- **Effect of reducing strength while keeping the signed tangent** was +0.234 points at 25% [−0.052, +0.521] and +0.339 at 0% [+0.052, +0.651] relative to signed 100%. Neither overcame the initial loss from changing the sign.

### Direction

The Case D split-fibre measurements provide 33 horizontal vectors at 0° inflow. They constrain the cross-street flow even though they cannot test the sign at oblique inflows. The formal speed criteria do not include direction.

| Retained | 2 m historical median direction error | Within 30° | Normalized horizontal vector RMSE |
|---:|---:|---:|---:|
| 100% | 40.4° | 15/33 | 0.329 |
| 75% | 40.4° | 15/33 | 0.330 |
| 50% | 40.4° | 13/33 | 0.331 |
| 25% | 53.6° | 12/33 | 0.332 |
| 0% | 61.6° | 12/33 | 0.335 |

These values use the original projection. Normalization uses each field’s reference speed. At probe 15 the measured eastward velocity ratio is −0.052. QES gives −0.040 at full strength, +0.074 at 25% and +0.112 at 0%. Its direction error grows from 3.3° to 42.4° and 54.9° respectively. The largest changes are concentrated at probes 5, 6, 15 and 16. The median shifts substantially while the overall vector RMSE changes modestly.

![Paired AIJ speed scores and flow reversal at probe 15](output/vortex-check/aij.png)

### Convergence and grid check

All 60 separate Case D runs converged using the velocity stopping rule and grid-dependent relaxation. The sweep covered all three inflows on 1 m and 2 m grids. The rest of the AIJ campaign was run only at 2 m.

| Retained | 2 m median direction error | 1 m median direction error |
|---|---:|---:|
| 100% | 40.4° | 41.0° |
| 75% | 40.4° | 41.0° |
| 50% | 40.4° | 42.5° |
| 25% | 53.6° | 56.1° |
| 0% | 61.6° | 63.5° |

Both tangent conventions give the same medians at this precision. At 1 m the thermistor score stayed at 99/198 hits for the original projection and 95/198 for the signed projection. At 2 m the counts matched the historical campaign. The directional loss at low strength persists with the finer grid and the different stopping rule.

## Recommendation

Keep the production model unchanged. The original 25% and 0% variants pass the historical 2 m speed test but lose directional agreement in Case D and preserve the wrong along-street sign in the demo. Signed 25% is a useful diagnostic for the demo. It does not have a demonstrated wind-tunnel benefit over the production control.

The next useful test is a **height-dependent return flow**. The demo suggests retaining more reverse flow near the ground and allowing it to weaken or turn higher up. Before selecting a profile, compare cross-street and vertical velocities at several heights relative to roof height in a measured or independently validated canyon. Keep Case D probes 5, 6, 15 and 16 as directional checks. Neither the demo nor the current AIJ measurements establish a universal vertical profile.

## Reproduction and data

Run from the repository root with the comparison and validation dependencies, CMake toolchain, saved case, planes and dtcc-sim export. Point the option at the validation directory of a develop checkout containing the AIJ workbooks and geometry. This investigation used d7636fc.

```sh
.venv/bin/python dtcc-sim-comparison/vortex_check.py study --validation-dir .worktrees/openfoam-slope/validation
```

The study builds a temporary extension, verifies the two-block test, resamples the existing dtcc-sim export, runs the AIJ 2 m and Case D velocity campaigns, scores and plots. It does not install or run dtcc-sim. Use `score --mode fast` with the same validation directory to rescore the 22-case subset from the full sweep. The `demo`, `ideal` and `plot` commands can run independently. The `plot` command reads saved study outputs.

Generated files are under [output/vortex-check](output/vortex-check/).

- [Two-block velocities](output/vortex-check/ideal.csv), [three-height demo](output/vortex-check/demo.csv), [equal-height summary](output/vortex-check/pooled.csv), [wall components](output/vortex-check/components.csv) and [circled probe](output/vortex-check/probe.csv). The demo CSV includes both the original pairwise direction mask and the common mask.
- [AIJ paired scores](output/vortex-check/2m-scores.csv), [development benefits](output/vortex-check/2m-benefit.csv), [inflow breakdown](output/vortex-check/2m-directions.csv), [angles](output/vortex-check/2m-angles.csv) and [normalized vectors](output/vortex-check/2m-vectors.csv). The direction column in the inflow breakdown is meteorological. The tables above use AIJ labels.
- [Case D velocity-rule scores](output/vortex-check/velocity-d-scores.csv), [direction check](output/vortex-check/velocity-d-angles.csv) and [probe vectors](output/vortex-check/velocity-d-vectors.csv).
