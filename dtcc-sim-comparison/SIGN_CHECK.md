# Along-street sign check

**Keep the production solver unchanged.** The default street model reverses the component of the roof reference wind parallel to the street. Retaining its sign fixes the projection in two-block tests. The AIJ observations do not establish an overall gain.

## What changes

In [StreetCanyon.cpp](../src/qes_core/winds/StreetCanyon.cpp#L434), let θ be the reference wind angle relative to the downstream face normal. For positive θ the code rotates the normal by −90° to get the tangent, and for negative θ by +90°. In either case the dot product of the reference unit vector and that tangent is −|sin θ|, up to roundoff. [Line 490](../src/qes_core/winds/StreetCanyon.cpp#L490) takes its absolute value. The subsequent multiplication by the tangent therefore gives the negative of the expected tangential projection.

The experiment restores the sign in a temporary build. For a unit tangent **t**, reference vector **U** and positive height factor *f*, the candidate writes *f* (**U** · **t**) **t**. This gives the same vector whichever way the tangent points. The cross-street vortex and vertical circulation keep their original formulas and strength.

## Mirrored inflows

Two 120 × 10 × 16 m blocks run north–south on flat ground. The test uses a 1 m grid, the demo wind profile at 5 m/s at 10 m, and 80 central columns at each of 1.75, 5 and 10 m. Positive angles turn eastward flow toward north. Positive velocity is northward. All 28 solves converged.

| Gap | Inflow | Reference v | Original canyon v | Signed canyon v | Original final v | Signed final v |
|---|---:|---:|---:|---:|---:|---:|
| 20 m | −30° | −2.83 | +2.68 | −2.68 | +2.43 | −2.70 |
| 20 m | +15° | +1.46 | −1.39 | +1.39 | −1.28 | +1.40 |
| 20 m | +30° | +2.83 | −2.68 | +2.68 | −2.43 | +2.70 |
| 10 m | +45° | +4.00 | −3.79 | +3.79 | −3.54 | +3.84 |

Velocities are in m/s. The reference comes from the actual native canyon decisions above the street. The other columns are spatial means at 10 m before and after the mass-conservation solve. The wake stage can already oppose the inflow. Checking the reference used by the canyon calculation isolates its own sign error.

- At all ten active oblique inflows, each of 2,400 sampled vectors per version had the reversed sign in the original and the reference sign in the candidate, including after the solve. These spatial samples are correlated.
- At normal incidence the final mean along-street flow stayed below 0.001 m/s in magnitude. At ±45° the search length was 14.77 m, too short to find the opposite wall across 20 m. Both versions agreed there. Narrowing the street to 10 m activated the model.
- The script checks individual face writes against the independent log-height projection and verifies that the canyon-stage cross-street velocity is unchanged to 0.000002 m/s.

## AIJ wind-tunnel comparison

The experiment uses the [repository acceptance criteria](../docs/validation.md#acceptance-gates-for-model-changes). The hit rate q is the fraction of speed ratios within 25% of the observation or within 0.05 in speed ratio. Thermistor comparisons use the existing instrument correction. The intervals use 2,000 paired bootstrap resamples of probes, keeping each probe’s wind directions together. The development score weights D thermistor, E before and E after equally.

### All directions at 2 m grid spacing

All 46 original runs matched the archived default probe velocities exactly. Each signed run used the same temporary extension, solver work, profile, geometry and probe locations as its control. Case E covers 16 wind directions in each state.

| AIJ comparison | Measurements | Original q | Signed q |
|---|---:|---:|---:|
| A isolated tower | 186 | 69.35% | 69.35% |
| B isolated slab | 224 | 51.79% | 51.79% |
| C blocks, 0H | 360 | 36.11% | 36.11% |
| C blocks, 1H | 360 | 36.11% | 36.11% |
| C blocks, 2H | 360 | 33.61% | 33.61% |
| D split fibre | 33 | 30.30% | 30.30% |
| D thermistor | 198 | 45.96% | 44.44% |
| E before | 1,280 | 19.61% | 19.22% |
| E after | 1,280 | 37.03% | 36.72% |

**The mean development hit rate dropped 0.74 percentage points** (95% interval −1.59 to +0.04 points). The change in mean absolute bias across the three rows was +0.0049 in speed ratio. No row crossed the harm threshold for hit rate, correlation, absolute bias or either windy-tail metric. The benefit rule requires a hit-rate interval wholly above zero, so the candidate fails. The 22-case fast subset agreed (−0.71 points, interval −1.72 to +0.22).

The historical comparison sets a fixed 2,000-iteration budget. All 92 solves hit that cap without meeting the multiplier-change tolerance. The results are comparable screening runs. The separate check below tests whether stopping affected Case D.

### Case D with the current velocity stopping rule

All three inflows, both versions and both grid spacings converged. The net loss in thermistor hits came entirely from the 45° inflow.

| Grid | All three angles | 45° alone | 45° correlation | 45° absolute bias |
|---|---:|---:|---:|---:|
| 2 m | 91 → 88 of 198 | 29 → 26 of 66 | 0.570 → 0.507 | 0.049 → 0.025 |
| 1 m | 99 → 95 of 198 | 33 → 29 of 66 | 0.568 → 0.505 | 0.049 → 0.024 |

The bias decreased at 45° while agreement across locations worsened. The split-fibre direction check covers 33 points at 0° only. Median angular error was effectively unchanged in both versions (40.45° at 2 m, 41.03° at 1 m). The oblique thermistor observations constrain speed and cannot decide which direction is correct. Only Case D was rerun at 1 m.

## Implication for the southeast gaps

In the [earlier demo experiment](output/canyon-components.csv), changing only the sign reduced the horizontal vector RMSE against dtcc-sim from 2.704 to 1.963 m/s. At the 10 m probe the eastward component stayed negative (−1.900 → −0.973 m/s). A signed tangent still leaves the cross-street vortex in place. The next discriminating test is to compare both horizontal components with oblique wind-tunnel measurements or a validated flow field in a two-block street, separating the recirculation strength from the tangential sign. Agreement with dtcc-sim alone cannot establish accuracy.

## Reproduction

The experiment used QES b9b45ac and the validation tools and AIJ inputs from the local develop worktree at d7636fc. From the repository root, with the comparison, validation and native build dependencies available, run

```sh
.venv/bin/python dtcc-sim-comparison/sign_check.py study --validation-dir .worktrees/openfoam-slope/validation
```

Supply the path to another develop checkout’s validation directory if needed. The script builds a temporary copy of QES and loads it only into its own process. It leaves the installed extension, production sources and AIJ archives untouched. It reads no dtcc-sim installation. Use `ideal` for the two-block tests alone. The optional `full` and `score-full` commands extend the historical campaign to both spacings.

The [summary plot](output/sign-check/sign-check.png), [idealized results](output/sign-check/ideal.csv), [paired AIJ scores](output/sign-check/2m-scores.csv), [benefit intervals](output/sign-check/2m-benefit.csv) and [converged Case D results](output/sign-check/velocity-d-directions.csv) are generated locally. The CSV direction column uses meteorological degrees. The tables above use AIJ inflow labels. The raw speed columns in the scores CSV omit the thermistor correction.
