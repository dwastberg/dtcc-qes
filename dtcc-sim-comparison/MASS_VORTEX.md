# A mass-conserving street vortex

**Keep the production solver unchanged.** A closed circulation with the signed along-street projection improved agreement with dtcc-sim in the southeast gaps, especially at the two lower heights. The best combination preserved the same 15 of 33 Case D direction hits as production on both grids. Two issues remain. The predicted southward flow is too fast at 10 m, and closing partial vortices over a single grid cell can generate large vertical velocities.

## What conserves mass

The experiment replaces the cross-street and vertical terms of [StreetCanyon](../src/qes_core/winds/StreetCanyon.cpp) in a temporary build of QES b9b45ac. It retains the original canyon search, roof reference and either the original or [signed](SIGN_CHECK.md) along-street term. The ordinary mass-conservation solver still corrects the background flow, including that along-street term.

I tested five settings with each sign convention. Legacy uses the existing vortex. Off removes it while retaining the canyon's along-street writes. The other three start from Off and add circulation after the other parameterizations have finished writing grid faces, immediately before projection. Comparing a loop with Off at the same sign isolates the added circulation. A comparison with Legacy also includes the change in when the circulation is applied.

Each horizontal face contributes a potential on its lower edge. For each horizontal component the [experiment](mass_vortex.py) uses

**ψ = a U min(H, s) max(0, 4r(1 − r)) g(η)**

where U is that component of the original cross-street reference vector, s is canyon width, r is fractional distance across it, H is the lower face height of the roof reference cell and η = z/H on flat ground. The length factor limits the potential in narrow or shallow streets. Overlapping street writes use the last value for each edge.

| Profile | a | g(η) | Nominal reversal in a uniform street |
|---|---:|---|---:|
| Loop 0.25 | 0.25 | η(1 − η) | 0.50H |
| Loop 0.50 | 0.50 | η(1 − η) | 0.50H |
| Skew 0.25 | 0.25 | η(1 − η²) | 0.577H |

The horizontal velocity follows the vertical difference of ψ. The coefficients scale circulation and are not directly comparable to the [earlier fixed velocity fractions](VORTEX_CHECK.md). Skew changes both the reversal height and the peak circulation.

The [native experiment](experimental_curl.h) adds each nonzero ψ as a closed path through four adjacent air cells. The horizontal increments below and above the edge are +ψ/Δz below and −ψ/Δz above, using each layer's thickness. The two vertical increments are −ψ/Δx and +ψ/Δx for an east-west pair, with Δy for a north-south pair. The path is skipped if the horizontal faces are missing, a cell is solid, or a required connection is blocked. Each cell has matching inflow and outflow, including on the stretched AIJ grids.

The audit recovers the actual changes to the single-precision faces and independently recomputes divergence in every affected cell using the QES stencil. A maximum above 10⁻⁵ s⁻¹ fails the run. In each active demo run the correction touched 63,086 cells. The largest residual was 6.26 × 10⁻⁷ s⁻¹. These numbers concern the **vortex increment alone**. They do not measure convergence of the entire wind field.

## Verification and a failure mode

Two 16 m blocks stand 20 m apart. For winds at −30°, 0° and +30° from east I traced all six faces of 24 central columns through all 16 layers, using both signs and each of the three loops plus Off. All 24 solves converged. The largest local flux imbalance on this 1 m grid was 1.87 × 10⁻⁷ s⁻¹ or less, and the maximum depth-integrated horizontal residual was 5.97 × 10⁻⁷ m²/s or less. The added vertical velocity vanished at the floor and roof. The largest difference between the injected increment and the solved difference from Off was 0.000023 m/s.

At +30° the signed skew loop added −1.156, −0.846 and +0.211 m/s eastward at 1.75, 5 and 10 m. These changes survived projection. This is different from the [height taper](HEIGHT_VORTEX.md), where the projection redistributed the imposed velocity between heights.

![Before and after projection, and a vertical velocity spike at a partial street](output/mass-vortex/conservation.png)

I traced all 2,400 columns in the gap at the level of peak potential for the signed skew and stronger symmetric loops. With +30° inflow, 6.5 m from the north end, the active region starts partway across the street. At x = 83.5 m and z = 9 m the skew loop adds **+7.48 m/s vertically**. At the same x halfway along the street it adds +0.20 m/s. Loop 0.50 reaches +9.73 m/s at z = 8 m there. Under perpendicular inflow the respective maxima are 1.69 and 2.20 m/s.

The potential goes from zero to a large value over one cell where the canyon search cuts across the gap. Its horizontal difference drives the vertical velocity. Exact local balance therefore coexists with an implausibly strong updraft. The demo also has large isolated increments. The maxima for Skew 0.25 are 4.70 m/s in a horizontal component and 3.20 m/s vertically. For Loop 0.50 they reach 7.52 and 5.39 m/s.

## Matched flat-ground LOD1 demo

The [same case](README.md#what-is-matched) uses a 1 m QES grid, 5 m/s at 10 m from the west and the saved dtcc-sim tetrahedral field. All ten runs converged. The production samples matched the saved report within 0.000001 m/s. The four Legacy and Off fields matched the previous fixed study exactly. The dtcc-sim field is a second model prediction. The independent measurement checks come from AIJ.

Horizontal vector RMSE below is in m/s. Each height contributes equally to the pooled mean squared error. The three gaps have 854 shared samples at 1.75 m and 872 each at 5 and 10 m, including calm points.

| Vortex | Original pooled | Signed pooled | Signed 1.75 m | Signed 5 m | Signed 10 m | Signed whole area pooled |
|---|---:|---:|---:|---:|---:|---:|
| Legacy | 2.345 | 1.578 | 1.245 | 1.437 | 1.963 | 1.411 |
| Off | 1.842 | 1.105 | 1.217 | 1.086 | **1.001** | 1.368 |
| Loop 0.25 | 1.760 | 0.926 | 0.811 | 0.943 | 1.012 | 1.358 |
| Loop 0.50 | 1.796 | 0.959 | 0.891 | 0.907 | 1.069 | 1.360 |
| Skew 0.25 | 1.758 | **0.900** | **0.777** | **0.905** | 1.003 | **1.357** |

The signed skew loop cuts pooled error by 18.6% relative to signed Off and 2.4% relative to the earlier signed half-linear taper (0.922 m/s). Most of the gain over Off comes from restoring return flow at 1.75 and 5 m. At 10 m the signed Off result already has comparable vector error. The signed skew case also has slightly higher pooled speed MAE than signed Loop 0.25 (0.522 versus 0.508 m/s).

![Eastward velocity and horizontal directions in the gaps](output/mass-vortex/flow.png)

| Height | Production speed MAE | Signed skew speed MAE | Production angle | Original skew angle | Signed Off angle | Signed skew angle |
|---|---:|---:|---:|---:|---:|---:|
| 1.75 m | 0.814 | 0.337 | 61.7° | 72.2° | 42.9° | 11.4° |
| 5 m | 0.984 | 0.530 | 78.4° | 93.3° | 31.4° | 12.5° |
| 10 m | 1.192 | 0.701 | 122.5° | 168.4° | 10.8° | 9.5° |

Speed MAE uses all shared gap samples in m/s. Angles are median absolute differences on the same 525, 613 and 617 points where dtcc-sim and all ten runs reach 0.5 m/s. The [comparison with the previous taper](output/mass-vortex/taper-comparison.csv) uses its own common mask.

At the original 10 m probe, production gives (−1.900, +0.319) m/s east and north. The original tangent with the skew loop gives (−0.262, +0.970), still northwest. The signed skew loop gives (+0.665, −1.533), closer to dtcc-sim at (+0.635, −0.999). Across the gaps it still averages 1.539 m/s along the walls toward the south versus 0.903 m/s in dtcc-sim.

The fraction of 10 m samples moving west falls from 89.1% to 8.9%, below dtcc-sim's 19.2%. The west, middle and east gaps individually give 21.0%, 5.3% and 2.8% with signed skew versus 57.1%, 6.6% and 0.9% in dtcc-sim. The largest miss is in the west gap.

## AIJ Case D directions

All 60 velocity-rule solves converged across ten settings, three inflows and two grid resolutions. Only the 0° inflow has measured vectors. Both sign conventions give the same counts and nearly identical mean and median errors for those 33 split-fibre probes. The table uses the production reference and signed alternatives.

| Vortex | 2 m median | 2 m mean | 2 m within 30° | 1 m median | 1 m mean | 1 m within 30° |
|---|---:|---:|---:|---:|---:|---:|
| Legacy | 40.4° | 64.4° | 15 | 41.0° | 65.2° | 15 |
| Off | 61.6° | 68.6° | 12 | 63.5° | 69.5° | 12 |
| Loop 0.25 | 40.4° | 66.4° | 14 | 41.0° | 67.5° | 13 |
| Loop 0.50 | 40.4° | 64.5° | 15 | 41.0° | 65.1° | 15 |
| Skew 0.25 | 40.4° | 65.1° | 15 | 41.0° | 66.2° | 15 |

The two stronger candidates retained exactly the production set of hits. The previous half-linear taper had 12 on both grids. The individual errors explain why counts alone miss important changes.

| Probe | 2 m production | 2 m signed skew | 2 m signed Loop 0.50 | 1 m production | 1 m signed skew | 1 m signed Loop 0.50 |
|---|---:|---:|---:|---:|---:|---:|
| 5 | 27.1° | 5.6° | 22.0° | 21.3° | 13.5° | 13.1° |
| 6 | 20.7° | 17.9° | 4.2° | 22.6° | 21.3° | 9.8° |
| 15 | 3.3° | 21.6° | 4.4° | 7.4° | 23.7° | 6.8° |
| 16 | 82.9° | 103.9° | 97.4° | 84.6° | 102.6° | 96.4° |

At probe 15 the measured eastward velocity ratio is −0.052. On the 1 m grid production predicts −0.027, signed Skew 0.25 predicts +0.019 and signed Loop 0.50 predicts −0.022. The skew profile gets a directional hit while reversing this component. The 1 m horizontal vector RMSE normalized by reference speed is 0.330 for production, 0.330 for signed skew and 0.329 for signed Loop 0.50.

Across 198 thermistor speed observations the original and signed skew loops have 91 and 88 hits on the 2 m grid and 99 and 95 on the 1 m grid. The difference comes entirely at 45° inflow. Loop 0.50 adds one hit on each grid with the original tangent. The signed count stays unchanged. There are no oblique direction measurements to test the sign directly.

## AIJ speed checks

The comparison uses the [existing AIJ criteria](../docs/validation.md#acceptance-gates-for-model-changes). A speed ratio is a hit within 25% of the observation or within 0.05 in speed ratio. Thermistor predictions include the repository instrument correction. The development score equally weights Case D thermistors, E before and E after. The paired 95% intervals use 2,000 resamples of probes, retaining all directions together for each probe. They are per comparison, with no adjustment for multiple alternatives. A and B are isolated controls. C is held out of selection.

Each 2 m campaign includes 46 configurations per setting across A–E, including 16 inflow directions in both E states. The current velocity stopping rule uses grid relaxation. The historical comparison uses the previous multiplier tolerance and 2,000-iteration cap. The velocity campaign reuses the 30 matching 2 m Case D runs verified above.

### Current velocity stopping rule

All 460 runs converged. The added vortex was active in 38 of the 46 configurations for each loop and sign. It was inactive in A, B, five C configurations and D at 22.5°. The largest measured divergence of the added vortex was 2.76 × 10⁻⁷ s⁻¹ across the entire campaign. Case E after construction with WSW inflow had the largest vertical increment, 5.78 m/s for Loop 0.50 and 4.24 m/s for Skew 0.25.

Changes below are percentage points in the development speed hit rate, with 95% intervals. Each Off comparison uses the same tangent as the candidate.

| Vortex | Original vs production | Signed vs production | Original vs Off | Signed vs Off |
|---|---:|---:|---:|---:|
| Legacy | Reference | −0.713 [−1.573, +0.064] | — | — |
| Off | +0.365 [+0.077, +0.703] | −0.375 [−1.223, +0.416] | Reference | Reference |
| Loop 0.25 | +0.339 [+0.052, +0.651] | −0.401 [−1.249, +0.365] | −0.026 [−0.104, +0.052] | −0.026 [−0.104, +0.052] |
| Loop 0.50 | **+0.455 [+0.078, +0.937]** | −0.453 [−1.287, +0.320] | +0.090 [−0.182, +0.512] | −0.078 [−0.260, +0.104] |
| Skew 0.25 | +0.260 [0.000, +0.547] | −0.427 [−1.267, +0.339] | −0.104 [−0.234, +0.026] | −0.052 [−0.182, +0.078] |

The original Loop 0.50 gained one D thermistor hit and eleven E hits over production. Off gained fourteen E hits and no D hits. **No loop showed a clear speed advantage over the matching Off run.** The value of adding circulation is easier to see in the Case D directions, where Off lost three hits. No signed variant passed the development benefit criterion. None of the candidates triggered a formal harm flag. The benchmark reports a pass for original Skew 0.25 because its lower bound is +1.83 × 10⁻¹⁷ in hit-rate units. That is effectively zero at floating-point precision.

The isolated A and B controls remained identical. In held-out C at 1H, signed Skew 0.25 increased hits from 130 to 151 out of 360. Its Case D split-fibre speed count fell from 10 to 8 out of 33. Those are speed observations on the same probes used for direction.

![AIJ development scores and selected split-fibre probes with velocity stopping](output/mass-vortex/aij.png)

### Historical benchmark and controls

All 460 historical runs reached the 2,000-iteration cap without satisfying the multiplier tolerance. The 46 production controls reproduced the archived AIJ probe velocities exactly. The 184 Legacy and Off probe records from this campaign plus 24 from the two-resolution D check matched the [fixed-strength study](VORTEX_CHECK.md) exactly, including both sign conventions.

The historical development changes versus production were identical to the velocity-rule changes for all six closed-loop variants. Signed Legacy and signed Off each had one fewer Case E hit with historical stopping, giving −0.739 and −0.401 percentage points respectively. No historical loop showed a clear speed improvement over its own Off control. The converged results above are the basis for the recommendation.

Counting the shared 2 m D runs once, the study used 950 distinct AIJ solves. The two 2 m campaigns use the same observations and should not be counted as independent evidence.

## Recommendation

The signed skew profile is the best of these candidates for the three demo gaps. Original Loop 0.50 has the strongest measured development speed score. Neither provides enough evidence for adoption. The vertical spikes, mixed effects at individual probes and lack of an incremental AIJ speed benefit over Off matter more than the small advantage over the earlier taper on a single demo.

For a follow-up, taper ψ smoothly to zero using distance to the **actual boundary of the active cells**, including partial street ends and holes. Apply the taper before taking face differences so each loop stays closed. Compare peak vertical increments at several resolutions with the present oblique two-building result, then repeat the same signed and original controls. Independently test the magnitude of the signed tangent against oblique vector observations when available.

## Reproduction

The [driver](vortex_check.py) compiles a private copy of QES in a temporary directory. The experiment requires the existing comparison inputs in `output`, including `case.json`, `planes.npz` and `sim.npz`, plus the AIJ harness and data from develop (d7636fc here). It does not import or run dtcc-sim. From the repository root run

```sh
.venv/bin/python dtcc-sim-comparison/vortex_check.py study --mass --validation-dir .worktrees/openfoam-slope/validation
```

Use `--mode velocity-2m`, `--mode velocity-d` or `--mode 2m` for one campaign. The `score` command reuses saved probe records, and `plot` redraws the figures. Previous fixed and height studies are optional inputs for the archived control checks and the matched taper comparison. In the tables, `1.0` is Legacy, `off` suppresses circulation, and `loop25`, `loop50` and `skew25` are the three closed loops.

- The [ideal street](output/mass-vortex/ideal.csv) and [mid-height sections](output/mass-vortex/section.csv) contain the native face checks.
- The demo includes the [mass audit](output/mass-vortex/audit-demo.csv), [all heights and regions](output/mass-vortex/demo.csv), [pooled errors](output/mass-vortex/pooled.csv), [street components](output/mass-vortex/components.csv) and [original probe](output/mass-vortex/probe.csv).
- The current stopping rule has [all AIJ scores](output/mass-vortex/velocity-2m-scores.csv), [development benefits](output/mass-vortex/velocity-2m-benefit.csv), [same-sign comparisons against Off](output/mass-vortex/velocity-2m-vs-off.csv) and a [mass audit](output/mass-vortex/velocity-2m-audit.csv). The [historical comparison](output/mass-vortex/2m-benefit.csv) has the same outputs with the `2m` prefix.
- The Case D checks include [angles](output/mass-vortex/velocity-d-angles.csv), [individual measured and simulated vectors](output/mass-vortex/velocity-d-vectors.csv), [scores by inflow](output/mass-vortex/velocity-d-directions.csv) and [flux checks](output/mass-vortex/velocity-d-audit.csv). The inflow CSV gives meteorological angles, so 270°, 247.5° and 225° correspond to the 0°, 22.5° and 45° tunnel labels.
