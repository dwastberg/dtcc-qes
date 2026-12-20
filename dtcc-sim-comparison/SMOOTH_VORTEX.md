# Smoothing the street vortex at canyon boundaries

**The tighter taper removed most large vertical increments and preserved the centre of the vortex.** With the signed skewed profile, the number of demo cells where the vortex changed solved vertical velocity by more than 2 m/s fell from 1,055 to 2. Horizontal vector RMSE against dtcc-sim in the southeast gaps moved from 0.900 to 0.903 m/s. The taper addresses the one-cell updraft at partial street ends. It does little to change the excess along-street wind at 10 m.

This study uses temporary native builds of QES b9b45ac. All changes are confined to the comparison directory.

## Why the peak grew on finer grids

In the [closed-loop experiment](MASS_VORTEX.md), the potential ψ goes to zero at the ideal walls. Oblique inflow can end the active canyon partway across a street, where ψ is still large. The vertical velocity uses a horizontal difference of ψ divided by the grid spacing. Closing the circulation across one cell then gives roughly twice the vertical velocity each time the cell width halves.

I used the original 16 m buildings separated by a 20 m north–south street. For the grid test, the wind points 30° north of east. The walls align with grid faces at each resolution. I shifted both blocks 1 m west on the 2 m grid to preserve that alignment. The same inlet law is sampled at the actual layer centres, including 0.25 m on the finest grid.

| Grid spacing | Skew raw | Skew 2× | Skew 1× | Symmetric raw | Symmetric 2× | Symmetric 1× |
|---|---:|---:|---:|---:|---:|---:|
| 2 m | 3.66 | 2.73 | 1.37 | 4.80 | 3.58 | 1.79 |
| 1 m | 7.48 | 2.68 | 1.34 | 9.73 | 3.48 | 1.74 |
| 0.5 m | 14.99 | 2.64 | 1.32 | 19.50 | 3.43 | 1.71 |

Values are the maximum absolute **added** vertical velocity in m/s over all native faces before projection. The grid test uses the signed tangent. On the 1 m grid, both signs and inflows of −30°, 0° and +30° were tested. The oblique peaks agreed between signs. Under perpendicular inflow, smoothing left the skew and symmetric peaks at 1.69 and 2.20 m/s.

![Vertical velocity across a partial gap and sensitivity to grid spacing](output/smooth-vortex/grid.png)

At 1 m spacing, the skewed updraft in the illustrated section spreads across five cells instead of concentrating in one. The tighter taper leaves a short plateau. It limits the first difference of ψ and does not guarantee a smooth derivative of velocity. In the 24 central columns, the skewed vortex still adds −1.156, −0.846 and +0.211 m/s eastward at 1.75, 5 and 10 m for +30° inflow. These increments are identical before projection across the raw and both smoothed versions.

## How the taper works

I retained the two profiles that preserved the Case D direction hits in the previous study. The symmetric profile uses amplitude 0.50 and g(η) = η(1 − η). The skewed profile uses amplitude 0.25 and g(η) = η(1 − η²). Here η is height divided by local canyon height H.

The [limiter](smooth_edges.h) acts after filtering out incomplete four-cell loops and before the [discrete curl](experimental_curl.h). For each potential component, let M = a |U| min(H, s), using amplitude a, the corresponding cross-street reference velocity component U and street width s.

- Across the street, the nominal slope bound is 4 M g(η) / s, the largest lateral slope of the original parabolic envelope.
- Vertically, the nominal bound is M / H for the symmetric profile and 2 M / H for the skewed profile. This guards against creating horizontal spikes at partial-height boundaries.
- **1×** uses those bounds. **2×** allows twice the slopes and therefore less tapering. Raw has no slope limit. The multiplier does not change the prescribed amplitude.

Missing edges, including internal holes, have zero potential. Opposing signs meet at zero halfway between edges. Between same-sign neighbours, the allowed change is the larger of the local bounds times the true spacing. A shortest-path calculation propagates these constraints from the boundaries and the original magnitudes. It takes the largest feasible magnitudes without increasing or reversing any potential. The two horizontal components are processed separately. This limits each contribution to vertical flow, so their sum can still produce local extremes in complex geometry.

The velocity increments still follow closed paths with equal inflow and outflow per cell. The full-domain audit recovers the actual single-precision face increments and checks divergence using the solver stencil. The largest residual in the refinement test was 3.34 × 10⁻⁶ s⁻¹ for the raw symmetric loop at 0.5 m, below the existing 10⁻⁵ s⁻¹ audit threshold. The smoothed runs stayed below 10⁻⁶ s⁻¹. The separate fine-grid trace reached 2.23 × 10⁻⁶ s⁻¹, just over the exploratory 2 × 10⁻⁶ check carried over from 1 m. I used the full-domain threshold for the refinement trace and retained the original 1 m column checks.

The maximum discrepancy between the injected change and the solved difference from Off was 0.00072 m/s on the finest grid. The runs stopped at different checkpoints. This exceeds the exploratory 0.0002 m/s comparison used on coarser grids and falls within the solver's default 0.001 m/s velocity tolerance. The corresponding 1 m central-column discrepancy was below 0.000023 m/s.

## Flat LOD1 demo

The [matched demo](README.md#what-is-matched) uses a 1 m QES grid, 5 m/s at 10 m from the west and the saved dtcc-sim field. All 16 QES settings converged. Production, Off and both unsmoothed profiles reproduced the eight archived horizontal fields exactly. The demonstration assesses agreement between models. The independent AIJ measurements are reported below.

### Does the spike reduction survive the solve?

![Changes in solved vertical velocity with respect to the signed Off control](output/smooth-vortex/vertical.png)

The signed results below distinguish the 58,650 vertical faces touched by circulation before projection from the 6,464,443 fluid cell centres in the final solved field. Both use the absolute vertical increment. The solved increment subtracts Off with the same tangent. The 2 m/s cutoff is a diagnostic for the upper tail.

| Vortex | Face peak | Face 99th percentile | Faces above 2 m/s | Solved peak | Solved cells above 2 m/s |
|---|---:|---:|---:|---:|---:|
| Symmetric raw | 5.39 | 2.97 | 2,254 | 3.80 | 2,233 |
| Symmetric 2× | 3.04 | 1.82 | 238 | 3.00 | 217 |
| Symmetric 1× | 2.76 | 1.69 | 27 | 2.73 | 21 |
| Skew raw | 3.20 | 2.26 | 1,098 | 2.93 | 1,055 |
| Skew 2× | 2.34 | 1.39 | 13 | 2.31 | 10 |
| Skew 1× | 2.13 | 1.30 | 3 | 2.10 | 2 |

The original tangent gave the same exceedance counts. The skew 1× taper changed 16,212 of 102,620 edge potentials and reduced the RMS horizontal face increment by 2.3%. Its largest solved vertical increment moved from (320041.5, 6397874.5, 9.5) to (319978.5, 6397916.5, 6.5) m. The peak **total** absolute vertical velocity remained near 9.21 m/s at (319868.5, 6397958.5, 22.5) m, including with circulation disabled. That separate peak warrants its own attribution test.

### Speed and direction against dtcc-sim

Horizontal vector RMSE in m/s includes calm samples and weights the three plane mean squared errors equally. The pooled columns cover the same three southeast gaps with 854, 872 and 872 shared points.

| Vortex | Original pooled | Signed pooled | Signed 1.75 m | Signed 5 m | Signed 10 m |
|---|---:|---:|---:|---:|---:|
| Legacy | 2.345 | 1.578 | 1.245 | 1.437 | 1.963 |
| Off | 1.842 | 1.105 | 1.217 | 1.086 | 1.001 |
| Symmetric raw | 1.796 | 0.959 | 0.891 | 0.907 | 1.069 |
| Symmetric 2× | 1.807 | 0.964 | 0.888 | 0.920 | 1.072 |
| Symmetric 1× | 1.821 | 0.972 | 0.884 | 0.948 | 1.075 |
| Skew raw | 1.758 | 0.900 | 0.777 | 0.905 | 1.003 |
| Skew 2× | 1.764 | 0.900 | 0.778 | 0.902 | 1.005 |
| Skew 1× | 1.775 | 0.903 | 0.778 | 0.911 | 1.006 |

| Height | Signed skew speed MAE, raw → 1× | Signed skew median direction error, raw → 1× | Original skew median direction error, raw → 1× |
|---|---:|---:|---:|
| 1.75 m | 0.337 → 0.338 m/s | 11.5° → 11.1° | 72.2° → 72.4° |
| 5 m | 0.530 → 0.533 m/s | 12.5° → 12.4° | 93.3° → 93.5° |
| 10 m | 0.701 → 0.704 m/s | 9.6° → 9.7° | 168.7° → 168.6° |

The direction comparison requires at least 0.5 m/s in dtcc-sim and all 16 variants, giving 527, 614 and 612 moving points. The signed skew 1× whole-area vector RMSE is 1.357 m/s, unchanged to three decimals. The 10 m mean along-street component is still 1.545 m/s toward the south versus 0.903 m/s in dtcc-sim. At the original 10 m probe the vector stays near (+0.665, −1.533) m/s east and north versus (+0.635, −0.999) in dtcc-sim.

## AIJ wind-tunnel checks

All settings use the current grid relaxation and velocity stopping rule. This repeats all 46 configurations of A–E on a 2 m grid and all three D inflows on a 1 m grid. The 2 m D runs serve both comparisons. I used the converged benchmark as the primary test and omitted the older fixed-iteration campaign, which hit the iteration cap on every configuration of the previous study.

### Case D directions

All 96 runs converged. The split-fibre measurements contain 33 horizontal vectors at 0° inflow only. Both tapers and both unsmoothed profiles with either tangent retained **the same 15 probes within 30°** as production on both grids. Off retained 12. Comparing each taper with its own unsmoothed profile, the largest change in an individual direction error was 0.029°.

| Probe | 2 m production | 2 m signed skew 1× | 2 m signed symmetric 1× | 1 m production | 1 m signed skew 1× | 1 m signed symmetric 1× |
|---|---:|---:|---:|---:|---:|---:|
| 5 | 27.1° | 5.6° | 22.0° | 21.3° | 13.5° | 13.1° |
| 6 | 20.7° | 17.9° | 4.2° | 22.6° | 21.3° | 9.8° |
| 15 | 3.3° | 21.6° | 4.4° | 7.4° | 23.7° | 6.8° |
| 16 | 82.9° | 103.9° | 97.4° | 84.6° | 102.6° | 96.4° |

At 1 m resolution, mean error is 65.2° for production, 66.2° for signed skew 1× and 65.1° for signed symmetric 1×. At probe 15 the measured eastward velocity ratio is −0.052. Signed skew 1× still reverses the component (+0.019) while signed symmetric 1× retains its sign (−0.022). Both profiles still make probe 16 worse than production.

The oblique inflows have speed observations only. At 45° on the 1 m grid, the skew peak vertical increment fell from 3.14 to 0.93 m/s with the tighter taper. The symmetric peak fell from 4.10 to 1.22 m/s. At 22.5° no loops were active. The 1× profiles gave 91 of 198 thermistor hits with the original tangent and 88 with the signed tangent at 2 m, then 99 and 95 at 1 m. All of the sign-related losses were at 45°. Original symmetric 1× lost the single extra hit that the raw symmetric profile had gained on each grid.

### All AIJ cases at 2 m

All 736 runs converged. The combined experiment has 784 distinct AIJ solves, including the additional 48 Case D runs at 1 m. All 392 legacy, Off and raw control records matched their archived probe data exactly. The vortex was active in 38 of the 46 configurations for each sign and profile. The largest added divergence on the 2 m grid was 2.76 × 10⁻⁷ s⁻¹.

| Vortex | Peak added vertical velocity, raw → 2× → 1× | Face exceedances above 2 m/s, raw → 2× → 1× |
|---|---:|---:|
| Symmetric | 5.78 → 3.09 → 2.26 m/s | 297 → 290 → 33 |
| Skewed | 4.24 → 2.37 → 1.74 m/s | 77 → 10 → 0 |

Counts sum over runs for one sign and include each affected vertical face once per run. Both signs gave the same counts and peaks. The unchanged and smoothed variants used the same loop locations, including on the stretched vertical grids.

The [repository speed criteria](../docs/validation.md#acceptance-gates-for-model-changes) count hits within 25% of observed speed ratio or within 0.05 in speed ratio. The development score weights D thermistors, E before and E after equally. I applied the thermistor correction and used 2,000 paired bootstrap resamples over probes, keeping all directions for each probe together. Intervals are per comparison, without a multiple-testing adjustment.

| Vortex | Original vs production | Signed vs production |
|---|---:|---:|
| Off | +0.365 [+0.077, +0.703] | −0.375 [−1.223, +0.416] |
| Symmetric raw or 2× | +0.455 [+0.078, +0.937] | −0.453 [−1.287, +0.320] |
| Symmetric 1× | +0.313 [+0.052, +0.599] | −0.427 [−1.262, +0.358] |
| Skew raw, 2× or 1× | +0.260 [0.000, +0.547] | −0.427 [−1.267, +0.339] |

Numbers are percentage points with 95% intervals. The signed skew result is below production, with an interval spanning zero. The original skew lower bound is effectively zero, even though floating-point rounding makes the benchmark mark it as a pass. No variant triggered a formal harm flag. A and B were unchanged. In held-out C at 1H, skew 1× retained the raw profile’s 151 of 360 speed hits with either tangent, compared with 130 for production.

The paired comparison against the same unsmoothed vortex isolates the effect of tapering. For both skew variants and symmetric 2× the development hit-rate change was zero with either tangent. With symmetric 1×, the original tangent lost one D hit and gained one E hit. Because D has fewer observations, the weighted change was −0.142 percentage points [−0.521, +0.078]. The signed tangent gained one E hit, or +0.026 points [0.000, +0.078].

![AIJ development scores and four Case D direction checks](output/smooth-vortex/aij.png)

## Recommendation

Use the **1× slope limit with the skewed profile** for further experiments. It best suppresses the upper tail of the vertical increments while retaining almost all of the signed profile’s horizontal agreement with dtcc-sim. The 2× taper is a useful sensitivity check. Its small gap RMSE advantage over 1× comes with more large vertical increments. Keep the production solver unchanged.

The independent measurements support retaining the Case D direction hits but provide no clear speed benefit from smoothing. The AIJ comparisons here do not establish the correct vertical velocity. A useful next test would compare measured or resolved vertical profiles near oblique street ends, including the shape of the updraft. The along-street excess and the separate total vertical peak require their own tests.

## Reproduction and data

Run the [comparison driver](vortex_check.py) from the repository root with the [existing demo inputs](README.md) and AIJ harness from develop (d7636fc here).

```sh
.venv/bin/python dtcc-sim-comparison/vortex_check.py study --smooth --validation-dir .worktrees/openfoam-slope/validation
```

The driver copies the QES source to a temporary directory, builds the experiment there and reads the saved `output/sim.npz`. The earlier mass-vortex archives are optional and used to verify controls when present. Use `ideal` for the two-building tests, `demo` for the city comparison, `score` to rescore AIJ records and `plot` to redraw saved results. The AIJ modes are `velocity-2m` and `velocity-d`. In the CSVs, `loop50` and `skew25` denote the raw symmetric and skewed loops. Suffixes `-2x` and `-1x` give the slope limits. Legacy is `1.0`.

- [Central-column checks](output/smooth-vortex/ideal.csv), [grid refinement](output/smooth-vortex/grid.csv) and [cross sections](output/smooth-vortex/sections.csv)
- [Demo face audit](output/smooth-vortex/audit-demo.csv), [solved vertical velocities](output/smooth-vortex/solved-w.csv), [horizontal fields by height and region](output/smooth-vortex/demo.csv) and [pooled errors](output/smooth-vortex/pooled.csv)
- [Case D direction summary](output/smooth-vortex/velocity-d-angles.csv), [individual measured and simulated vectors](output/smooth-vortex/velocity-d-vectors.csv), [scores by inflow](output/smooth-vortex/velocity-d-directions.csv) and [Case D audit](output/smooth-vortex/velocity-d-audit.csv)
- [All AIJ speed scores](output/smooth-vortex/velocity-2m-scores.csv), [comparison with production](output/smooth-vortex/velocity-2m-benefit.csv), [comparison with unsmoothed profiles](output/smooth-vortex/velocity-2m-vs-raw.csv) and [full 2 m audit](output/smooth-vortex/velocity-2m-audit.csv)
