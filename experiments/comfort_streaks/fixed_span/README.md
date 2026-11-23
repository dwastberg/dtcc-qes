# Fixed-distance gust experiment

**The 8 m span largely removes the open-ground streaks. Use it to diagnose grid-sensitive warnings. Clearing a location for standing on the strength of the smoother map would lose some supported warnings.**

| City outcome | Original 1 m | 8 m span, 1 m | Original 2 m | 8 m span, 2 m |
|---|---:|---:|---:|---:|
| Unsuitable for standing, assessed area | 13.27% | 8.72% | 5.69% | 3.69% |
| Gust ridge cells, wind from 247.5° | 515 | 51 | 105 | 23 |
| Gust ridge cells, wind from 270° | 270 | 15 | 35 | 3 |
| Gust ridge cells summed over 16 headings | 4,847 | 287 | 612 | 88 |
| Standing-warning cells with a majority of suitable neighbours in a 5 × 5 window on open ground | 220 | 1 | 21 | 0 |

All 32 city solves for the fixed-span model converged. All directional mean-speed fields, horizontal speeds, mean-only comfort classes, flags and assessment coverage matched the original on each grid. The denominator for standing suitability was 40,938 cells at 1 m and 10,247 at 2 m. The directional ridge denominator per heading was 16,948 and 4,139, respectively. Of the original wake-blend comfort gates, the fixed-span estimator passes S3 (ridge reduction) and S4 (mean-only classes). The resolution gap fell from 7.58 to 5.03 percentage points, above the S2 target of 3.79. S1 measures changes to mean-flow steps and is outside the gust-only objective.

Of the 1,443 m² where both original maps exceeded the standing criterion, both fixed-span maps still warned on 929 m², one warned on 286 m², and both cleared 228 m². No coverage was lost. Both fixed-span maps also cleared 11 of the 25 m² where both originals rated conditions uncomfortable for walking. These are changes in model decisions at the same locations. The city case has no measured seasonal comfort labels.

| Wind-tunnel case | High-exposure measured points | Original → fixed detected, 1 m | Original → fixed detected, 2 m |
|---|---:|---:|---:|
| A | 6 | 2 → 2 | 3 → 2 |
| B | 12 | 3 → 3 | 2 → 2 |
| D | 4 | 4 → 4 | 4 → 4 |

All 208 pedestrian measurements were assessed by both builds on both grids without a nearest-cell fallback. Average absolute error in the directional exposure proxy improved in each case at each spacing, while hotspot detection remained weak in A and B. At A probe 2040 (x = 20 m, y = −10 m), the measured proxy was 0.841 against a cutoff of 0.825. The 2 m prediction fell from 0.856 to 0.759. Both 1 m models also missed this point. Across the two grids, the original detected 10 of 22 high-exposure points and the fixed span detected 9. Twelve points were missed by all four predictions.

The standing review map retains every warning from either estimator or grid. It distinguishes 937 m² where both fixed-span grids warn, 5,428 m² with other warnings to review, 34,768 m² where all four maps fit standing, and 21,367 m² with incomplete coverage and no available warning. Agreement describes the model runs. For a proposed seating area or entrance where a clearance matters, check a downgraded hotspot against local wind evidence.

[Paired comfort maps](comfort_maps.png) · [Directional gust ridges](gust_ridges.png) · [Standing review map](standing_review.png) · [Exact counts and fingerprints](metrics.json)

## Tests

The native stencil test passed for affine velocity fields, a sharp jump, interpolation between cells, a blocked path on either side, and local fallbacks at domain limits and coarse spacing. The installed solver passed all 249 selected comfort and turbulence tests. The isolated build passed 241. Eight audited physics fixtures rejected its changed native identity before comparing fields. The recorded production fixtures still describe the original solver.

## Method

The experimental QES-Turb build estimates the six horizontal velocity gradients over an 8 m span. The two samples lie 4 m on either side of each fluid cell. Each sample interpolates cell-centred velocities reconstructed from the staggered velocity faces. A step of a given amplitude therefore gives the same gradient on the 1 m and 2 m grids when the span has full support. The 8 m span was selected before running the comparison. It is an experimental length, without a site-specific calibration.

Each axis falls back to the existing local derivative if its path or interpolation donors cross a solid, leave the supported interior, or the half-span is smaller than one grid interval. The usual vertical derivatives and wall treatment still apply. The modification runs after the mean-flow solution. The native wake model uses its default settings, including zero wake blend.

The frozen city case covers 250 × 250 m, 16 wind directions, 8,760 hours and the worst-season Lawson 2019 classification at 1.5 m. A walking or uncomfortable class exceeds the standing criterion. The comparison checks cell alignment, geometry, directional solver settings, convergence diagnostics, mean fields, mean-only classes and coverage. A directional ridge is a cell whose streamwise standard deviation exceeds its 5 × 5 neighbourhood median by more than 0.5 m/s. The neighbourhood must have common valid support and the centre must be assessed and at least 10 m from a footprint. Counts compare estimators within each grid. A 5 × 5 stencil covers a different physical area on each grid.

The independent check uses 2 m-high AIJ split-fibre probes from cases A, B and D under a single inflow direction along +x. It includes the measured horizontal pedestrian sections in A/B and the measured D probes. For each case, the screening cutoff is the 90th percentile of the measured proxy `max(|Uₓ|, (|Uₓ| + 3σₓ)/1.85) / U_ref`. The predictions use the same component and their own approach reference speed. This permits a direct comparison with the measured variance without inferring the missing covariances. The proxy ranks directional exposures. The tunnel data contain neither measured peak gusts nor seasonal suitability labels. All 12 paired model runs used the velocity stopping rule and converged. The hashes of the full 3D mean velocity matched within each pair. An initial fixed-iteration pilot hit its multiplier-change limits and was excluded.

## Reproduction

From the repository root with the project environment installed, build the isolated candidate. The normal package supplies the control. To reproduce the analysis using archived controls, use the exact same control binary for the city and probes. Otherwise regenerate both controls with your installed package. Each city capture needs the frozen inputs in `experiments/comfort_streaks/inputs`.

```sh
study=experiments/comfort_streaks
work=build/gust-span
py=.venv/bin/python
"$py" "$study/fixed_span/build_candidate.py"
for h in 1 2; do
  OMP_NUM_THREADS=5 "$py" "$study/run_streaks.py" --resolution "$h" --wake-blend 0 --out "$work/control/c0-r$h"
  PYTHONPATH="$PWD/$work/package" OMP_NUM_THREADS=5 "$py" "$study/run_streaks.py" --resolution "$h" --wake-blend 0 --out "$work/r$h"
done
OMP_NUM_THREADS=2 "$py" "$study/fixed_span/probes.py" "$work/aij-legacy"
PYTHONPATH="$PWD/$work/package" OMP_NUM_THREADS=2 "$py" "$study/fixed_span/probes.py" "$work/aij-fixed"
"$py" "$study/fixed_span/compare.py" --work "$work" --baseline "$work/control" --out "$work/report"
c++ -std=c++17 -O2 "$study/fixed_span/test_fixed_span.cpp" -o "$work/test_fixed_span"
"$work/test_fixed_span"
```

The comparison rejects mismatched build fingerprints between city and tunnel runs. The geometric and mean-wind checks use exact equality, including matching missing values.

To run the same Python tests against either package, set `PYTHONPATH` to the candidate package for the experimental run and use the normal environment for the control.

```sh
.venv/bin/python -m pytest -q tests/test_comfort.py tests/test_comfort_dataset.py tests/test_comfort_results.py tests/test_comfort_streak_metrics.py tests/test_turbulence.py
```
