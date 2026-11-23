# Comfort streak experiment

The buffered LM city surrounds a 250 × 250 m EPSG:3006 assessment area with southwest corner (319845, 6397785). The frozen Open-Meteo ERA5 series contains all 8,760 paired hours from 2025-10-01 00:00 UTC through 2026-09-30 23:00 UTC. Each assessment used the same 16 meteorological directions, 5 m/s reference speed and the Lawson 2019 worst-season product at 1.5 m. [Frozen input hashes](inputs/manifest.json)

The two baseline captures reproduce the original investigation’s published classes and directional mean and GEM values. All 160 runs converged. The comparison verifies the effective native setting for each direction, grid coordinates, solver specifications, simulated building footprints, validity masks and the SHA-256 hashes of the inputs and executed extension.

Lawson labels class 3 “walking” and class 4 “uncomfortable”. The investigation’s “strolling or worse” threshold corresponds to classes ≥3. Baseline class ≥3 covers 5,431/40,938 at 1 m and 583/10,247 at 2 m.

## Gate results

| Spread | S1 wake-step reductions at 247.5°, 270° | S2 class ≥3 at 1 m, 2 m | S2 gap (pp) | S3 open-ground ridge reductions at 247.5°, 270° | S4 mean-only class changes |
|---:|---|---|---:|---|---:|
| 0 | 0.0%, 0.0% | 5,431/40,938, 583/10,247 | 7.58 | 0.0%, 0.0% | 0/40,938 (0.00%) |
| 0.036 | 4.4%, 14.9% | 4,671/40,938, 521/10,247 | 6.33 | 23.1%, 54.8% | 2,349/40,938 (5.74%) |
| 0.072 | 12.1%, 33.2% | 4,575/40,938, 524/10,247 | 6.06 | 17.3%, 53.7% | 3,172/40,938 (7.75%) |
| 0.144 | 15.5%, 43.3% | 4,841/40,938, 575/10,247 | 6.21 | 4.5%, 55.6% | 4,165/40,938 (10.17%) |
| 0.2 | 16.4%, 44.8% | 5,027/40,938, 625/10,247 | 6.18 | 5.4%, 58.1% | 4,680/40,938 (11.43%) |

Only c = 0.072 was gated. S1 **FAIL**, S2 **FAIL**, S3 **FAIL**, S4 **PASS**. S1 requires at least 80% fewer steps on each frozen wake subset and no increase over all pairs. S2 requires a gap ≤3.79 pp. S3 requires at least 50% fewer ridges in each selected direction. S4 allows ≤10% of assessed cells to change mean-only class.

![Worst-season Lawson comfort on the two grids](comfort.png)

![Streamwise standard deviation for three wind directions in the northeast assessment window](sigma_zoom.png)

## Speed steps and residual attribution

The primary S1 calculation uses the entire buffered 570 × 570 simulation plane, matching the original investigation. Horizontal speed is hypot(u, v). A pair is eligible when both endpoints are common fluid with finite horizontal speed, and joins the frozen wake subset when either baseline endpoint has flag 4 or 5. Each horizontal or vertical pair enters once, with a strict 1 m/s threshold.

| Wind from | Extent | Baseline wake subset | Blended wake subset | Baseline all fluid | Blended all fluid |
|---:|---|---:|---:|---:|---:|
| 247.5° | buffered | 5,241/215,697 | 4,608/215,697 | 9,996/483,072 | 9,496/483,072 |
| 247.5° | assessment | 1,427/56,805 | 1,516/56,805 | 2,749/79,929 | 2,891/79,929 |
| 270° | buffered | 5,147/203,429 | 3,437/203,429 | 7,380/483,072 | 5,626/483,072 |
| 270° | assessment | 1,260/52,856 | 854/52,856 | 1,590/79,929 | 1,144/79,929 |

| Residual pair after blending | 247.5° | 270° |
|---|---:|---:|
| fluid / fluid | 1,277 | 1,597 |
| sidewall / sidewall | 1,487 | 415 |
| cavity / fluid | 1,030 | 837 |
| canyon / canyon | 1,282 | 462 |
| canyon / cavity | 731 | 600 |
| fluid / sidewall | 780 | 255 |
| cavity / cavity | 463 | 258 |
| canyon / fluid | 311 | 354 |
| canyon / far wake | 362 | 233 |
| fluid / upwind cavity | 390 | 129 |
| far wake / far wake | 284 | 161 |
| upwind cavity / upwind cavity | 324 | 28 |
| far wake / fluid | 138 | 128 |
| cavity / sidewall | 161 | 90 |
| canyon / sidewall | 138 | 6 |
| canyon / upwind cavity | 136 | 6 |
| far wake / sidewall | 93 | 20 |
| cavity / far wake | 12 | 36 |
| sidewall / upwind cavity | 38 | 5 |
| far wake / upwind cavity | 32 | 6 |
| cavity / upwind cavity | 27 | 0 |

Pairs involving at least one canyon or sidewall endpoint account for 58.1% and 43.5% of the remaining buffered steps at 247.5° and 270°. These locations provide a target for a separate canyon/sidewall study. Pair labels identify where steps survive. A controlled ablation would be needed to attribute their physical cause.

## Directional gust ridges

A ridge centre exceeds its original-plane 5 × 5 median by more than 0.5 m/s. The open-ground gate uses assessed fluid centres at least 10 m from the canonical simulated footprint polygons, including their concave outlines. The dataset fills source courtyards while preparing these polygons. All 25 stencil values must be in bounds, valid and finite in both runs. The full-plane diagnostic reproduces the investigation’s reflected-boundary median and zero-filled invalid neighbours. Its denominator includes all 62,500 cells of the 250 × 250 assessment.

| Wind from | Baseline open | Blended open | Relative reduction | Baseline full plane | Blended full plane |
|---:|---:|---:|---:|---:|---:|
| 0° | 99/16,948 | 0/16,948 | 100.0% | 3,831/62,500 | 2,865/62,500 |
| 22.5° | 185/16,948 | 39/16,948 | 78.9% | 3,847/62,500 | 2,948/62,500 |
| 45° | 433/16,948 | 182/16,948 | 58.0% | 4,040/62,500 | 3,309/62,500 |
| 67.5° | 607/16,948 | 333/16,948 | 45.1% | 4,492/62,500 | 4,124/62,500 |
| 90° | 309/16,948 | 90/16,948 | 70.9% | 3,761/62,500 | 2,901/62,500 |
| 112.5° | 212/16,948 | 30/16,948 | 85.8% | 3,903/62,500 | 3,099/62,500 |
| 135° | 178/16,948 | 49/16,948 | 72.5% | 4,383/62,500 | 3,530/62,500 |
| 157.5° | 237/16,948 | 139/16,948 | 41.4% | 4,539/62,500 | 4,198/62,500 |
| 180° | 152/16,948 | 11/16,948 | 92.8% | 3,927/62,500 | 2,766/62,500 |
| 202.5° | 242/16,948 | 78/16,948 | 67.8% | 3,698/62,500 | 2,611/62,500 |
| 225° | 473/16,948 | 188/16,948 | 60.3% | 3,501/62,500 | 2,813/62,500 |
| 247.5° | 515/16,948 | 426/16,948 | 17.3% | 4,182/62,500 | 4,288/62,500 |
| 270° | 270/16,948 | 125/16,948 | 53.7% | 3,462/62,500 | 2,732/62,500 |
| 292.5° | 297/16,948 | 136/16,948 | 54.2% | 3,949/62,500 | 2,955/62,500 |
| 315° | 362/16,948 | 157/16,948 | 56.6% | 4,403/62,500 | 3,579/62,500 |
| 337.5° | 276/16,948 | 134/16,948 | 51.4% | 4,688/62,500 | 4,353/62,500 |

[Exact counts, denominators and residual pairs for every variant](metrics.json) · [Directional convergence, effective settings and capture hashes](capture_provenance.json)

The primary passed the 16-direction offline runtime gate. [Default identity and full timing results](identity_and_cost.md)

## Reproduction

The measured archives are in `final-captures/`. To repeat the experiment in a separate folder, run the following commands from the repository root with the checked-in frozen inputs and six OpenMP threads.

```sh
for c in 0 0.036 0.072 0.144 0.2; do
  for h in 1 2; do
    OMP_NUM_THREADS=6 .venv/bin/python experiments/comfort_streaks/run_streaks.py \
      --resolution "$h" --wake-blend "$c" --out "experiments/comfort_streaks/reproduction/captures/c$c-r$h"
  done
done
.venv/bin/python experiments/comfort_streaks/report.py \
  --captures experiments/comfort_streaks/reproduction/captures --out experiments/comfort_streaks/reproduction
.venv/bin/python experiments/comfort_streaks/time_pairs.py \
  --out experiments/comfort_streaks/reproduction/timings --threads 6
```

## Screening a proposed use

The [decision map](decision_map.png) compares the published worst-season Lawson classes from
the default 1 m and 2 m runs for four proposed activities. Each coarse class covers its
four aligned fine cells. A use exceeds the comfort criterion when the published class is
worse than the class for that activity. For example, a walking classification exceeds the
standing criterion. Cells assessed at only one resolution have their own legend entries.

For standing, both grids assessed 40,370 m². Both exceeded the criterion on 1,443 m²,
only the fine grid on 3,509 m², and only the coarse grid on 605 m². On 104 m² of the
1,443 m² flagged by both defaults, enabling the primary blend made both grids classify
the area as suitable for standing. Independent observations would be needed to determine
which classification is more accurate. The map represents sensitivity to grid spacing
within this model and weather year. The separate pedestrian safety assessment uses a
different exceedance criterion.

Run the [map generator](decision_map.py) with `--captures` pointing to the ten-capture
experiment directory and `--out` giving the destination PNG. Only the two default
captures are required.
