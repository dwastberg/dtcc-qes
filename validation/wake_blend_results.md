# AIJ wake-blend validation

The primary setting fails V1 on Case B at 1 m. Its hit rate fell from 0.51339 to 0.49554 on 224 matched observations. At 2 m it passes V1 for both isolated buildings. It fails V2 on seven of eight development headline rows in the fast screen. For Case D the split-fibre correlation fell from 0.54625 to 0.53461. For Case E after construction the mean-vector hit rate fell from 0.34687 to 0.31562 on the four diagonal directions.

V3 fails for Case D and Case E after construction. In Case E after construction, 41 of the 135 windiest matched observations were more than 20% too slow at the primary setting, compared with 36 at the control. In Case D the count rose from 16 to 18 out of 20. The primary passed both tail criteria for Case E before construction.

All 242 distinct solves used the same Release OpenMP extension, four requested threads, wake code 2, turbulence enabled, and the published AIJ fixed-work solver settings. The native module SHA-256 was `4dad571d77809498d75b0488670cf70e712fe2826d264d48d7f4c25c699e32b8` and the execution fingerprint was `23afe5b08b1b8a27f45077dab875d62680c5f8a7ab955bf330d691d55944a4d7`. The fast screen covered 22 runs per coefficient. The all-direction tail comparison covered Case D at three directions and both Case E states at 16 directions each. The grid comparison covered both isolated buildings at four spacings for the control and primary setting.

At each spacing the loader checked the canonical key, serialized spec, execution fingerprint, effective wake code, both recorded spread values, and turbulence output. Comparisons required the same probe IDs, measured values, directions and finite-pair masks. Cases A, B and C were held out. Only the predeclared primary coefficient 0.072 was gated. The control and all sensitivities appear alongside it.

## Fast screen at 2 m

The primary failed seven of the eight development headline comparisons, so the conditional 92-run campaigns were skipped. Case E uses the four diagonal directions per state in this table. The full-direction results for its windy tail follow below. Case C is descriptive. For A and B, q and R may each fall by 0.01. For D and E, the tolerance is 0.01 for each loss in q, R or FAC2 and for each increase in absolute bias, absolute FB or absolute distance of slope from one. Decisions use unrounded scores. The hit rate q is the fraction of pairs with errors within 25% of the measurement or within 0.05 in normalized units. R is the Pearson correlation. FAC2 is the fraction of simulated values within a factor of two of positive measurements. Bias is simulated minus measured, FB is positive for underprediction, and slope regresses measured on simulated.

### Held out

| Spacing (m) | Comparison | c | Pairs | q | R | Primary criterion |
|---|---|---|---|---|---|---|
| 2 | A-K | 0 | 186 | 0.68280 | 0.88663 | — |
| 2 | A-K | 0.072 | 186 | 0.72581 | 0.90150 | PASS |
| 2 | A-K | 0.036 | 186 | 0.70430 | 0.89253 | — |
| 2 | A-K | 0.144 | 186 | 0.72043 | 0.90821 | — |
| 2 | A-K | 0.2 | 186 | 0.67742 | 0.90134 | — |
| 2 | B-K | 0 | 224 | 0.50446 | 0.74365 | — |
| 2 | B-K | 0.072 | 224 | 0.49554 | 0.74781 | PASS |
| 2 | B-K | 0.036 | 224 | 0.50446 | 0.74561 | — |
| 2 | B-K | 0.144 | 224 | 0.48661 | 0.74348 | — |
| 2 | B-K | 0.2 | 224 | 0.47768 | 0.73514 | — |
| 2 | C-0H-thermistor-K | 0 | 360 | 0.33333 | 0.52129 | — |
| 2 | C-0H-thermistor-K | 0.072 | 360 | 0.34167 | 0.54401 | — |
| 2 | C-0H-thermistor-K | 0.036 | 360 | 0.33611 | 0.52768 | — |
| 2 | C-0H-thermistor-K | 0.144 | 360 | 0.39167 | 0.57243 | — |
| 2 | C-0H-thermistor-K | 0.2 | 360 | 0.41667 | 0.58282 | — |
| 2 | C-0H-thermistor-K_scalar | 0 | 360 | 0.29167 | 0.45836 | — |
| 2 | C-0H-thermistor-K_scalar | 0.072 | 360 | 0.30556 | 0.48958 | — |
| 2 | C-0H-thermistor-K_scalar | 0.036 | 360 | 0.30556 | 0.46673 | — |
| 2 | C-0H-thermistor-K_scalar | 0.144 | 360 | 0.40833 | 0.50980 | — |
| 2 | C-0H-thermistor-K_scalar | 0.2 | 360 | 0.43333 | 0.51208 | — |
| 2 | C-1H-thermistor-K | 0 | 360 | 0.29444 | 0.39119 | — |
| 2 | C-1H-thermistor-K | 0.072 | 360 | 0.28333 | 0.40871 | — |
| 2 | C-1H-thermistor-K | 0.036 | 360 | 0.29167 | 0.39059 | — |
| 2 | C-1H-thermistor-K | 0.144 | 360 | 0.27222 | 0.43083 | — |
| 2 | C-1H-thermistor-K | 0.2 | 360 | 0.28611 | 0.43476 | — |
| 2 | C-1H-thermistor-K_scalar | 0 | 360 | 0.30833 | 0.23678 | — |
| 2 | C-1H-thermistor-K_scalar | 0.072 | 360 | 0.31111 | 0.26174 | — |
| 2 | C-1H-thermistor-K_scalar | 0.036 | 360 | 0.30556 | 0.23471 | — |
| 2 | C-1H-thermistor-K_scalar | 0.144 | 360 | 0.30000 | 0.28452 | — |
| 2 | C-1H-thermistor-K_scalar | 0.2 | 360 | 0.33056 | 0.28180 | — |
| 2 | C-2H-thermistor-K | 0 | 360 | 0.25278 | 0.19287 | — |
| 2 | C-2H-thermistor-K | 0.072 | 360 | 0.23611 | 0.20102 | — |
| 2 | C-2H-thermistor-K | 0.036 | 360 | 0.23889 | 0.19474 | — |
| 2 | C-2H-thermistor-K | 0.144 | 360 | 0.21667 | 0.20256 | — |
| 2 | C-2H-thermistor-K | 0.2 | 360 | 0.21111 | 0.19023 | — |
| 2 | C-2H-thermistor-K_scalar | 0 | 360 | 0.32778 | 0.14627 | — |
| 2 | C-2H-thermistor-K_scalar | 0.072 | 360 | 0.30278 | 0.14212 | — |
| 2 | C-2H-thermistor-K_scalar | 0.036 | 360 | 0.33333 | 0.13883 | — |
| 2 | C-2H-thermistor-K_scalar | 0.144 | 360 | 0.27222 | 0.14729 | — |
| 2 | C-2H-thermistor-K_scalar | 0.2 | 360 | 0.29167 | 0.14517 | — |

### Development

| Spacing (m) | Comparison | c | Pairs | q | R | FAC2 | bias | FB | slope | Primary criterion |
|---|---|---|---|---|---|---|---|---|---|---|
| 2 | D-split_fibre | 0 | 33 | 0.27273 | 0.54625 | 0.60606 | 0.07684 | -0.22919 | 0.36086 | — |
| 2 | D-split_fibre | 0.072 | 33 | 0.30303 | 0.53461 | 0.60606 | 0.06132 | -0.18724 | 0.37380 | FAIL R |
| 2 | D-split_fibre | 0.036 | 33 | 0.30303 | 0.54186 | 0.60606 | 0.07432 | -0.22250 | 0.35802 | — |
| 2 | D-split_fibre | 0.144 | 33 | 0.36364 | 0.55407 | 0.63636 | 0.02773 | -0.08926 | 0.42630 | — |
| 2 | D-split_fibre | 0.2 | 33 | 0.30303 | 0.55948 | 0.63636 | 0.00554 | -0.01848 | 0.44188 | — |
| 2 | D-thermistor-K | 0 | 198 | 0.23737 | 0.42588 | 0.56061 | -0.16256 | 0.43622 | 0.38334 | — |
| 2 | D-thermistor-K | 0.072 | 198 | 0.23737 | 0.43644 | 0.56061 | -0.17176 | 0.46667 | 0.41843 | FAIL FB |
| 2 | D-thermistor-K | 0.036 | 198 | 0.22727 | 0.42471 | 0.58081 | -0.16469 | 0.44321 | 0.38649 | — |
| 2 | D-thermistor-K | 0.144 | 198 | 0.20707 | 0.47738 | 0.54040 | -0.18431 | 0.50948 | 0.50610 | — |
| 2 | D-thermistor-K | 0.2 | 198 | 0.21717 | 0.49327 | 0.53535 | -0.18714 | 0.51933 | 0.55384 | — |
| 2 | D-thermistor-K_operator | 0 | 198 | 0.45960 | 0.42081 | 0.91414 | -0.04377 | 0.10132 | 0.49436 | — |
| 2 | D-thermistor-K_operator | 0.072 | 198 | 0.45960 | 0.43786 | 0.92424 | -0.05191 | 0.12130 | 0.55645 | FAIL FB |
| 2 | D-thermistor-K_operator | 0.036 | 198 | 0.47475 | 0.42130 | 0.91919 | -0.04553 | 0.10560 | 0.50209 | — |
| 2 | D-thermistor-K_operator | 0.144 | 198 | 0.46465 | 0.47279 | 0.93434 | -0.06331 | 0.14993 | 0.67868 | — |
| 2 | D-thermistor-K_operator | 0.2 | 198 | 0.46465 | 0.48342 | 0.93939 | -0.06690 | 0.15909 | 0.73916 | — |
| 2 | D-thermistor-K_scalar | 0 | 198 | 0.25253 | 0.39845 | 0.66667 | -0.11550 | 0.29155 | 0.37417 | — |
| 2 | D-thermistor-K_scalar | 0.072 | 198 | 0.28283 | 0.39659 | 0.66667 | -0.13195 | 0.34013 | 0.39470 | FAIL bias, FB |
| 2 | D-thermistor-K_scalar | 0.036 | 198 | 0.28283 | 0.39050 | 0.71212 | -0.11800 | 0.29878 | 0.37292 | — |
| 2 | D-thermistor-K_scalar | 0.144 | 198 | 0.28283 | 0.42508 | 0.60606 | -0.15255 | 0.40393 | 0.45479 | — |
| 2 | D-thermistor-K_scalar | 0.2 | 198 | 0.27273 | 0.43231 | 0.59091 | -0.15760 | 0.42012 | 0.48598 | — |
| 2 | E-before-thermistor-K | 0 | 320 | 0.17500 | 0.58277 | 0.69688 | 0.16824 | -0.40353 | 0.30762 | — |
| 2 | E-before-thermistor-K | 0.072 | 320 | 0.17813 | 0.57363 | 0.68125 | 0.18043 | -0.42653 | 0.31349 | FAIL FAC2, bias, FB |
| 2 | E-before-thermistor-K | 0.036 | 320 | 0.16875 | 0.57736 | 0.67812 | 0.17639 | -0.41899 | 0.30943 | — |
| 2 | E-before-thermistor-K | 0.144 | 320 | 0.17813 | 0.56248 | 0.67812 | 0.18889 | -0.44212 | 0.32029 | — |
| 2 | E-before-thermistor-K | 0.2 | 320 | 0.16562 | 0.55355 | 0.67500 | 0.19495 | -0.45309 | 0.32513 | — |
| 2 | E-before-thermistor-K_scalar | 0 | 320 | 0.08438 | 0.42995 | 0.52812 | 0.30613 | -0.63008 | 0.32224 | — |
| 2 | E-before-thermistor-K_scalar | 0.072 | 320 | 0.10312 | 0.44013 | 0.53750 | 0.29408 | -0.61288 | 0.32833 | PASS |
| 2 | E-before-thermistor-K_scalar | 0.036 | 320 | 0.08750 | 0.43694 | 0.53438 | 0.30063 | -0.62227 | 0.32901 | — |
| 2 | E-before-thermistor-K_scalar | 0.144 | 320 | 0.10625 | 0.42343 | 0.55625 | 0.29161 | -0.60930 | 0.31508 | — |
| 2 | E-before-thermistor-K_scalar | 0.2 | 320 | 0.10000 | 0.40752 | 0.54375 | 0.29330 | -0.61174 | 0.30696 | — |
| 2 | E-after-thermistor-K | 0 | 320 | 0.34687 | 0.52400 | 0.74375 | 0.04497 | -0.09821 | 0.41271 | — |
| 2 | E-after-thermistor-K | 0.072 | 320 | 0.31562 | 0.50428 | 0.74375 | 0.06174 | -0.13243 | 0.41419 | FAIL q, R, bias, FB |
| 2 | E-after-thermistor-K | 0.036 | 320 | 0.32812 | 0.51197 | 0.74687 | 0.05694 | -0.12276 | 0.41266 | — |
| 2 | E-after-thermistor-K | 0.144 | 320 | 0.32812 | 0.49033 | 0.76250 | 0.06893 | -0.14671 | 0.41840 | — |
| 2 | E-after-thermistor-K | 0.2 | 320 | 0.32812 | 0.48376 | 0.77500 | 0.07403 | -0.15671 | 0.42510 | — |
| 2 | E-after-thermistor-K_scalar | 0 | 320 | 0.27500 | 0.42905 | 0.72813 | 0.18905 | -0.35677 | 0.43924 | — |
| 2 | E-after-thermistor-K_scalar | 0.072 | 320 | 0.27813 | 0.41358 | 0.74687 | 0.17799 | -0.33944 | 0.42712 | FAIL R, slope |
| 2 | E-after-thermistor-K_scalar | 0.036 | 320 | 0.25312 | 0.41007 | 0.73125 | 0.18562 | -0.35143 | 0.42781 | — |
| 2 | E-after-thermistor-K_scalar | 0.144 | 320 | 0.27187 | 0.39304 | 0.72813 | 0.17232 | -0.33042 | 0.40254 | — |
| 2 | E-after-thermistor-K_scalar | 0.2 | 320 | 0.27187 | 0.38044 | 0.72500 | 0.17231 | -0.33040 | 0.39389 | — |

7 primary comparisons missed at least one criterion.

## Held-out grid study

V1 applies at 2 and 1 m. The 4 m and 0.5 m endpoints complete the V4 grid-spacing study. The comparison uses mean-vector magnitude divided by the reference speed at the building height.

### Held out

| Spacing (m) | Comparison | c | Pairs | q | R | Primary criterion |
|---|---|---|---|---|---|---|
| 4 | A-K | 0 | 186 | 0.77419 | 0.88161 | — |
| 4 | A-K | 0.072 | 186 | 0.76882 | 0.89357 | — |
| 4 | B-K | 0 | 224 | 0.51786 | 0.75953 | — |
| 4 | B-K | 0.072 | 224 | 0.50893 | 0.76172 | — |
| 2 | A-K | 0 | 186 | 0.68280 | 0.88663 | — |
| 2 | A-K | 0.072 | 186 | 0.72581 | 0.90150 | PASS |
| 2 | B-K | 0 | 224 | 0.50446 | 0.74365 | — |
| 2 | B-K | 0.072 | 224 | 0.49554 | 0.74781 | PASS |
| 1 | A-K | 0 | 186 | 0.66129 | 0.86419 | — |
| 1 | A-K | 0.072 | 186 | 0.69355 | 0.88222 | PASS |
| 1 | B-K | 0 | 224 | 0.51339 | 0.73279 | — |
| 1 | B-K | 0.072 | 224 | 0.49554 | 0.73884 | FAIL q |
| 0.5 | A-K | 0 | 186 | 0.66667 | 0.84049 | — |
| 0.5 | A-K | 0.072 | 186 | 0.68817 | 0.86396 | — |
| 0.5 | B-K | 0 | 224 | 0.50446 | 0.72519 | — |
| 0.5 | B-K | 0.072 | 224 | 0.49554 | 0.73221 | — |

1 primary comparison missed a criterion.

## Windy tail at 2 m

V3 selects observations at or above the 90th percentile of measured thermistor K, including ties. Relative bias is the simulated mean divided by the measured mean, minus one. A primary treatment passes when its mean underprediction and share more than 20% slow each stay at or below the control level.

### Development

| Spacing (m) | Comparison | c | Pairs | Tail n | Relative bias | Share >20% slow | Primary criterion |
|---|---|---|---|---|---|---|---|
| 2 | D-thermistor-K | 0 | 198 | 20 | -0.41605 | 0.80000 | — |
| 2 | D-thermistor-K | 0.072 | 198 | 20 | -0.43498 | 0.90000 | FAIL mean, slow share |
| 2 | D-thermistor-K | 0.036 | 198 | 20 | -0.42755 | 0.90000 | — |
| 2 | D-thermistor-K | 0.144 | 198 | 20 | -0.44638 | 0.90000 | — |
| 2 | D-thermistor-K | 0.2 | 198 | 20 | -0.45698 | 0.90000 | — |
| 2 | E-before-thermistor-K | 0 | 1280 | 149 | 0.27497 | 0.04027 | — |
| 2 | E-before-thermistor-K | 0.072 | 1280 | 149 | 0.27821 | 0.03356 | PASS |
| 2 | E-before-thermistor-K | 0.036 | 1280 | 149 | 0.27806 | 0.03356 | — |
| 2 | E-before-thermistor-K | 0.144 | 1280 | 149 | 0.27533 | 0.02685 | — |
| 2 | E-before-thermistor-K | 0.2 | 1280 | 149 | 0.27197 | 0.02013 | — |
| 2 | E-after-thermistor-K | 0 | 1280 | 135 | -0.11849 | 0.26667 | — |
| 2 | E-after-thermistor-K | 0.072 | 1280 | 135 | -0.12789 | 0.30370 | FAIL mean, slow share |
| 2 | E-after-thermistor-K | 0.036 | 1280 | 135 | -0.12298 | 0.26667 | — |
| 2 | E-after-thermistor-K | 0.144 | 1280 | 135 | -0.13620 | 0.30370 | — |
| 2 | E-after-thermistor-K | 0.2 | 1280 | 135 | -0.14278 | 0.33333 | — |

2 primary comparisons missed at least one criterion.

## Reproduction

From the repository root with validation dependencies and the local AIJ workbooks installed, run the following against a single build. The five fast campaigns, supplemental grid records and full-direction tail records share the same output root per coefficient.

```sh
export OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE
out=validation/output/wake-blend-final
for c in 0 0.072 0.036 0.144 0.2; do
    .venv/bin/python validation/run_full_validation.py --fast --wake-blend "$c" --output-root "$out/$c"
done
.venv/bin/python validation/wake_blend_comparison.py --output-root "$out" --stage fast
.venv/bin/python validation/wake_blend_comparison.py --output-root "$out" --stage grid --solve
.venv/bin/python validation/wake_blend_comparison.py --output-root "$out" --stage tail --solve
```
