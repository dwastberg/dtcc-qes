# Code-2 wake-edge blend validation

**Keep `wake_blend` experimental and use the default `wake_blend=0` for comfort
maps.** The primary setting smooths the isolated-building wake, but misses the required
reductions in city speed jumps, comfort-map grid dependence and open-ground ridges. It
also changes the far-wake centreline beyond tolerance and fails the AIJ development
non-regression screen.

The primary treatment is `wake=2, wake_blend=0.072`. The control is the default code-2 wake at
`wake_blend=0`. Criteria and sensitivity coefficients were registered in the
[implementation plan](WAKE_EDGE_BLEND_PLAN.md). Results below use the AppleClang 17 Release
candidate, native identity `a9bf08ab3142a3403fb932a95c3301d7738a9de16df4e8d1b5c2ab6466933d3e`.
Both campaigns use the same installed extension, SHA-256
`4dad571d77809498d75b0488670cf70e712fe2826d264d48d7f4c25c699e32b8`.

## Comfort maps

All 64 control and primary directional solves converged across the two resolutions. S1
uses the full buffered simulation plane, which reproduces the original investigation's
9,996 and 7,380 baseline steps. S2–S4 use the 250 m × 250 m assessment area. The two arms
use the same city, 8,760 hours of weather, coordinates and validity masks. S2 uses class index ≥3,
called “strolling or worse” in the investigation and “walking” or “uncomfortable” in the
published Lawson 2019 classification.

| Gate | Corrected primary treatment against the control | Outcome |
|---|---|---|
| S1. Speed jumps over 1 m/s on baseline wake pairs | At 247.5°, 5,241 → 4,608 (12.08% fewer). At 270°, 5,147 → 3,437 (33.22% fewer). Both need ≥80%. The all-fluid counts also fell, from 9,996 → 9,496 and 7,380 → 5,626. | **Fail** |
| S2. Grid dependence of worst-season walking-or-worse share | The 1 m vs 2 m gap fell from 7.58 to 6.06 percentage points. It needed to reach ≤3.79. The candidate classified 4,575/40,938 cells at 1 m and 524/10,247 at 2 m as walking or uncomfortable. | **Fail** |
| S3. Open-ground turbulence ridges | At 247.5°, 515 → 426 (17.28% fewer). At 270°, 270 → 125 (53.70% fewer). Both directions need ≥50%. Each has 16,948 eligible centres. | **Fail** |
| S4. Mean-only comfort class stability | 3,172 of 40,938 assessed cells changed class (7.75%, limit 10%). | **Pass** |

All 160 directional solves converged across the ten captures. The sensitivity settings
use the same inputs. Only the prespecified primary setting is gated.

| Spread | S1 reduction at 247.5°, 270° | S2 gap (percentage points) | S3 reduction at 247.5°, 270° | S4 classes changed |
|---:|---|---:|---|---:|
| 0 | 0%, 0% | 7.58 | 0%, 0% | 0% |
| 0.036 | 4.4%, 14.9% | 6.33 | 23.1%, 54.8% | 5.74% |
| **0.072** | **12.1%, 33.2%** | **6.06** | **17.3%, 53.7%** | **7.75%** |
| 0.144 | 15.5%, 43.3% | 6.21 | 4.5%, 55.6% | 10.17% |
| 0.2 | 16.4%, 44.8% | 6.18 | 5.4%, 58.1% | 11.43% |

The maps show why the headings matter. Blending removes several long streaks at 270°.
At 247.5°, large speed jumps *inside the assessment area* increased from 2,749 to 2,891
even as their buffered-domain count fell. At that heading, 1,487 residual jumps had
sidewall labels at both endpoints and 1,282 had canyon labels at both endpoints.
Labels identify where to investigate next. They do not establish which parameterization
caused each jump in the solved field.
[Comfort maps](experiments/comfort_streaks/comfort.png) ·
[Turbulence zoom](experiments/comfort_streaks/sigma_zoom.png) ·
[Counts, denominators, residual attribution and reproduction](experiments/comfort_streaks/results.md)

## AIJ wind-tunnel validation

Each of the five settings completed the 22-case fast matrix with turbulence enabled.
The comparison matched probe identities and coverage and verified the requested setting
in both the run specification and the saved model metadata.

**V1 failed on held-out Case B at 1 m.** The hit rate q fell by 0.01786 against a maximum
drop of 0.01. Correlation improved on that case. Case A at both resolutions and Case B at
2 m passed both criteria.

| Held-out case | Grid | Probes | q, control → primary | R, control → primary |
|---|---:|---:|---|---|
| A | 2 m | 186 | 0.68280 → 0.72581 | 0.88663 → 0.90150 |
| A | 1 m | 186 | 0.66129 → 0.69355 | 0.86419 → 0.88222 |
| B | 2 m | 224 | 0.50446 → 0.49554 | 0.74365 → 0.74781 |
| B | 1 m | 224 | 0.51339 → 0.49554 | 0.73279 → 0.73884 |

**V2 failed on seven of eight development comparisons** at 2 m. Case D split-fibre
correlation fell from 0.54625 to 0.53461, and absolute fractional bias on the thermistor
vector comparison grew from 0.43622 to 0.46667. For Case E after redevelopment, q fell
from 0.34687 to 0.31562 and R fell from 0.52400 to 0.50428 on the same 320 observations.
The 92-run-per-setting campaigns required a passing primary fast screen, so the protocol
stopped that branch here.

**V3 failed in D and in E after construction.** On the windiest measured observations,
the share underpredicted by more than 20% rose from 80% to 90% in D (20 observations)
and from 26.67% to 30.37% in E after construction (135 observations). Their mean
underprediction also grew. E before construction passed both criteria on 149 tail
observations. This comparison used all three D directions and all 16 directions in
each E state.

**V4 is complete and report-only.** At 0.5 m the primary increased A's q and R
from 0.66667 and 0.84049 to 0.68817 and 0.86396. For B, q fell from 0.50446 to
0.49554 and R rose from 0.72519 to 0.73221. Across 4, 2, 1 and 0.5 m, B's primary q
was 0.50893, 0.49554, 0.49554 and 0.49554. Neither case showed a monotonic increase
in primary q with refinement.

All 242 distinct AIJ solves used the published fixed-work settings. This 2 m summary
shows how the held-out hit rates and development tail biases vary with the coefficient.
The AIJ report lists every headline score, matched sample count and grid spacing.

| Spread | Held-out A q | Held-out B q | D tail relative bias | E before tail relative bias | E after tail relative bias |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.68280 | 0.50446 | −0.41605 | +0.27497 | −0.11849 |
| 0.036 | 0.70430 | 0.50446 | −0.42755 | +0.27806 | −0.12298 |
| **0.072** | **0.72581** | **0.49554** | **−0.43498** | **+0.27821** | **−0.12789** |
| 0.144 | 0.72043 | 0.48661 | −0.44638 | +0.27533 | −0.13620 |
| 0.2 | 0.67742 | 0.47768 | −0.45698 | +0.27197 | −0.14278 |

[Held-out and development tables, grid study and reproduction commands](validation/wake_blend_results.md)

## Native and solved-field controls

| Gate | Result at 1 m and 0.5 m | Outcome |
|---|---|---|
| Peak far-wake lateral gradient before projection | Default 0.79905 → 1.41029 s⁻¹. Blended 0.19266 → 0.19354 s⁻¹. Fine/coarse ratios 1.765 and 1.005. | Pass |
| Peak far-wake lateral gradient after convergence | Default 0.77487 → 1.36698 s⁻¹. Blended 0.19768 → 0.20041 s⁻¹. Fine/coarse ratios 1.764 and 1.014, against limits ≥1.6 and ≤1.25. | Pass |
| Lateral deficit integral at 30 m | Blended vs tiny positive spread differs by 0.13% at each spacing (limit 3%). At 1 m the integrals are 27.418, 27.213 and 27.249 m for default, tiny and primary. At 0.5 m they are 27.285, 27.203 and 27.239 m. | Pass |
| Centreline speed from 1.2 to 2.4 local cavity lengths | Maximum blended vs tiny-spread deviation is 0.08835 and 0.08833 times inflow. Limit 0.01. Tiny-spread vs legacy deviations are below 0.0001. | **Fail** |
| Downstream recovery | Maximum adjacent horizontal step is 0.00660 and 0.00336 times inflow, against a 0.03 limit. The taper also restores a nonzero incoming vertical wind. | Pass |
| Geometry, rotation and component handling | Courtyard/notch, protected faces, outflow, low/tall obstacle controls including rotated probes, 22.5°/45° profiles and high-rise vertical velocity checks. | Pass |
| Parallel reproducibility | Identical face arrays and flags for one and four threads on the obstacle pair, including repeated four-thread runs. | Pass |
| Disabled option and default identity | 509 cases per backend/team and 5,508 records per comparison. Serial and OpenMP with 1, 2, 4 and 8 threads match the parent. Cross-backend and team comparisons also pass. | Pass |
| Default pedestrian-v1 requalification | 21 of 24 frozen S7 workers match. The same three `val_mixed_195` workers differ on the parent and candidate. All 24 match the current parent on fields, diagnostics and assessed control history. Production eligibility remains unqualified. | **Fail** |

The highest far-wake gradients use the predeclared 40–60 m transect behind the lee wall at
1.5 m height. In the wider 10–60 m diagnostic window the solved peaks are 2.54756 → 3.13074 s⁻¹
for the control and 0.62866 → 0.64761 s⁻¹ for the primary.

The centreline failure follows from the specified blur. At global x = 205 m on the 30 m wide fixture,
σ is 8.28 m and 7.0% of the Gaussian lies outside the building silhouette. The strips near the sides
also have a shorter cavity length and a weaker far-wake deficit. Direct numerical integration yields
a centreline speed of 0.83524 times inflow. The implementation gives 0.83552 and 0.83531 at the two
resolutions, compared with 0.74712 and 0.74697 for legacy code 2. The solver thus receives a
shallower centreline deficit even as the lateral integral stays close to the control.
[Centreline profiles](docs/data/wake-edge-blend/centreline.csv)

The default identity comparison permits the declared implementation hash and the added zero-valued
model metadata. Numerical arrays, work and decisions compare bitwise. For the frozen policy comparison,
only isolated copies were qualified with their own hash. All discrepancies are recorded per worker.
[Default identity](docs/data/wake-edge-blend/default-identity.json) · [Policy results](docs/data/wake-edge-blend/policy.json)

## Optimization and obstacle-edge verification

The optimized kernel shares a ray walk across vertical layers and accumulates the Gaussian
convolution in donor order. On the 116-building, 1 m city fixture, all three initial velocity
arrays and all cell flags matched the corrected scalar reference byte for byte in every
one of the 16 headings. The maximum velocity difference and the change in the largest
adjacent step were both zero. Parameterization time across these isolated native runs
fell from 179.99 to 37.98 seconds. P1 measures the complete offline comfort assessment.
[Per-heading times and field hashes](docs/data/wake-edge-blend/corrected_optimization_equivalence.csv)

**P1 passed.** Three alternating pairs of complete offline 1 m assessments with six
OpenMP threads gave median times of 291.02 seconds for the default and 263.03 seconds
for the primary, a 9.62% reduction against a maximum allowed increase of 10%.
The pairwise changes were −5.57%, −9.62% and −0.92%. A separate meshing workload ran
during pair 1 and part of the second control. The third pair, with zero mesh-worker CPU
in every sample, took 264.91 and 262.47 seconds. For the two specified headings, median
parameterization times fell from 5.92 to 4.30 seconds at 247.5° and from 3.11 to 1.26
seconds at 270°.
[Per-run timings and host-load observations](experiments/comfort_streaks/identity_and_cost.md)

A displaced-wall regression places a fluid receiver between an eligible donor and a blocked
lattice centre. The receiver retains the donor's original interpolation weight of 0.4.
The diagonal-corner tests and the rotated tall-building shadow also pass. This correction
changed real-city fields, so the final science campaigns use fresh records from the corrected
build.

## Regression and release checks

| Check on the corrected source | Outcome |
|---|---|
| Combined Python and validation suites on the campaign package, including the historical ridge-denominator test | 2,455 passed (2,280 Python and 175 validation tests) |
| Full Python suite against isolated serial and OpenMP builds, warnings treated as errors | 2,279 passed on each backend |
| Final validation suite, including the additional malformed cached-coefficient control | 176 passed |
| Release CTest, OpenMP | 69 of 70 passed |
| Release CTest, serial | 66 of 67 passed |
| Serial CTest with ASan and UBSan | 66 of 67 passed, no sanitizer findings |
| Native symbol audits | Passed on all three builds |
| Combined feature regressions against the parent | 27 production cases and four isolated adaptive cases matched, including all 436 numerical arrays and the solver decisions |
| Default public wind, combined wind/turbulence and export costs | All three passed the existing small-call regression criterion. The largest median increase was 2.3 ms |
| Source distribution and wheel | Both passed artifact checks. The installed wheel passed its runtime smoke test and reported the tested native identity |

The centreline speed exceeded the prescribed 1% tolerance in each CTest configuration.
The assertion remains active. During probe-reader verification, the old and extended
input formats gave the same frozen 315° result, including stagnation at
2,225 iterations. The audited turbulence regression fixtures were regenerated on both
backends and all 16 numerical archives were byte-identical to their tracked versions.
[Combined checks and small-call timings](docs/data/wake-edge-blend/combined-and-costs.json)
