# Default identity and offline comfort cost

With the default blend disabled, all 509 comparison cases matched parent `82fa233` on each backend and team. The suite compared 5,508 records per comparison across serial and OpenMP builds, including OpenMP teams of 1, 2, 4 and 8. [Full identity matrix](../../docs/data/wake-edge-blend/default-identity.json)

**P1 PASS.** The median offline 1 m evaluation took 291.020 s at c = 0 and 263.029 s at c = 0.072. The median fell 9.62%, meeting the 10% limit on an increase. The third pair, with zero sampled external worker load in both runs, fell 0.92% (264.908 to 262.473 s).

Six independent Python processes ran three baseline/candidate pairs in alternating order on the same Apple Silicon host using six OpenMP threads. The project’s other campaign simulations were held during this measurement. Unrelated snappyHexMesh workers shared CPU resources with the benchmark. Runtime and variability apply to these host conditions. Each process loaded the same frozen city and weather, prepared the same geometry, solved 16 directions with turbulence and returned the published seasonal comfort map. The individual within-pair changes were -5.57%, -9.62%, -0.92%. Wall time starts before frozen-input loading and ends on return from the public dataset call. Imports and output serialization occur outside that interval. Each native parameterization duration comes from the difference between the parameterization and RHS phase start timestamps observed through native progress. [Frozen input hashes](inputs/manifest.json) · [Machine, extension hash and raw timings](p1.json)

| Pair | Baseline wall (s) | Blended wall (s) | 247.5° baseline parameterization (s) | 247.5° blended parameterization (s) | 270° baseline parameterization (s) | 270° blended parameterization (s) |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 446.969 | 422.076 | 6.701 | 5.044 | 3.383 | 1.520 |
| 2 | 291.020 | 263.029 | 5.834 | 4.138 | 3.044 | 1.246 |
| 3 | 264.908 | 262.473 | 5.924 | 4.298 | 3.108 | 1.264 |
| Median | 291.020 | 263.029 | 5.924 | 4.298 | 3.108 | 1.264 |

The optimized and reference blended native kernels produced bitwise-identical initial fields across all 16 city directions. Their standalone native parameterization times summed to 37.98 s optimized and 179.99 s reference, a 4.74× speedup. [Paired per-direction reference checks](../../docs/data/wake-edge-blend/corrected_optimization_equivalence.csv)

## External CPU load

Process samples taken approximately every 45 s recorded aggregate CPU usage of unrelated snappyHexMesh workers. A value of 100% corresponds to one CPU core. The first run was already in progress when sampling began. Each sample is matched to its run using its local timestamp and the measured start and finish. The workers stopped during the second baseline. The table reports their sampled CPU load alongside the unadjusted benchmark. [Sampled CPU load by run](p1-load.csv)

| Run | Samples | Mean external CPU | Range |
|---|---:|---:|---:|
| pair-1-c0 | 6 | 569% | 474–685% |
| pair-1-c0.072 | 10 | 643% | 491–697% |
| pair-2-c0 | 6 | 116% | 0–697% |
| pair-2-c0.072 | 6 | 0% | 0–0% |
| pair-3-c0 | 6 | 0% | 0–0% |
| pair-3-c0.072 | 6 | 0% | 0–0% |
