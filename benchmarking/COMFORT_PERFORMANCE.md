# Comfort pipeline performance

Status 2026-12-23: suite added and profiled. Candidate 1 (MGCG pass fusion) was implemented and
measured, then reverted: 3 % on the comfort build did not justify duplicated kernels with
subtle bit-identity invariants (see "MGCG pass fusion: result" below). The package is unchanged. Build
measured: develop 55daf8cf (native identity `187a42b6…`), Apple M4 Pro (10 performance +
4 efficiency cores, 48 GB), AppleClang 17 Release. Background load was 12–22 % of the CPUs
(the `busy` column), so treat differences under ~5 % as noise.

## What the suite measures

`bench.py --suite comfort` runs `datasets.qes_wind_comfort.build(args)`, the same code path
as `demo/wind_comfort_dataset.py`, with two substitutions so that it is offline and
deterministic (`worker.py`, `comfort_inputs`):

- `datasets.city` returns the buildings of a synthetic case (`tools/urban_wind_cases.py`)
  whose footprint box meets the requested bounds.
- `datasets.weather_history` returns one year (2023) of hourly SMHI-style observations,
  cycling through six speeds and every 7°.

The assessment area is a 250 m square at the centre of the buildings, like the demo. On
`perimeter_neighbourhood` (28 m roofs) the dataset's buffer policy gives the demo's domain:
250 m + 2 × 140 m buffer, 570 × 570 × 105 cells at 1 m (34.4 M). Stage timers wrap the
dataset's own functions (weather, city fetch, footprints, domain planning, native
preparation, the 16 plane solves, turbulence planes, `comfort.assess`, product). The native
phases of the 16 directions are summed from the dataset's provenance.

Configs: `comfort-perimeter-2m` (Lawson 2019 with QES-Turb gusts and the local-gradient
comparison, as the demo), `comfort-perimeter-2m-nen8100` (mean wind only), and
`comfort-perimeter-1m` (the demo's size). `comfort_workers` fixes the worker plan
(`DTCC_QES_COMFORT_WORKERS` × `DTCC_QES_COMFORT_THREADS`).

## Where the time goes

Median of 3, the library's worker plan (4 workers × 3 threads on this machine). Columns
marked Σ are summed over directions and workers, so they exceed the wall time of the
parallel section.

| config | wall s | city | native prep | 16 directions | init Σ | sweeps Σ | assess | other | RSS GB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 m Lawson | 2.85 | 0.15 | 0.06 | 2.50 | 4.13 | 4.78 | 0.11 | 0.01 | 1.9 |
| 2 m NEN 8100 | 2.65 | 0.15 | 0.01 | 2.48 | 4.25 | 4.98 | 0.00 | 0.01 | 1.5 |
| 1 m Lawson | 22.26 | 0.15 | 0.48 | 21.17 | 27.17 | 51.78 | 0.38 | 0.09 | 10.1 |

The 16 direction solves are 88–95 % of the build. Everything in Python is small: weather
adaptation 5 ms, city and footprints 0.15 s, comfort statistics 0.1–0.4 s, product and
provenance about 0.1 s. Gust screening adds 0.2 s at 2 m (turbulence planes, local
comparison). Real runs add the city and weather fetches, which this suite leaves out.

Native CPU time of the 1 m build (macOS `sample`, 45 s, profile build of the same source),
as a share of time in the extension:

| component | share |
|---|---:|
| MGCG solve | 70 % |
| edge diffusion | 23 % |
| street canyon, district background, wakes | 5 % |
| other | 2 % |

The MGCG share is spread over the fine-level kernels: `smooth0_dot` 13 %,
`restrict_from_fine` 11 %, `axpy_dot_update` 9 %, `smooth0` and `apply_A0_dot` 7 % each,
`smooth_coarse` 6 %, `vcycle0_rz` 4 %, `prolongate_to_fine` 3 %. Within edge diffusion:
`pass` 12 %, `cell_sigma` 5 %, `build` 5 %.

## Worker plans

Wall seconds, median of 2:

| plan (workers × threads) | 2 m | 1 m |
|---|---:|---:|
| 1 × 14 | 4.81 | 31.42 |
| 2 × 7 | 3.31 | 24.27 |
| 4 × 3 (library plan) | 2.76 | 22.50 |
| 4 × 4 | 2.70 | 22.10 |
| 7 × 2 | 2.88 | 25.36 |
| 14 × 1 | 3.19 | — |

Aggregate throughput in directions per second (16 / (Σ phase seconds / workers)):

| plan | 2 m sweeps | 2 m init | 1 m sweeps | 1 m init |
|---|---:|---:|---:|---:|
| 1 × 14 | 10.0 | 6.2 | 1.04 | 1.18 |
| 2 × 7 | 12.5 | 10.8 | 1.22 | 1.81 |
| 4 × 3 | 13.4 | 15.7 | 1.21 | 2.38 |
| 7 × 2 | 14.6 | 19.2 | 1.31 | 2.62 |

- **The sweeps are memory-bound.** Their throughput hardly changes with the split (1 m:
  1.04 → 1.31 directions/s from 1 to 7 workers). One 1 m MGCG iteration takes 31 ms on 14
  threads. From the kernels in `multigrid.cpp`, an iteration streams the fine level about
  nine times: SpMV, the x/r update, two pre-smoothing and two post-smoothing colours, the
  residual restriction, prolongation and the p update. That is roughly 120 B per cell, so
  about 4.1 GB per iteration, or ≈130 GB/s. This is an estimate from reading the code, not
  a measurement. The M4 Pro's peak is about 270 GB/s.
- **Initialization gains from workers** (1 m: 1.18 → 2.38 directions/s at 4 workers). It
  still has serial parts, and these overlap across workers.
- **The library plan is right on this machine.** 4 × 4 is within noise of 4 × 3, more
  workers lose to load imbalance (16 directions over 7 workers is 3 rounds) and memory, and
  fewer workers lose the overlap in initialization. No change needed.
- **Memory decides the plan on smaller machines.** Each 1 m worker needed about 2 GB
  (60 B/cell planned; RSS 5.0 GB at 1 worker, 10.1 GB at 4; now 1.4 GB, see "Worker
  memory"). Where the budget allows only
  one worker, the 1 m build takes 31 s instead of 22 s.

## Candidates, in order

1. **Fewer fine-level passes in MGCG (bit-identical).** This is 70 % of native time and
   limited by bandwidth, so the gain is proportional to the bytes saved. Fusions that keep
   every element's arithmetic and the row-ordered dot products:
   - the p update `p = z + βp` into the next `apply_A0_dot`, computing the p row a plane
     ahead of the stencil;
   - the x/r update into the first (red) pre-smoothing pass, which reads the new r anyway;
   - the black pre-smoothing into `restrict_from_fine`, lagging by one plane;
   - `prolongate_to_fine` into the first post-smoothing colour.

   That would go from about nine passes to five or six, so the sweeps get 25–35 % faster.
   At 1 m that is 3–4 s of the 22 s comfort build and about 0.4 s of a 1 m `wind.run`; it
   helps every workload. Check with the same 11-case bit-pattern comparison as edge
   diffusion, plus the MGCG native tests.
   **Outcome:** the first and third need a one-plane lag, which costs a barrier per plane.
   The second and fourth do not. Together they gave 7–18 % per iteration, not 25–35 %,
   and about 3 % on the comfort build. Reverted; see below.
2. **Edge diffusion on the comfort grid** (23 %). The comfort vertical grid has 0.5–1 m
   layers near the ground, so edge diffusion has more layers per metre of height than in
   `wind.run`. Candidates: an incremental age recurrence across bands (as for reaches), and
   skipping layers whose band and input are unchanged.
3. **Worker memory** (smaller machines). Fewer bytes per worker (MGCG workspace is
   21 B/cell, plus velocity and turbulence buffers) would allow more workers where memory
   decides the plan.
   **Outcome:** a worker's peak went from 61–63 to 39–41 B/cell, bit-identical; the
   budget is now 44 B/cell. See below.

Not worth doing now:

- Python-side work: below 3 % of the build.
- Retuning the worker plan: it is already within noise of the best plan here.
- Fewer iterations (31 per direction at 1 m against 23 at 2 m): through the stop rule,
  smoother or initial guess. This changes results and needs re-qualification.

## MGCG pass fusion: result

Decision: **reverted.** The comfort build, the workload that motivated it, gained about 3 % at 1 m
and nothing at 2 m. The cost was about 200 lines that duplicate `smooth0_dot` and the red
pre-smoothing pass. Their bit-identity rests on mask invariants, the red overwrite and expression-level
contraction, and only a scratch script checked it, not the test suite. None of it carries over to the
planned GPU backends. The finding stands: for the comfort workload, fewer streamed bytes are not
the lever. Candidates 2 and 3 are next.

Implemented and measured (bit-identical, no new synchronisation):

- **Red pre-smoothing inside the x/r update.** `update_xr_presmooth_red` writes
  z[red] = inv_diag · r[red] on each row just after updating it, over Ap, which is no longer needed.
  `vcycle0_rz(true)` skips its red pass. It is the same expression on the same stored residual.
- **Prolongation inside the black post-smoothing.** A black cell reads only red neighbours, and the red
  post-smoothing overwrites every red value without reading it, so `prolongate_to_fine`'s stored sums are
  only ever read as red neighbours in the black pass. `smooth0_dot_black_prolong` reads them as
  `x + coarse` (same rounding) and the prolongation pass is gone. A neighbour read through `mask_nbr`
  shares an active face, so its `mask_full` is nonzero and the old pass would have added the
  correction there too.

One detail mattered for float64: `acc += double(b) * double(x)` must stay one expression, as in
`smooth0_dot`, so that it contracts to the same fused multiply-add. With the product returned from a
helper, one float64 value moved by 3e-11. Float32 products are exact in double, so float32 hid it.

Checks: velocity fields bit-for-bit equal (raw bit patterns) on 14 `wind.run` cases, the 11 of the edge
diffusion work plus float64, 4 m and the comfort dataset's 14 fields (stretched grid, plane solves,
cloned workers), at 1 and 14 threads. Native tests: Clang 68/68, GCC 16 OpenMP 68/68, GCC 16 serial 66/66.
pytest: 1952 passed, 8 skipped.

Timing, `mixed_downtown`, 14 threads, median (`results/*_mgf-head.json` against `*_mgf-fuse.json`):

| workload | ms per iteration | MGCG solve | wall |
|---|---|---|---|
| 4 m | 1.45 → 1.23 | 0.026 → 0.022 s | 0.110 → 0.100 s |
| 2 m | 5.75 → 5.11 | 0.138 → 0.123 s | 0.432 → 0.392 s |
| 1 m | 46.9 → 43.8 | 1.55 → 1.45 s | 3.41 → 3.28 s |
| 2 m float64 | 9.42 → 7.77 | 0.226 → 0.187 s | 0.518 → 0.465 s |
| 16 directions, 2 m | 6.15 → 5.26 | 2.36 → 2.02 s | 6.41 → 5.66 s |
| SOR 1 m (control, untouched) | 5.73 → 5.63 | 9.03 → 8.87 s | 10.71 → 10.50 s |

Comfort build, plan pinned to 4 × 3 (the library plan varies with free memory, so it must be pinned):
1 m 22.8 / 23.6 s → 22.5 / 22.2 s (two alternating rounds, about −3 %); 2 m 2.89 / 2.89 s →
2.94 / 2.92 s (no change). The machine was 16–50 % busy throughout. With three threads per worker, the
extra index arithmetic of the fused black pass takes back most of the bandwidth saved.

Tried and dropped: **both post-smoothing colours in one pass**, one plane apart. Red cells of plane s − 1
follow the black cells of plane s on the same row, with one barrier per plane, and the result stays
bit-identical. It was much slower: 1 m 43.5 → 55.0 ms per iteration, 2 m 5.4 → 9.7 ms. The barriers
(one per plane, about 160 per iteration at 1 m) and the slow-core tail of each small step cost far more
than the pass it saves. The other two lagged fusions (black pre-smoothing into the restriction, the
p update into the next SpMV) need the same per-plane ordering, so they were not attempted. A
cache-blocked (y-tiled) wavefront could avoid the barriers, but it is a larger redesign.

## Worker memory: result

A cloned worker keeps its buffers between directions. Measured with heap statistics on
mixed_downtown at 2 m (6.27 M cells), in B/cell:

| | before, Lawson | before, NEN 8100 | after, Lawson | after, NEN 8100 |
|---|---:|---:|---:|---:|
| retained between directions | 50.7 | 37.9 | 23.6 | 21.0 |
| peak while solving a direction | 63 | 51 | 41 | 39 |

The extra memory came from three places, all fixed in `wind_runner.cpp` and `multigrid.cpp`:

- **MGCG iterates (17 B/cell).** The fine x, r, p, z/Ap vectors and the coarse right-hand
  sides and corrections were kept between solves. Plane solves now set
  `MGCGConfig::release_iterates`, so the solver frees them when the solve ends and
  allocates them again for the next one. Finalization reads only x, so r, p and z/Ap go
  first, before the output faces are allocated. The hierarchy (masks, coarse
  coefficients) stays. A fresh allocation holds the same zeros as a reused one, because
  each solve leaves zeros wherever it does not write.
- **Volume faces u, v, w (12.4 B/cell, Lawson only).** The turbulence plane needs them
  for one layer, but they stayed allocated. They are now freed once the plane is done.
- **Tall-building weights (4 B/cell, during the solve).** The face array was kept through
  the solve, only to be read on the output layers afterwards. Plane solves now keep just
  those layers' cell weights and free the face array before the solver allocates.

The comfort build at the demo size (perimeter_neighbourhood at 1 m, 34.4 M cells), sampled
with `comfort_memory.py`:

| plan, criterion | heap peak before | heap peak after | footprint before | footprint after | wall before → after |
|---|---:|---:|---:|---:|---|
| 1 × 14, Lawson | 4.10 GiB | 3.27 GiB | 3.70 GiB | 3.00 GiB | 30.6 → 31.5 s |
| 2 × 7, Lawson | 6.12 GiB | 4.59 GiB | 5.00 GiB | 3.68 GiB | 23.9 → 24.2 s |
| 4 × 3, Lawson | 10.06 GiB | 7.09 GiB | 9.83 GiB | 5.48 GiB | 22.1 → 21.6 s |
| 4 × 3, NEN 8100 | 6.80 GiB | 5.40 GiB | 6.80 GiB | 4.05 GiB | 21.3 → 21.1 s |

At 2 m with 4 × 3 the Lawson heap peak went from 1.43 to 1.02 GiB.

- **Per extra worker** (heap peak, Lawson, 1 m) the cost fell from 61–63 to 39–41 B/cell.
  The footprint per extra worker fell from 1.3–2.4 GiB to 0.7–0.9 GiB.
- **Wall time is unchanged.** The differences are within run-to-run noise; the pinned
  `bench.py --suite comfort_workers --only w4x3` runs gave 22.4 → 21.9 s at 1 m and
  2.74 → 2.75 s at 2 m.
- **Peak RSS understates the savings on macOS** (9.0 → 8.3 GiB at 1 m, 4 × 3): freed
  pages stay resident until the system wants them. That is why `comfort_memory.py`
  samples the heap and the physical footprint instead.
- **Bit-identical results.** All 28 fields of the 14 `wind.run` and comfort cases match,
  at 1 and 14 threads. So do 336 arrays from plane solves on a main runner and a reused
  clone, three directions each, with local turbulence, on two cases. Native tests 68/68,
  pytest 1953 passed.
- **Worker budget.** `_WORKER_BYTES_PER_CELL` went from 60 to 44, about 10 % above the
  measured peak. The 1.5 GiB floor now fits one clone of the demo grid (1.40 GiB). So a
  machine with little free memory, or where the memory is unknown, runs 2 × 7 instead
  of 1 × 14: about 24 s instead of 31 s at 1 m. On this 48 GB Mac the plan stays 4 × 3,
  set by the CPU.

What is left in a worker: the initial faces u0, v0, w0 (12.6 B/cell), icellflag (4), the
MGCG iterates during the solve (16 fine + 1 coarse) and hierarchy (4.5), plus the
parameterization's transient arrays. Further steps, not done:

- **Share the MGCG hierarchy across workers** (about 4.5 B/cell per worker, and its build
  time once per worker). It is immutable per geometry, but `MGCGSolver` would have to be
  split into a shared hierarchy and a per-solve workspace: a solver refactor for about
  11 % of a worker.
- **icellflag as int8** (3 B/cell): it is a `std::vector<int>` used throughout the
  parameterizations, so this is a large change.

## Reproduce

```bash
.venv/bin/python benchmarking/bench.py --suite comfort --label baseline
.venv/bin/python benchmarking/bench.py --suite comfort_workers --repeat 2 --label plans
.venv/bin/python benchmarking/build_variant.py --name profile-head --preset profile
.venv/bin/python benchmarking/profile_native.py --suite comfort --only comfort-perimeter-1m \
    --seconds 45 --package build/bench-variants/profile-head/package
.venv/bin/python benchmarking/comfort_memory.py --resolution 1 --workers 4 --threads 3 \
    --package build/bench-variants/NAME/package
```

Results: `results/20261223T195508Z_comfort_baseline.json`,
`results/20261223T195729Z_comfort_workers_plans.json`,
`results/profiles/20261223T200718Z_comfort-perimeter-1m.sample.txt` (gitignored).
