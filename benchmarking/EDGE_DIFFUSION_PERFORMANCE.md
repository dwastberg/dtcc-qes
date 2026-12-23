# Next performance focus: edge diffusion

2026-12-23, develop 2157eada (MGCG default), Apple M4 Pro (10 P + 4 E cores), float32.
Measured with `benchmarking/` (results in `results/*_mgcg-default.json`, `*_ed-*.json`).

## Decision

**Work on edge diffusion (`src/qes_core/winds/EdgeDiffusion.cpp`) next. Start with
the parallel structure of `cell_sigma`, which takes no change to the fields.** After
MGCG became the default, the solve is a small part of a default run, and
initialization dominates. Edge diffusion is most of initialization, and it gets
*slower* above 8 threads.

## Where the time goes now

Default model, default threads (14), median of 3:

| Workload | wall s | init s | of which edge diffusion | solve s |
|---|---:|---:|---:|---:|
| mixed_downtown 2 m (6.3 M cells) | 0.90 | 0.71 | 0.63 (70 % of wall) | 0.13 |
| mixed_downtown 1 m (50 M cells) | 6.14 | 4.28 | ≈3.7 | 1.44 |
| 16 directions, prepared, 2 m | 13.7 | 11.3 (83 %) | ≈10 | 2.0 |

The other parameterizations together cost ≈0.08 s at 2 m (ablation: no rooftop −28 ms,
no street canyon −48 ms, the rest ≤10 ms). The Python layer is ≈8 ms. MGCG at 2 m is
24 iterations, 5.3 ms each.

Edge diffusion alone (default minus `edge_diffusion=0`, 2 m):

| threads | 1 | 4 | 8 | 10 | 14 |
|---|---:|---:|---:|---:|---:|
| edge diffusion s | 1.84 | 0.62 | **0.51** | 0.55 | 0.64 |

At 2 m, edge diffusion runs on 36 layers and rebuilds its geometry ("band": face widths and
wall distances) for 35 of them. The band cache almost never hits, because some building
ends at almost every 2 m layer. At 1 m: 73 layers, 69 bands.

## Sub-step timings (instrumented throwaway build)

Timers around the four sub-steps of `edge_diffusion::apply`, 2 m, seconds per solve:

| threads | `cell_sigma` | rest of `build` (`free_run`) | `pass` ×4 per layer | serial copies |
|---:|---:|---:|---:|---:|
| 1 | 0.133 | 0.442 | 1.262 | 0.007 |
| 4 | 0.154 | 0.115 | 0.340 | 0.007 |
| 8 | 0.246 | 0.064 | 0.187 | 0.008 |
| 14 | **0.409** | 0.054 | 0.156 | 0.008 |

`pass` and `build` scale ≈8× to 8 threads. `cell_sigma` gets 3× slower with 14 threads.
Its shear-layer age sweep (`for n in rows`) opens one `omp parallel for` per lattice
row: ≈115 rows × 2 sweep directions per band, × 35 bands, ≈8 000 fork/joins per solve.
Each row is only ≈800 lateral nodes × ≈7 solid lookups.

Experiment: the same row loop with the pragma removed (serial), unchanged arithmetic:

| | `cell_sigma` 2 m, 14 thr | edge diffusion 2 m, 14 thr | `cell_sigma` 1 m, 14 thr |
|---|---:|---:|---:|
| current | 0.409 | ≈0.63 | 1.824 |
| serial row sweep | 0.103 | ≈0.31 | 0.809 |

So the fork/join overhead is about half of edge diffusion at 2 m. A serial sweep is not
the answer at 1 m, where the sweep itself (8× the lattice work) is 0.8 s. Also tried:
`schedule(dynamic, 1)` instead of `(dynamic, 8)` in `pass`/`build`: 14-thread init
0.710 → 0.685 s, within noise. Chunking is not the problem.

The single-thread profile (`sample`, 20 s) agrees: `Layer::pass` 31 % of all samples,
`exp` (called only from `pass`) 15 %, `Layer::build` (inlined `free_run`) 16 %,
`cell_sigma` 3.5 %, MGCG ≈25 %.

## Step 1 result: parallel `cell_sigma` sweep (2026-12-23, implemented)

**First attempt, rejected:** one `omp parallel` around the row loop, with an `omp for` per row
and the prefix minima in an `omp single`. That is two barriers per row. It was *slower*:
14-thread init went 0.714 → 1.026 s. A row is ≈5–10 µs of work, and with static
scheduling every barrier waits for the efficiency cores.

**Implemented:** the solid lookups do not depend on the age. A first pass computes, for
every node, the age at the row end when the segment from the previous row meets a solid
(`hit`), in one `omp parallel for` over rows. The row-to-row recurrence (upstream minimum
and the two prefix minima) then runs serially over `hit`, using the same expressions.
**Fields are bitwise equal** to the previous build on six fields (mixed_downtown 2 m at
270/225/200°, perimeter 2 m, slab 2 m, mixed_downtown 1 m), at 1 and 14 threads. CTest 68/68,
pytest 1952 passed / 8 skipped.

Both sides were built with `build_variant.py` and measured in one session, with the
machine ≈20 % busy for both. Median of 3, 14 threads:

| Workload | before s | after s | init before → after |
|---|---:|---:|---:|
| perimeter_neighbourhood 2 m | 0.466 | 0.311 | 0.340 → 0.188 |
| mixed_downtown 2 m | 0.900 | 0.556 | 0.713 → 0.366 |
| slab_estate 2 m | 0.574 | 0.357 | 0.410 → 0.205 |
| industrial_residential 2 m | 0.545 | 0.378 | 0.365 → 0.194 |
| mixed_downtown 2 m + turbulence (height) | 1.066 | 0.706 | 0.721 → 0.365 |
| mixed_downtown 1 m | 6.187 | 4.810 | 4.280 → 2.925 |
| 16 prepared directions, 2 m | 13.79 | 8.36 | 11.38 → 5.93 |
| 16 directions + turbulence | 15.05 | 9.61 | 11.45 → 5.99 |

Thread scaling, mixed_downtown 2 m init (s): 1.94 / 0.63 / 0.41 / 0.37 / 0.36 at
1 / 4 / 8 / 10 / 14 threads (before: 1.94 / 0.71 / 0.58 / 0.64 / 0.71). It now gets
faster with every added thread.

Sub-steps after the change (instrumented throwaway build, s per solve):

| | `cell_sigma` (serial recurrence) | rest of `build` | `pass` | serial copies |
|---|---:|---:|---:|---:|
| 2 m, 1 thread | 0.138 (0.039) | 0.440 | 1.265 | 0.007 |
| 2 m, 14 threads | 0.060 (0.040) | 0.051 | 0.159 | 0.008 |
| 1 m, 1 thread | 1.052 (0.296) | 6.312 | 10.862 | 0.055 |
| 1 m, 14 threads | 0.441 (0.325) | 0.644 | 1.185 | 0.059 |

Edge diffusion is now ≈0.28 s of a 0.56 s 2 m run, and ≈2.3 s of a 4.8 s 1 m run.
`pass` is the largest part at every size. At 1 m single-thread, `build` (6.3 s) comes
close, which matters for the comfort workers. The serial recurrence is the new floor
(0.33 s at 1 m). The two sweep directions are independent, so running them concurrently
would halve it.

## Plan, in order

1. **Done (see above; the per-row barrier design below was tried and rejected).**
   ~~`cell_sigma` row sweep: one parallel region for the whole sweep.~~ Hold one
   `#pragma omp parallel` around the `n` loop, with an `omp for` over the lateral nodes
   per row (its implicit barrier orders the rows). Do the two prefix-min passes in an
   `omp single`. The two directions (`sx = ±1`) write separate age arrays, so they can
   also run concurrently. Bit-identical: each node's arithmetic and the serial prefix
   minima are unchanged. Expected: edge diffusion 0.63 → ≈0.25 s at 2 m, a default 2 m
   run 0.90 → ≈0.52 s, and 16 directions 13.7 → ≈8 s. At 1 m ≈1.7 s less. Check
   1/8/14 threads at 2 m and 1 m. Fields are bitwise equal to the current build (CTest and
   pytest fixtures unchanged).
2. **`pass`: compute each face's weights once.** A face uses the same Gaussian weights
   on both sides and in every sample. Compute them once per face, with the same
   expression, so the result is bit-identical. That halves the `exp` calls. Then
   consider a weight table for the common case `step = sigma/4`, where the weights depend
   only on `m`: no `exp` at all, but differences at the last bit, so the fixtures need
   regenerating and the change needs a stated tolerance. Also look at the bilinear
   `sample`, which checks four `ok` flags per sample. Target: `pass` 1.26 s
   single-thread → ≈0.7 s.
3. **`build`: avoid recomputing `free_run` for faces whose rays did not change.**
   Successive bands differ by the few buildings that end at that layer. A face's four
   reaches (≤ 3σ + h ≈ 33 m) only change if a changed cell lies within that range, so
   copy the previous band's reach and recompute only near changed cells. `cell_sigma`
   depends on the whole upstream fetch, so it stays a full recompute. 0.44 s
   single-thread, ≈0.05 s at 14 threads, so this matters less than 1–2 except for
   serial (comfort worker) runs.
4. Re-measure, then compare MGCG sweeps with initialization again. At 1 m, MGCG at
   14 threads is ≈5.8× the single-thread speed (memory bandwidth), and the next
   candidates are its restriction and smoother (`restrict_from_fine`,
   `smooth0_dot`).

Not pursued: caching bands across wind directions (they depend on direction).

## Notes for the comfort workflow

Comfort runs several directions in worker processes with fewer threads each
(`_WORKER_BYTES_PER_CELL`). There the parallel overhead matters less and the single-thread
work (steps 2–3) matters more: 1.84 s of edge diffusion against 0.72 s of MGCG per
direction at 1 thread.
