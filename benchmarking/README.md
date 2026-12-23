# Benchmarking and profiling the wind solver

Tools for measuring and attributing the cost of a `dtcc_qes.wind` solve.
They use the public API and the solver's own phase timers, and never modify
the installed native build.

## Approach

The solver already times its phases natively (`result.metadata["timings"]`),
so wall-clock benchmarking does not need instrumentation. Work proceeds in
four layers, from cheap to precise:

| Layer | Question | Tool |
|---|---|---|
| 1. Phase benchmark | Which phase dominates, and did a change move it? | `bench.py`, `compare.py` |
| 2. Ablation | Which building model costs the initialization time? | `bench.py --suite ablation` |
| 3. Native sampling | Which C++ functions, inside a phase? | `build_variant.py --preset profile`, `profile_native.py` |
| 4. Python profile | Is the Python layer (city prep, output) significant? | `profile_python.py` |

The phases reported (nested in `public_call`; do not add parents and children):

- `city` – geometry extraction, footprint checks, domain planning (Python)
- `prep` – native domain and operator construction
- `init` – the background profile and building parameterizations (wakes, cavities,
  canyon, rooftop, sidewall, and the default package: edge diffusion, district
  background, tall-building zone)
- `sweeps` – the SOR (or MGCG) solve. `ms/sweep` and `ns/cell·sw` measure kernel
  throughput independently of how many sweeps the stop rule needed
- `post` – turbulence and output

### Measurement rules

- **One process per config** (`worker.py`): `OMP_NUM_THREADS`, the imported
  build and the peak RSS belong to that config. One warm-up solve is discarded.
- **Repeat and compare minima**: `--repeat 3` or more; `compare.py` compares the
  minimum by default and flags a change only if it exceeds both a threshold
  (3 %) and the run-to-run spread.
- **Idle machine**: OpenMP barriers suffer badly under oversubscription. With
  another job running and the default 14 threads, sweeps and init were 7–14×
  slower than on an idle machine. Each config records the CPU utilisation just
  before it starts (`busy` column; `!` above 15 %). Rerun flagged configs.
  Load average is not used: on macOS it stays near 12 on an idle machine for
  minutes after a burst.
- **Iterations vary**: a parameterization change alters the initial field and
  so the sweep count. Judge the kernel by `ms/sweep`, the model by `wall`.
- **Pin threads for scaling**: `--threads 1,2,4,8,14` (the `kernel` suite
  defaults to that list). Apple performance/efficiency cores make the last
  steps uneven; `host.performance_cores` is recorded.
- **Record the build**: each result stores the git commit, dirty files, the
  extension path, compiler and native policy identity.

## Usage

```sh
# Check the harness (seconds)
.venv/bin/python benchmarking/bench.py --suite smoke

# The default model on four morphologies + options (a few minutes)
.venv/bin/python benchmarking/bench.py --suite standard --label baseline

# Suites: smoke, standard, resolution, kernel, directions, ablation, comfort, comfort_workers
.venv/bin/python benchmarking/bench.py --list
.venv/bin/python benchmarking/bench.py --suite kernel --threads 1,4,8
.venv/bin/python benchmarking/bench.py --suite standard --only downtown

# The comfort dataset end to end, offline (2 m in ~3 s, 1 m in ~22 s per build)
.venv/bin/python benchmarking/bench.py --suite comfort
.venv/bin/python benchmarking/bench.py --suite comfort_workers --repeat 2   # worker plans

# Compare two result files
.venv/bin/python benchmarking/compare.py benchmarking/results/A.json benchmarking/results/B.json
```

### Native profiling

The installed Release extension is stripped, so the profiler shows `???`.
Build an unstripped variant with the same `-O3` + LTO (plus `-g` and frame
pointers) into `build/bench-variants/`, and select it with `--package`:

```sh
.venv/bin/python benchmarking/build_variant.py --name profile --preset profile
.venv/bin/python benchmarking/profile_native.py --suite ablation --only default \
    --package build/bench-variants/profile/package --threads 1 --seconds 20
```

`profile_native.py` starts the worker, waits until the city is built and
one warm-up solve is done, samples for `--seconds` while the worker repeats the
solve, then stops it. On macOS it uses `/usr/bin/sample` (no privileges;
~30–200 samples/s, so sample for 10–30 s) and prints a self-time table. The
full call tree is in the `.sample.txt` file. On Linux it uses `perf`; `py-spy
--native` also works. For a timeline view on macOS, Instruments works on the same
worker: `xctrace record --template 'Time Profiler' --attach <pid>`.

`--threads 1` shows where the work is. More threads add OpenMP wait/spin
frames, which show the parallel overhead.

### A/B testing a native change

A native edit changes the solver policy identity, so do not install
experiments into `.venv`. Build them beside it:

```sh
git worktree add ../dtcc-qes-opt-x -b perf/opt-x   # make the change there
.venv/bin/python benchmarking/build_variant.py --name opt-x --source ../dtcc-qes-opt-x
.venv/bin/python benchmarking/build_variant.py --name base                 # this checkout, release flags
.venv/bin/python benchmarking/bench.py --suite standard --package build/bench-variants/base/package --label base
.venv/bin/python benchmarking/bench.py --suite standard --package build/bench-variants/opt-x/package --label opt-x
.venv/bin/python benchmarking/compare.py benchmarking/results/*_base.json benchmarking/results/*_opt-x.json
```

Build both sides with `build_variant.py`, so that the comparison is not
between differently configured trees. Timing is not correctness: check the
fields with the test suite and `tools/check_policy_compatibility.py`.

## Files

| File | Purpose |
|---|---|
| `cases.py` | Cities (synthetic, deterministic: `tools/urban_wind_cases.py`), config schema, suites |
| `worker.py` | Runs one config in-process: warm-up, repeats, phase timings, peak RSS; `--serve` for samplers |
| `bench.py` | Runs a suite, one subprocess per config × thread count; writes `results/<UTC>_<suite>[_<label>].json` |
| `compare.py` | B/A ratios per config and phase, noise-aware |
| `profile_python.py` | cProfile of one solve → `.prof` (snakeviz / pstats) |
| `profile_native.py` | System sampler on a steady-state solve loop |
| `comfort_memory.py` | Heap and physical-footprint peak of one comfort build, sampled (peak RSS hides freed pages on macOS) |
| `build_variant.py` | Staged native builds outside `.venv` (profile symbols, or another source tree) |
| `compare_fields.py` | Solver arms against a float64 reference: field differences (volume and pedestrian plane) |

`results/` is git-ignored.

Relation to `tools/`: `tools/benchmark_*.py` and `tools/profile_*.py` belong to
archived studies (pinned source hashes, fixed historical matrices, frozen
references) and are kept for reproduction. This folder is for ongoing work
on the current API.

## First measurements (2026-12-22, Apple M4 Pro, 14 cores, develop 5703e5c)

Default model, `mixed_downtown` at 2 m (280 × 280 × 80 = 6.27 M cells), median
of 3, idle machine:

| Config | wall s | init s | sweeps s | iterations | ms/sweep |
|---|---:|---:|---:|---:|---:|
| default | 1.04 | 0.71 | 0.29 | 500 | 0.58 |
| no edge diffusion | 0.46 | 0.09 | 0.32 | 500 | 0.64 |
| no district background | 1.12 | 0.76 | 0.30 | 500 | 0.61 |
| no tall-building zone | 1.05 | 0.71 | 0.31 | 525 | 0.58 |
| wake = 3 (no package) | 0.58 | 0.14 | 0.39 | 675 | 0.58 |
| no parameterizations | 0.32 | 0.00 | 0.27 | 450 | 0.61 |

- **Initialization, not the solver, dominates the default model.** Edge diffusion
  (`edge_diffusion=0.072`, default since the package) costs ~0.62 s of the
  0.71 s init, ~60 % of the whole solve. The classic zone models (rooftop,
  cavity, canyon, sidewall) cost a few tens of ms each.
- The native profile (`tower`, 1 thread) agrees: `edge_diffusion::Layer::pass`,
  `Layer::build` and `Layer::cell_sigma` take ~60 % of samples, against ~20 % for
  the red-black SOR kernel (`rb32_batch`).
- The Python layer is ~20 ms of a 230 ms solve (`downtown-4m`): not a target.
- At 1 m the same city is 50 M cells and 4.2 GB peak RSS. With 8 threads,
  200 float64 sweeps take 2.1 s and init 4.2 s.
- 16 directions with `Turbulence("height")` on a prepared 2 m model: 18 s,
  of which 11.4 s is init and 5.0 s is sweeps.

### MGCG at 1 m and thread scaling (2026-12-22, same machine and commit)

`standard` (`downtown-1m` vs `downtown-1m-mgcg`, 50.2 M cells, default threads):

| Method | wall s | init s | sweeps s | iterations | final max div. | peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| SOR (default) | 13.0 | 4.28 | 8.42 | 1575 | 1.17e-3 | 3.6 GB |
| MGCG | 6.0 | 4.23 | 1.42 | 33 | 1.90e-3 | 4.1 GB |

Both converge, and the fields agree: see [SOLVER_METHOD_COMPARISON.md](SOLVER_METHOD_COMPARISON.md)
(the benchmark city against a float64 reference, and all AIJ cases).

`kernel` (`mixed_downtown` 2 m, 200 fixed sweeps; M4 Pro = 10 performance + 4 efficiency cores):

| threads | init s | speed-up | sweeps s f32 | speed-up | sweeps s f64 | speed-up |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.94 | 1.0 | 0.667 | 1.0 | 1.000 | 1.0 |
| 2 | 1.12 | 1.7 | 0.341 | 2.0 | 0.517 | 1.9 |
| 4 | 0.70 | 2.8 | 0.180 | 3.7 | 0.294 | 3.4 |
| 8 | **0.59** | 3.3 | **0.110** | 6.1 | **0.209** | 4.8 |
| 14 (default) | 0.72 | 2.7 | 0.117 | 5.7 | 0.213 | 4.7 |

- Initialization has a serial part of about 0.4 s (Amdahl fit through 1 and
  8 threads, ≈20 % of single-thread work), and gets 22 % *slower* from 8 to
  14 threads. The sweeps saturate memory bandwidth at 8 threads (f64/f32 ≈ 1.9,
  the byte ratio).
- At the OpenMP default of 14 threads, a 2 m solve loses about 0.13 s against 8.

## Next steps

Configs default to the library's solver (MGCG since 2026-12-23); `-sor` configs and the
`kernel` suite pin SOR.

1. Edge diffusion: done profiling. It is 70 % of a default 2 m run, and the per-row
   parallel regions in `cell_sigma` make it slower above 8 threads. Decision and plan:
   [EDGE_DIFFUSION_PERFORMANCE.md](EDGE_DIFFUSION_PERFORMANCE.md).
2. (Folded into 1: the serial part and the 8 → 14 thread slowdown of initialization are
   `cell_sigma`'s fork/joins.)
3. Comfort pipeline: done profiling, see [COMFORT_PERFORMANCE.md](COMFORT_PERFORMANCE.md).
   The `comfort` suite runs the `qes_wind_comfort` build with the city and weather
   fetches replaced by a synthetic case and year; the 16 direction solves are 95 % of it.
   MGCG pass fusion was tried there and reverted (3 % on the comfort build). Worker
   memory: peak 61–63 → 39–41 B/cell per worker, bit-identical; `comfort_memory.py`
   measures it.
4. Add a real-city case (Gothenburg via `dtcc_core.datasets.city`, saved
   locally once so that benchmarks do not fetch). It brings footprint cleaning
   into scope (`city` phase; ~19 s upstream at 1 km²).
5. A CI-sized regression run (`smoke` + `standard --only downtown-2m`) with a
   stored baseline per machine.
