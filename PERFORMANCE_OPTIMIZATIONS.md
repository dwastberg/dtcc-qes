# CPU Performance Optimization Plan (`dtcc-qes`)

This document lays out a detailed, CPU-only optimization roadmap for `dtcc-qes` across three priority tiers (**P0**, **P1**, **P2**). Minor numerical differences (e.g., floating-point reassociation, fast minimax `erf`, iterative solver path differences within convergence tolerances) are acceptable; GPU backends are explicitly out of scope.

---

## 1. Empirical Baseline

Measured on Apple Silicon (`arm64`, 14 cores, OpenMP enabled) using a 49-building synthetic urban block (heights 12–48 m) with default `Solver(stop="velocity")`:

| Workload | Grid (`nz × ny × nx`) | Total | `prep` | `init` (params) | `sweeps` (iters) | `post` (turb) | `to_dtcc` |
|---|---|---:|---:|---:|---:|---:|---:|
| 2 m default (`wake=2`) | `34×119×119` (0.48M) | 0.145 s | 0.008 s | 0.032 s (26%) | 0.084 s (250) | — | — |
| 2 m `wake=3` (spreading) | `34×119×119` (0.48M) | 0.183 s | 0.007 s | 0.059 s (36%) | 0.102 s (300) | — | — |
| 2 m `wake_blend=0.1` | `34×119×119` (0.48M) | 0.170 s | 0.006 s | 0.067 s (43%) | 0.084 s (250) | — | — |
| **2 m + `Turb(wall_distance)`** | `49×119×119` (0.69M) | **2.804 s** | **2.542 s (91%)** | 0.031 s | 0.135 s (325) | 0.059 s | **0.343 s** |
| 1 m default (`wake=2`) | `68×238×238` (3.85M) | 0.978 s | 0.053 s | 0.223 s (23%) | **0.649 s** (500) | — | — |
| 1 m `wake=3` (spreading) | `68×238×238` (3.85M) | 1.297 s | 0.058 s | **0.402 s (31%)** | 0.779 s (600) | — | — |
| **1 m + `Turb(height)`** | `95×238×238` (5.38M) | **2.985 s** | 0.311 s | 0.243 s | **1.225 s** (700) | **0.998 s (33%)** | **2.742 s** |

**OpenMP thread scaling (`68×238×238`, 200 fixed sweeps):**
- 1 thread: `7.29 ms/sweep` (1.00×)
- 4 threads: `2.00 ms/sweep` (3.64×)
- 8 threads: `1.23 ms/sweep` (5.92×)
- 14 threads: `1.32 ms/sweep` (5.52× — regresses vs. 8 threads due to `k`-only static scheduling over 66 layers, barrier overhead, and DRAM bandwidth saturation)

**Real-city workload (`demo/wind_dataset.py`, 1 km × 1 km Gothenburg, 759 raw / 399–552 cleaned buildings):**
- At `resolution=2.0 m` (`518×518×34`, ~9.1M cells): `dtcc-core` load takes ~8 s, `prepare_footprint_domain` (`_footprints.py`) takes ~18.8 s — of which **~18.1 s (~96%) is inside upstream `dtcc_core.builder.clean_footprints`** (`condition_walls` ~13.0 s + `condition_polygon_coverage` ~4.9 s) and **~0.8 s is inside `dtcc-qes`'s own noding/merging/partition logic** (which scales $O(N^2)$ at $10^4$+ buildings) — and the pre-optimization 300-iteration mean-wind solve took **~3 s**.
- At `resolution=1.0 m` (`1040×1040×68`, 73.5M cells), grids are ~15×–20× larger than the 49-building synthetic block; enabling `Turbulence(mixing_length="wall_distance")` or `to_dtcc(include_physical_k=True)` hits all P0 bottlenecks severely, and per-direction initialization (`PolygonWake` / `SpreadingWake`) dominates once solver sweeps are optimized.
- **Implication**: Realistic city benchmarks (Gothenburg city geometry from `demo/wind_dataset.py`) must be tracked alongside synthetic micro-benchmarks, separating upstream `dtcc-core` cleaning time from `dtcc-qes` Python/C++ phases.

---

## 2. Cross-Cutting Engineering Constraints

1. **`pedestrian-v1` Policy Revision Hash (`CMakeLists.txt:94-110`, `pedestrian_qualification.h`)**:
   - The build hashes all C++ files under `src/qes_core/` and `src/cpp/` plus `CMakeLists.txt` and compiler flags into `DTCC_QES_POLICY_REVISION`.
   - Any C++ edit changes this hash, which sets `_qes.solver_policy_build_supported = False` (tests in `tests/test_adaptive_control.py` guard adaptive assertions with `qualified_build()`, and `tests/fixtures/turbulence_reference.py:26` checks `metadata["native_identity"] == _qes.solver_policy_revision`). Keep PRs cleanly scoped so qualification (`pedestrian_qualification.h`, `tools/make_physics_reference.py`, `tests/test_qualification.py`, `tests/test_adaptive_control.py`, `tests/test_compare_native_builds.py`) is performed once after P2 lands rather than per micro-change.
2. **Worktree Isolation & Benchmark Gate**:
   - Implement and benchmark each optimization in its own git worktree (separate branch, no merges until approved).
   - Benchmark every change on realistic urban data derived from `demo/wind_dataset.py` (Gothenburg city buildings, e.g., at 2 m / 1 m with `wall_distance`, `height` turbulence, and `to_dtcc(include_physical_k=True)`) as well as targeted micro-workloads, recording phase timings and max/RMS numerical deltas against baseline outputs.
3. **Numerical Acceptance Criteria**:
   - Mixing length (`LocalMixingSerial`): max absolute difference `< 1e-6 m` (exact algorithm, floating-point rounding only).
   - Turbulence (`TURBGeneralData`, `_stress_validity`): relative diff `< 1e-5` on valid fluid cells; identical PSD validity decisions (`stress_is_valid` == `stress_validity().valid` verified by `tests/native/check_stress_certificate.cpp`, and `spectral_limit` `rtol=2e-12` verified by `tests/test_spectral_limit.py`).
   - Mean-wind solver (SOR kernel & Multigrid): mass divergence and velocity error within requested `Solver` tolerance (`velocity_tolerance` / `tolerance`); verify against `tests/test_physics.py`, `tests/test_precision.py`, and `tests/test_solver_stop_rule.py`.

---

## 3. Priority Group P0 — Highest ROI, Immediate Bottleneck Elimination *(Merged on `main`: `2636bfd`, `47446d6`, `ae3d8e2`)*

**Goal**: Eliminate the catastrophic $O((1/\Delta x)^5)$ mixing-length stall, parallelize/fuse single-threaded turbulence computation, and eliminate Python LAPACK overhead in post-processing/export.

### P0.1 Exact $O(N)$ Separable 3D Euclidean Distance Transform for `LocalMixingSerial` *(Merged: `2636bfd`)*

- **Target**: `src/qes_core/winds/LocalMixingSerial.cpp` (`LocalMixingSerial::defineMixingLength`)
- **Current bottleneck**: Iterates serially over every exposed solid face and loops over all cells within Euclidean radius up to $3.6 H_{\max}$, using `std::lower_bound`/`upper_bound` and `std::sqrt`. Scales as $O(N_{\text{faces}} \cdot R^3) \propto (1/\Delta x)^5$; takes **2.54 s (91%)** on 0.69M cells at 2 m, and becomes unusable (minutes) on real-city grids like Gothenburg (`520×520×34` at 2 m or `1040×1040×68` at 1 m).

#### Mathematical Equivalence & Edge Cases
For any fluid cell centre $(x_i, y_j, z_k)$ ($k \ge 1$) and any solid cell $(i', j', k')$ ($k' \ge 1$) occupying box $[xf_{i'}, xf_{i'+1}] \times [yf_{j'}, yf_{j'+1}] \times [zf_{k'}, zf_{k'+1}]$:
$$\operatorname{dist}^2\big((x_i, y_j, z_k),\; \text{box}(i',j',k')\big) = \operatorname{gap}_x(i, i')^2 + \operatorname{gap}_y(j, j')^2 + \operatorname{gap}_z(k, k')^2$$
where $\operatorname{gap}(p, a, b) = \max(a - p, 0, p - b)$.
- Because the domain box is convex, the straight line from any fluid cell centre $p$ to any point inside a solid box first crosses the solid union at an interior solid/fluid face (never on the outer domain boundary).
- Therefore, the minimum distance to the **union of all solid boxes** ($k' \ge 1$) is mathematically identical to the minimum distance to all exposed solid/fluid faces in `LocalMixingSerial.cpp:152-170`.
- **Two-sided envelope exactness proof (uniform & stretched axes)**:
  For a 1D axis with faces $c_0 < c_1 < \dots < c_m$ and cell centres $p_j \in (c_j, c_{j+1})$, define:
  - $g_L(j, j') = f[j'] + (p_j - c_{j'+1})^2$ (exact for $j' < j$; strictly larger than $f[j'] + \operatorname{gap}(j, j')^2$ for $j' \ge j$ because $|p_j - c_{j'+1}| > \operatorname{gap}(j, j')$).
  - $g_R(j, j') = f[j'] + (p_j - c_{j'})^2$ (exact for $j' > j$; strictly larger than $f[j'] + \operatorname{gap}(j, j')^2$ for $j' \le j$).
  Therefore $\min\big(f[j],\; \min_{\text{all } j'} g_L(j, j'),\; \min_{\text{all } j'} g_R(j, j')\big) = \min_{\text{all } j'} \big(f[j'] + \operatorname{gap}(j, j')^2\big)$ **exactly** on both uniform and arbitrarily stretched grids! Each of $\min_{j'} g_L$ and $\min_{j'} g_R$ is a single textbook $O(m)$ Felzenszwalb–Huttenlocher lower envelope of parabolas with strictly monotone vertices.
- **`k_limit` bound**: When `height = highest - ground > 0`, `transition_end = ground + 3.6 * height = highest + 2.6 * height > highest`, so every solid cell ($k' \ge 1$) satisfies $z_{k'} < zf_{k'+1} \le \text{highest} < \text{transition\_end} \implies k' < k_{\text{limit}}$. Therefore Passes 1–3 only need to process layers $k \in [1, k_{\text{limit}} - 1]$ (plus $k = 0$ only if `z_face[1] > ground`).
- **Ground ghost (`k' = 0`)**: On flat terrain (`z_face[1] <= ground`), `k' = 0` is skipped identically to L119. On non-flat terrain where `z_face[1] > ground`, seed `D(i', j', 0) = 0` only where `solid(i', j', 0) && !solid(i', j', 1)` so Passes 1–2 compute horizontal box distance `Dxy(i, j, 0)`, and include `k' = 0` with vertex `zf[1]` in the lower-half ($g_L$) envelope of Pass 3 only (omitting `k' = 0` from $g_R$). Restore `mixingLengths[cell(i, j, 0)] = 0.0` if reusing `WGD->mixingLengths` as scratch buffer `D`.

#### Implementation Steps
1. **Compute `ground`, `highest`, and `k_limit`**:
   - Compute `ground` over `WGD->terrain`, then single OpenMP pass over `k = 1..cz-1` to find `highest` (`reduction(max: highest)`).
   - If `height <= 0`, fill fluid cells with `max(0.0, d.z[k] - terrain[i, j])` in one parallel pass and return immediately.
   - Compute `transition_start = ground + 3.0 * height`, `transition_end = ground + 3.6 * height`, and `k_limit` = first `k >= 1` with `d.z[k] >= transition_end` (or `cz`).
   - Precompute double-precision face arrays `xf[cx+1]`, `yf[cy+1]` using the exact midpoint `faces()` helper from `LocalMixingSerial.cpp:94-101`, and `zf[k] = double(d.z_face[k])`.
2. **Reuse `WGD->mixingLengths` as squared-distance buffer `D`** (already `std::vector<double>` of size `cx * cy * cz`, zero extra 3D allocations):
   - In Pass 1 over `k = k_start..k_limit-1`, `j = 0..cy-1` (`#pragma omp parallel for collapse(2)`):
     - Forward sweep (`i = 0..cx-1`): track `last_solid_x = -inf`; if solid seed, set `last_solid_x = xf[i+1]`, `D = 0`; else `D = (x[i] - last_solid_x)^2` (or `+inf`).
     - Backward sweep (`i = cx-1..0`): track `next_solid_x = +inf`; if solid seed, set `next_solid_x = xf[i]`; else `D = min(D, (next_solid_x - x[i])^2)`.
3. **Pass 2 — Exact 1D $y$-transform (`#pragma omp parallel for collapse(2)` over `(k, i)` for `k = k_start..k_limit-1`)**:
   - Thread-local scratch arrays of length `cy` (`f[cy]`, `out[cy]`, `v[cy]`, `z[cy+1]`).
   - Copy `f[j] = D[i, j, k]`, initialize `out[j] = f[j]`.
   - Run FH lower envelope for $g_L$ (vertices `yf[j'+1]`, skipping `+inf` entries) and update `out[j] = min(out[j], eval(y[j]))`.
   - Run FH lower envelope for $g_R$ (vertices `yf[j']`, skipping `+inf` entries) and update `out[j] = min(out[j], eval(y[j]))`.
   - Write `out[j]` back to `D[i, j, k]`.
   - Exact non-uniform FH intersection of parabolas at $(c_p, f_p)$ and $(c_q, f_q)$ ($c_p < c_q$):
     $$s = \frac{(f_q + c_q^2) - (f_p + c_p^2)}{2 (c_q - c_p)}$$
4. **Pass 3 — Exact 1D $z$-transform (`#pragma omp parallel for collapse(2)` over `(j, i)`)**:
   - Same two-sided FH lower envelope over `k' = k_start..k_limit-1` ($g_L$ with vertices `zf[k'+1]`, $g_R$ over `k' = 1..k_limit-1` with vertices `zf[k']`), evaluating at `d.z[k]` for `k = 1..k_limit-1`.
5. **Final fused pass (`#pragma omp parallel for collapse(2)` over `(k, j)`)**:
   - Zero `k = 0` ghost layer if used as scratch.
   - For `k = 1..cz-1`:
     - If `solid(i,j,k)`: `mixingLengths = 0.0`.
     - Else compute `seed = max(0.0, d.z[k] - terrain[i, j])`.
     - If `k >= k_limit`: `mixingLengths = seed`.
     - Else `dist = min(seed, sqrt(D))`, and if `d.z[k] > transition_start`, apply linear blend `min(seed, dist + weight * (seed - dist))`.

#### Verification & Expected Impact
- **Tests**: `pytest tests/test_mixing_length.py tests/test_turbulence.py tests/test_turbulence_domain.py`, plus direct cross-check comparing new EDT vs. legacy `LocalMixingSerial` on uniform, stretched (`VerticalGrid.auto`), courtyard/hole, overhang, and real Gothenburg geometries (`max_abs_diff < 1e-6`).
- **Expected impact**: **100×–2,000× speedup** (`2.54 s → <0.005 s` at 2 m synthetic; minutes → `<0.05 s` on 9M+ real-city cells). Zero extra 3D allocations.

---

### P0.2 Parallelize, Simplify, and Fuse `TURBGeneralData`, `TURBWall`, and `LocalMixingDefault` *(Merged: `47446d6`)*

- **Targets**:
  - `src/qes_core/winds/TURBGeneralData.cpp`, `TURBGeneralData.h`
  - `src/qes_core/winds/TURBWall.cpp`, `TURBWallBuilding.cpp`, `TURBWallTerrain.cpp`
  - `src/qes_core/winds/LocalMixingDefault.cpp`
  - `src/qes_core/dtcc/turbulence.cpp`, `src/qes_core/dtcc/turbulence.h`, `src/qes_core/dtcc/wind_runner.cpp`
- **Current bottleneck**: 100% single-threaded; **1.00 s (33%)** on 5.38M cells (`TURBGeneralData`), plus **0.25 s** in worst-stride `LocalMixingDefault`, plus `allocateMemory()` zero-filling 21 full 3D arrays (~84 bytes/cell) in `prepare()`.

#### Implementation Steps
1. **Fix `LocalMixingDefault::defineMixingLength` (`LocalMixingDefault.cpp:47-65`)**:
   - Invert loop order from `(i, j, k)` to `(k, j, i)` with `#pragma omp parallel for collapse(2) schedule(static)`.
   - Replace per-cell `domain.cell(i, j, k)` with plane offset `k * plane + j * cx + i`.
   - Also parallelize `WindRunner::mixing_length` export loop (`wind_runner.cpp:262-274`).
2. **Fix `TURBWall::get_stairstep_wall_id` (`TURBWall.cpp:39-120`) and `TURBWallTerrain` (`TURBWallTerrain.cpp:53-91`)**:
   - Replace the two worst-stride `(i, j, k)` passes + `std::unordered_set<int>` + `std::sort` with a single `(k, j, i)` OpenMP-parallel scan (per-thread local vectors merged in `k`-order) preserving the exact index bounds of each wall list (`i = 1..nx-2, j = 1..ny-2, k = 1..nz-3` for `wall_*_indices`; note `stairstep_wall_id` is only read by `set_stairstep_wall_flag`, where every cell is already covered by `wall_*_indices` — populate `stairstep_wall_id` directly from the 5-neighbor check in `(k, j, i)` order without hashset/sort, guaranteed unique and sorted).
   - In `TURBWall::comp_velocity_deriv_finitediff_stairstep`, parallelize each of the 6 wall-direction loops individually with `#pragma omp parallel for` (each list has unique `cellID`s; keeping the 6 loops sequential preserves exact overwrite precedence on 1-cell gaps).
   - In `TURBWallTerrain::comp_ground_velocity_deriv`, parallelize over `wall_below_indices` with `#pragma omp parallel for` (each `(i, j)` column has at most one terrain surface cell, so writes to `cellID` and `cellID + cell_plane` are disjoint across threads) and precompute per-`k` log-law denominator reciprocals (`inv_denom_single[k]`, `inv_denom_lo[k]`, `inv_denom_hi[k]`).
3. **Parallelize `TURBGeneralData` setup (`icellfluid`, `Lm`) & `derivativeVelocity()` (`TURBGeneralData.cpp:93-129, 265-360`)**:
   - Parallelize `Lm` scaling (`k, j, i`) and `iturbflag` / `icellfluid` initialization (remove bounds-checked `.at()`).
   - In `derivativeVelocity()`, hoist `inv_dx = 1.0f / dx`, `inv_dy = 1.0f / dy`, `inv_4dx`, `inv_4dy`, and per-`k` vertical weights (`inv_dz_array[k]` and stretched-grid coefficients `w_up[k], w_dn[k], inv_dz2[k]`).
   - Iterate `(k, j, i)` directly with `#pragma omp parallel for collapse(2)` over `(k, j)` instead of iterating flat `icellfluid` + `domain.getCellIdx(cellID)` (eliminates two 64-bit integer divisions per cell).
   - Compute face base `f = i + nx * (j + ny * k)` once per cell and access neighbors via `f + 1`, `f - 1`, `f + nx`, `f - nx`, `f + fplane`, `f - fplane`.
   - For `fixedHorizontalSpan`, hoist `radius`, `inner`, `outer`, `fraction` outside the spatial loops (constant for the entire domain).
4. **Precompute 2D `directions` table & `ambientTke` LUT**:
   - Compute the 2D `(ny-1) × (nx-1)` rotation table `(cos_theta, sin_theta)` in parallel over `(j, i)` (for columns `i = 1..nx-3, j = 1..ny-3` that have at least one fluid cell — preserving the exact `rotationFallbackColumns` count, accumulated with `reduction(+: ...)`).
   - Precompute `ambient_tke_k[k]` for `k = 1..nz-2` when terrain is flat (`ambientTkeAt(d.z[k])` depends only on `k`), eliminating per-cell binary search + two `std::log` calls.
5. **Simplify algebra in `getTurbulentViscosity()` and `stressTensor()`**:
   - Compute `float s2 = std::sqrt(2.0f * SijSij); float NU_T = LM * LM * s2; float r = (LM * s2) / cPope; float TKE = r * r;` — eliminates `std::pow(..., 2.0)` and division by `LM`, avoids `0/0` if `LM == 0`.
   - Compute `CoEps` **once** using `float s = std::sqrt(TKE) * cPope; float co_eps = 5.7f * (s * s * s) / LM;` — delete the duplicate `pow(..., 3.0)` in `stressTensor()` (L505) and remove dead `faceID` (L485) and dead `SijSij` (L499).
   - **Replace 4× 3×3 `matMult` calls (~180 flops) with exact Z-axis 2×2 rotation (~18 flops)**:
     - `txz` and `tyz` are mathematically invariant under $Q \cdot \text{diag\_scale}(Q^T \tau Q) \cdot Q^T$ (`c^2 + s^2 = 1`), and `tzz_out = std::fabs(sigWConst * tzz_in)`.
     - Only the symmetric 2×2 block `(txx, txy, tyy)` rotates via `c2 = c*c`, `s2 = s*s`, `cs = c*s`, `c2_m_s2 = c2 - s2`:
       - `txx_w = c2*txx + 2*cs*txy + s2*tyy`
       - `txy_w = c2_m_s2*txy + cs*(tyy - txx)`
       - `tyy_w = s2*txx - 2*cs*txy + c2*tyy`
       - `txx_w = std::fabs(sigUConst * txx_w)`, `tyy_w = std::fabs(sigVConst * tyy_w)`
       - Rotate back: `txx_out = c2*txx_w - 2*cs*txy_w + s2*tyy_w`, `txy_out = c2_m_s2*txy_w + cs*(txx_w - tyy_w)`, `tyy_out = s2*txx_w + 2*cs*txy_w + c2*tyy_w`.
6. **Fuse `getTurbulentViscosity` + `stressTensor` + `boundTurbFields` + `turbulence_fields` extraction with lazy legacy storage**:
   - In `TURBGeneralData::allocateMemory()`, allocate only persistent/gradient arrays (`iturbflag`, `Lm`, `Gxx..Gzz`); **lazily allocate** legacy output arrays (`txx..tzz`, `nuT`, `tke`, `CoEps`, `spectralScale`, `energyCapped`) only when `TURBGeneralData::run()` is invoked (i.e. `_solve_trace`, checkpoint `turbulence_sample`, or standalone native tests).
   - Add a fused `TURBGeneralData::runInto(TurbulenceData &result, const GridConfig &grid)` path called from `wind_runner.cpp` whenever no `trace_recorder` / observers are attached: runs `frictionVelocity()` → `derivativeVelocity()` → one OpenMP `(k, j, i)` loop computing `nuT`, `TKE`, `CoEps`, rotated & spectrally-limited `StressTensor`, `capped`, `stress_is_valid(stress)`, and counts (`reduction(+: ...)`) in registers, writing directly into `TurbulenceData` outputs.
   - Eliminates allocating/writing/reading 11 intermediate 3D arrays (~49 bytes/cell = **~264 MB** saved on 5.38M cells, **~450 MB** on 9.2M cells!).
   - Keep `TURBGeneralData::run()` sharing the exact same per-cell inline math helper so trace/monitor/native tests stay 100% consistent.

#### Verification & Expected Impact
- **Tests**: `pytest tests/test_turbulence.py tests/test_covariance_cap.py tests/test_spectral_limit.py tests/test_turbulence_inflow.py tests/test_turbulence_monitor.py tests/test_turbulence_reference.py tests/test_construction_capture.py`.
- **Expected impact**: **10×–20× speedup** on `postprocessing_seconds` (`1.00 s → ~0.06 s` on 5.38M cells) and `LocalMixingDefault` (`0.25 s → <0.005 s`), plus ~260–450 MB RAM savings.

---

### P0.3 Sylvester Fast-Path, Closed-Form Eigensolver, Native OpenMP `_stress_validity`, and Fast `_dtcc_order` *(Merged: `ae3d8e2`)*

- **Targets**:
  - `src/qes_core/dtcc/api/stress_validity.h`
  - `src/cpp/bindings.cpp`
  - `src/dtcc_qes/_statistics.py`
  - `src/dtcc_qes/result.py`
- **Current bottleneck**: `to_dtcc(include_physical_k=True)` took **2.74 s** on 5.38M cells — almost as slow as the entire wind+turbulence solve — because `_stress_validity` runs LAPACK `np.linalg.eigvalsh` in Python on every single cell, `_streamwise_std`/`_turbulence_intensity`/`to_dtcc` repeatedly compute `speed` and allocate full float64 copies in Python chunks, and `_dtcc_order` runs 9–10 single-threaded NumPy 3D transposes.

#### Implementation Steps
1. **Upgrade C++ `stress_validity()` & `stress_is_valid()` (`src/qes_core/dtcc/api/stress_validity.h`)**:
   - **Template core on `Real` (`float` or `double`)** so Python `float64` interpolants (`WindSample.stress`, `WindPointSample.stress`) are classified without narrowing to `float32`.
   - **Boolean fast-path (`stress_is_valid`)**:
     - Keep diagonal-dominance check, then add **Sylvester's criterion** on normalized `double` components (`a00 > 0`, `m2 = a00*a11 - a01*a01 > 0`, `det > 0` with a small safety margin `> 64 * eps(double)` to guard against roundoff on nearly-singular matrices). Strictly positive-definite tensors return `true` in ~15 flops!
     - Fall back to `stress_validity(stress).valid` only when inconclusive.
   - **Full spectral contract (`stress_validity`, needed for `tolerance = 32 * eps(float32) * spectral_radius` and `spectral_limit`)**:
     - Replace the 32-iteration Jacobi loop with **Smith's closed-form trigonometric 3×3 symmetric eigenvalue formula** (normalized by `scale = max(|s_i|)`): yields all 3 eigenvalues (`minimum_eigenvalue`, `spectral_radius`, `tolerance`) in ~35 flops + 1 `acos` + 1 `cos`.
     - If the normalized `minimum_eigenvalue` falls within a narrow guard band around `-stress_validity_relative_tolerance` (e.g., `std::abs(min_norm + tol_norm) <= 1e-10`) or if `spectral_limit` hits a degenerate near-repeated case, fall back to the exact 32-iteration Jacobi loop — guaranteeing **100% identical validity decisions** (`check_stress_certificate.cpp`) and `< 2e-12` relative accuracy on `spectral_limit` (`test_spectral_limit.py`).
2. **Expose native OpenMP `_qes._stress_validity(stress)` in `src/cpp/bindings.cpp`**:
   - Accepts contiguous `float32` or `float64` arrays of shape `(..., 6)` (non-contiguous arrays fall back via `np.ascontiguousarray`), releases the GIL, runs `#pragma omp parallel for` computing `(valid[n], tolerance[n])` using the C++ `stress_validity` kernel, and returns NumPy `bool` and `float64` arrays matching the input leading shape.
   - Wire `src/dtcc_qes/_statistics.py:_stress_validity` to call `_qes._stress_validity` directly (preserving exact return contract `(valid, tolerance)` and patchability in `tests/test_dataset_turbulence.py`).
3. **Cache-tiled OpenMP transpose `_qes._transpose_zyx_to_yxz(array)` & fast `to_dtcc` (`bindings.cpp`, `result.py`, `_statistics.py`)**:
   - Expose `_qes._transpose_zyx_to_yxz(array)` in `bindings.cpp` handling contiguous `float32`, `float64`, `int32`, `uint8` arrays of shape `(nz, ny, nx)` or `(nz, ny, nx, dim)` using cache-blocked `(y, x)` / `(z, x)` tiling parallelized over `y` with OpenMP.
   - Wire `_dtcc_order` in `src/dtcc_qes/result.py` to use `_qes._transpose_zyx_to_yxz` for supported contiguous dtypes (falling back to `.transpose(...).copy()` for other shapes/dtypes).
   - Also eliminate redundant work in `to_dtcc()` / `_statistics.py`:
     - Pass precomputed `speed` (or compute `speed`, `streamwise_std`, `turbulence_intensity`, `physical_k` via fast native OpenMP or fused helpers without allocating a full 3D `float64` copy of `velocity` or calling `_velocity_magnitude` 3 separate times).

#### Verification & Expected Impact
- **Tests**: `pytest tests/test_physical_k.py tests/test_sampling.py tests/test_point_sampling.py tests/test_results.py tests/test_turbulence.py tests/test_dataset_turbulence.py tests/test_spectral_limit.py` + native `check_stress_certificate` + randomized adversarial near-singular / negative-eigenvalue / subnormal 3×3 stress fuzz test comparing against `np.linalg.eigvalsh`.
- **Expected impact**: **10×–25× speedup** on `to_dtcc` (`2.74 s → ~0.10–0.15 s` on 5.38M cells) and derived turbulence properties (`streamwise_std`, `physical_k`).

---

## 4. Priority Group P1 — Solver Core & Multi-Direction Comfort Pipeline *(Merged on `main`: `e14353a`, `4f4dcf9`, `878bca5`, `d4a10cc`)*

**Goal**: Cut Poisson solve time by **3×–6×** via kernel/layout modernization, remove the $O(N^{4/3})$ asymptotic wall via Geometric Multigrid (MGCG) for **5×–25×** total solver speedups on fine grids, and cut 16-direction comfort wall time by **2×–6×**.

### P1.1 Modernize the Red-Black SOR Kernel & Threading *(Merged: `e14353a`)*

- **Targets**:
  - `src/qes_core/dtcc/solver_control.h` (`SolverController::run`)
  - `src/qes_core/solver/solver.h`, `src/qes_core/solver/solver.cpp`
  - `src/qes_core/solver/cpu_float32.cpp`, `src/qes_core/solver/cpu_float64.cpp`
  - `src/qes_core/solver/mass_diagnostics.h`
- **Current bottlenecks**:
  - `SolverController::run` invokes `state.advance(1, ...)` one sweep at a time (3 OpenMP fork/barriers per sweep + 2 clock reads per sweep).
  - `#pragma omp for` on `k` only (`nz = 34..95`) causes severe load imbalance (14 threads slower than 8 threads).
  - Stride-2 `if ((i+j+k)%2 == colour)` breaks SIMD and halves cache-line utilization.
  - Per-cell 24-byte stencil table gather even when >90% of cells have `mask == 63`.
  - Per-cell `std::isfinite` + `max_error` on sweeps where stopping doesn't inspect `max_error`.
  - Interior solid cells unnecessarily updated every sweep.

#### Implementation Steps
1. **Batch sweeps & hoist `#pragma omp parallel` (`solver_control.h:40-71`, `solver.cpp`, `cpu_float32.cpp`, `cpu_float64.cpp`)**:
   - Note that default `wind.run()` (`control == nullptr`) already calls `workspace.advance(max_iterations)` in one call (`wind_runner.cpp:494`), whereas `SolverController::run` calls `state.advance(1, ...)`.
   - In `SolverController::run`, compute `batch = min(next_checkpoint, next_residual, next_velocity_estimate, remaining_budget, max_batch)` (with `max_batch = 16` or `25`, falling back to `batch = 1` when a synthetic test clock is supplied so `test_native_deadlines.py` retains deterministic per-sweep clock checks).
   - Inside `SolverState::advance` / `rb32` / `rb64`, hoist `#pragma omp parallel` **outside** the `for (int s = 0; s < batch; ++s)` loop so threads fork once per batch instead of once per sweep (accelerating both default and controlled solves).
2. **Fuse `k=0` mirror copy into `k=1`**:
   - Eliminate the separate 3rd `#pragma omp for` loop (`lambda[i,j,0] = lambda[i,j,1]`) by writing `if (k == 1) lambda[c - plane] = new_val;` during the `k=1` red/black update. Cuts barriers from 3 to 2 per sweep.
3. **Fix OpenMP loop parallelism**:
   - Replace `#pragma omp for` on `k` with `#pragma omp for collapse(2) schedule(static)` (or `schedule(guided, 4)` when `omp_get_max_threads()` is large relative to `nz` / on heterogeneous P+E core CPUs) over `(k, j)`.
4. **Split Red/Black contiguous memory layout (`SolverState` internal representation)**:
   - Store `lambda`, `R`, and `masks_` internally as two contiguous half-width arrays: `red[k][j][h]` and `black[k][j][h]` where `h = i >> 1` (padded to SIMD alignment, e.g., 32/64 bytes per row).
   - For a row `(k, j)`, every red cell `h` reads contiguous black neighbors `black[h]` and `black[h ± 1]` (shift depends only on `(j + k) & 1`), `black[j ± 1, h]`, and `black[k ± 1, h]`.
   - Every inner `h` loop is now **unit-stride**, branchless, and directly auto-vectorizes to NEON (4×f32) / AVX2 (8×f32) / AVX-512 (16×f32), doubling effective cache-line bandwidth and eliminating false sharing.
   - Convert back to interleaved `(k, j, i)` only once during `finalize()` (or sample directly from red/black in `finalize()` and `check_estimate()`).
5. **Interior `mask == 63` SIMD fast-path + skip solid cells (`mask == 0`)**:
   - Mark interior solid cells with `mask = 0` during `PoissonOperator::build` (wall-adjacent fluid cells already zero their solid-facing weight, so solid cells are decoupled). Note: `solver.cpp:98` currently relies on `diagonal == 0` producing `inf` to trigger the solve-time nonfinite gate on malformed inputs, so `mask == 0` must be explicitly skipped in both the SIMD fast-path and scalar/lex/residual/finalize paths for solid cells while preserving the nonfinite check for malformed zero-diagonal fluid cells.
   - In the inner `h` loop, process chunks of `W = 8` (or `4` for f64) half-cells:
     - Load 8 mask bytes via `uint64_t m; std::memcpy(&m, &mask_row[h], 8);`.
     - **Fast-path 1 (`m == 0x0000000000000000ULL`)**: all 8 cells are solid interior — `continue;` (zero memory traffic to `lambda`/`R`).
     - **Fast-path 2 (`m == 0x3F3F3F3F3F3F3F3FULL`)**: all 8 cells are open fluid — compute `cx*(b_e + b_w) + cy*(b_n + b_s) + cm*b_u + cn*b_d - r` using loop-invariant `k`-plane scalars with `#pragma omp simd` (zero table gathers, 2 fewer multiplies/cell).
     - **Fallback (boundary chunk)**: scalar loop over the 8 cells (skipping `mask == 0`) using `tables_[k*64 + mask]` and `factors_[k*64 + mask]`.
6. **Defer `max_error` and `std::isfinite` checks**:
   - Template the inner kernel on `bool TrackError`.
   - Set `TrackError = false` for intermediate sweeps in a batch when `StopRule` is `FixedSweeps` or `VelocityEstimate` (only set `TrackError = true` on the final sweep of the batch or when `StopRule::LegacyTolerance` / `residual_interval` requires it).
   - Remove per-cell `if (!std::isfinite(error))`; instead, check `std::isfinite(sum_or_max)` once at the end of the batch (NaN/Inf propagates through IEEE-754 arithmetic; if nonfinite is detected, report numerical failure).
7. **2.5D Wavefront Temporal Blocking (optional phase 2 of P1.1 for grids > 2M cells)**:
   - When `lambda + R + masks` exceeds L3 cache, fuse `B = 2..4` RB sweeps over slabs of `j` (pipelining red sweep `s` at row `j`, black sweep `s` at row `j-1`, red sweep `s+1` at row `j-2`, ...) so `lambda` and `R` remain resident in L2/L3 across `B` sweeps, cutting DRAM bandwidth by `~2×–3×`.
   - Note: `B`-sweep wavefront tiling over `(j, k)` requires careful OpenMP synchronization (e.g., diamond tiling or `k`-slab wavefront with `#pragma omp task depend`). Implement steps 1–6 first and benchmark before adding temporal blocking.

#### Verification & Expected Impact
- **Tests**: `pytest tests/test_solver_control.py tests/test_solver_stop_rule.py tests/test_precision.py tests/test_physics.py tests/test_native_deadlines.py tests/test_adaptive_control.py` + thread-scaling benchmark at 1/4/8/14 threads.
- **Expected impact**: **3×–6× speedup** on SOR sweeps (`0.649 s → ~0.12–0.18 s` on 3.85M cells) and clean scaling up to 14+ cores.

---

### P1.2 Geometric Multigrid Preconditioned Conjugate Gradient (MGCG) Solver *(Merged: `4f4dcf9`, `d4a10cc`)*

- **Targets**:
  - New files: `src/qes_core/solver/multigrid.h`, `src/qes_core/solver/multigrid.cpp`
  - Integration: `src/qes_core/solver/solver.h`, `src/qes_core/solver/solver.cpp`, `src/qes_core/dtcc/api/solver_types.h`, `src/dtcc_qes/solver_control.py`
- **Current bottleneck**: SOR iteration count grows as $O(N^{1/3})$ with resolution (250 iters at 2 m → 500 at 1 m → 1000+ at 0.5 m). On large or fine-resolution grids (5M–50M cells), SOR remains asymptotically slow even after P1.1.

#### Solver Architecture
The mass-consistency PDE is a symmetric positive definite (SPD) 7-point cell-centered finite-volume Poisson system $A \lambda = R$ with homogeneous Neumann walls on solid faces and ground (`k=0`), and homogeneous Dirichlet (`lambda = 0`) on open domain boundaries (lateral inflow/outflow and top).

1. **Outer Accelerator — Preconditioned Conjugate Gradient (PCG)**:
   - Wraps a single symmetric V(1,1) geometric multigrid cycle as preconditioner $M^{-1} r$.
   - Why MGCG over standalone MG? On complex stair-step urban geometry with thin 1-cell alleys and roofs, standalone geometric MG can stall slightly on isolated modes; PCG absorbs geometric coarsening imperfections and guarantees monotonic energy-norm convergence in **4–10 iterations** (independent of grid size!).
   - Keep CG dot products (`r·z`, `p·Ap`) in `double` even for `float32` solves to prevent loss of orthogonality.
2. **Coarsening Strategy (handling stretched vertical grids)**:
   - At each level $\ell$, inspect maximum vertical anisotropy $\alpha_\ell = \max_k (\Delta x_\ell / \Delta z_{\ell, k})$.
   - **Semi-coarsening**: If $\alpha_\ell > 2.5$ (typical near the ground in `VerticalGrid.auto` or pedestrian comfort grids where $\Delta z = 0.5\text{ m}, \Delta x = 2\text{ m}$), coarsen **only in $(x, y)$** (`2×2×1`) or **only in $z$** (`1×1×2`) depending on which direction has finer spacing, until cells are roughly isotropic, then use standard `2×2×2` full coarsening.
   - Coarsen down to a coarse grid of `≤ 8×8×8` cells and solve the coarsest level with 20 RB-GS sweeps or dense Cholesky.
3. **Coarse Operator Construction (Stair-Step Solid Boundaries)**:
   - Use **piecewise-constant Galerkin coarsening ($A_c = P^T A_f P$)** with 7-point stencil preservation:
     - With piecewise-constant injection/prolongation (each coarse cell averages its `2×2×2` fluid children), $A_c = P^T A_f P$ is **exact 7-point**, strictly SPD, trivially constructed in one OpenMP pass (coarse face conductance = sum of the 4 fine face conductances across the coarse face), and automatically respects all stair-step walls and zero-flux Neumann faces without any hand-tuned boundary logic!
     - Note: Unlike the fine level's 1-byte 6-bit mask, coarse face conductances take non-binary sums of fine conductances, so coarse levels store explicit 6-float stencils (total overhead across all coarse levels is only $6 / 7 \approx 0.85$ floats per fine cell).
     - Because `A_c` stays a 7-point stencil, every coarse level still uses the same Red-Black split layout for its smoother!
4. **Smoother**:
   - Symmetric V(1,1) cycle: 1 forward Red-Black Gauss–Seidel sweep (red then black, $\omega = 1.0$) on pre-smoothing, 1 reverse RB-GS sweep (black then red) on post-smoothing — guarantees $M$ is strictly symmetric positive definite for PCG.
   - Alternative for strongly stretched grids (if semi-coarsening alone isn't used): z-line Gauss–Seidel (Thomas algorithm along `k`, vectorized across `i` in SIMD).
5. **Stopping Rule & API Integration**:
   - Add `method: Literal["sor", "mgcg"] = "sor"` (later switchable to default `"mgcg"` after validation) on `Solver`, keeping `"sor"` available for `pedestrian-v1` legacy reproducibility.
   - Map `Solver(stop="velocity")` directly to the exact PCG residual / estimated velocity correction (one MGCG iteration updates `lambda` globally, so convergence is checked every iteration instead of every 25 SOR sweeps!).

#### Verification & Expected Impact
- **Tests**: Unit tests verifying $A_c = P^T A_f P$ symmetry & SPD property on stair-step buildings, narrow 1-cell passages, courtyards, and stretched `VerticalGrid.auto` grids; end-to-end comparison against converged `float64` SOR (`max_divergence` and pedestrian velocity error within tolerance).
- **Expected impact**: **5×–25× speedup** on medium/large grids (e.g., 5–8 MGCG iterations ≈ 30 fine-grid sweep equivalents vs. 500–1,000 SOR sweeps), scaling linearly $O(N)$ with grid size.

---

### P1.3 Multi-Direction Comfort Pipeline (`comfort_dataset.py` & `PreparedWindModel`) *(Merged: `878bca5`)*

- **Targets**:
  - `src/dtcc_qes/comfort_dataset.py` (`QESWindComfortDataset.build`, `_directional_assessment`)
  - `src/dtcc_qes/wind.py` (`PreparedWindModel.run`)
  - `src/qes_core/dtcc/wind_runner.cpp`, `src/qes_core/dtcc/turbulence.cpp`, `src/qes_core/dtcc/log_sink.cpp`
- **Current bottlenecks**:
  1. `gust_gradient == "fixed_8m"` re-runs all **16 full mean-wind Poisson solves** just to evaluate `local` turbulence alongside `fixed_8m` (`comfort_dataset.py:131-138`).
  2. Each of the 16 directions copies 13+ full 3D volumes (`velocity`, `cell_flags`, `stress`, `tke`, `co_eps`, `mixing_length`, etc.) across C++→Python only to sample a single horizontal slice (`k = criterion.height`) and immediately `del solved`.
  3. All 16 directions run sequentially even though a single solve saturates at 6–8 threads — and `native_mutex()` (`log_sink.cpp:6`, `wind_runner.cpp:292`) currently serializes all native `WindRunner` calls process-wide to protect the global `BufferedLogSink`.

#### Implementation Steps
1. **Reuse solved mean-wind field for `fixed_8m` vs. `local` comparison**:
   - Add an internal option (e.g., `turbulence_variants=(local, fixed_8m)` or a `PreparedWindModel.run_turbulence_comparison(...)` helper) that runs the mean-wind solve **once** per direction, then runs `TURBGeneralData` with `fixed_horizontal_span=true` and `fixed_horizontal_span=false` on the same solved `WINDSGeneralData` (even better: reuse the already-computed `d*/dz` vertical derivatives and `Lm`!).
   - Eliminates 16 redundant Poisson solves in `QESWindComfortDataset.build`.
2. **Plane-only extraction & band-limited turbulence for pedestrian comfort**:
   - Add an optional `extract_layers: tuple[int, int] | None` parameter to the native runner:
     - When set (e.g. only layer `k_ped` for `nearest` sampling at `criterion.height`), only transfer the requested `k`-slice(s) to Python instead of full 3D volumes.
     - In `TURBGeneralData`, `derivativeVelocity()` only needs layers `[k_ped - 1, k_ped + 1]` (plus the `zRef` / 15 m reference plane for `u*` and `directions`), and `getTurbulentViscosity()`/`stressTensor()` only need to compute layer `k_ped`! That reduces turbulence work by **`nz`× (~30×–50×)** for pedestrian-plane-only comfort runs!
   - Hoist the `xx, yy = np.meshgrid(...)` and `crop` mask computation outside the 16-direction loop in `_directional_assessment`.
3. **Concurrent directional solves**:
   - Make `QESLog` sink routing `thread_local` in `log_sink.cpp` so `WindRunner` can drop the global process-wide `native_mutex()` (retaining per-runner `operation_mutex_` safety).
   - When running multiple directions (16 sectors) on CPUs with ≥ 8 cores, allow `W = 2..4` concurrent worker solvers sharing read-only geometry/mixing-length data, each given `max(1, n_cores // W)` OpenMP threads via `num_threads(n)` clauses (avoiding global `omp_set_num_threads` races).
   - Parallelizes both the memory-bandwidth-saturated solver and any remaining serial initialization/turbulence work across directions.

#### Verification & Expected Impact
- **Tests**: `pytest tests/test_comfort_dataset.py tests/test_comfort.py tests/test_comfort_results.py tests/test_prepared_wind.py`.
- **Expected impact**: **2× speedup** immediately for `fixed_8m` comfort runs, **~30×** reduction in turbulence compute & memory transfer for plane-only comfort runs, plus **~1.5×–2.5×** throughput gain from multi-direction concurrency.

---

## 5. Priority Group P2 — Parameterizations, Memory Footprint, Python Prep & Build Flags

**Goal**: Cut `initialization_seconds` by **3×–6×** (including default `wake=2` `PolygonWake` as well as `wake=3`, `wake_blend`, and `tall_buildings`), cut single-solve and multi-worker RAM footprint by **35%–50%** with zero-copy C++→Python array transfer, eliminate $O(N^2)$ Python/C++ geometry prep loops, and capture compiler/SIMD gains without breaking build or qualification contracts.

### P2.1 Wind Initialization & Building Parameterizations

- **Targets**:
  - `src/qes_core/winds/` (`PolygonWake.cpp`, `PolyBuilding.cpp`, `PolyBuilding.h`, `Building.h`, `WINDSGeneralData.cpp`, `SpreadingWake.cpp`, `PolygonBlendedWake.cpp`, `BlendedWake.cpp`, `UpwindCavity.cpp`, `Sidewall.cpp`, `TallBuildingZone.cpp`, `LogProfile.cpp`, `LayerProfile.cpp`, `Rooftop.cpp`, `StreetCanyon.cpp`, `StreetCanyonModified.cpp`, `Wall.cpp`)
  - `src/qes_core/dtcc/wind_runner.cpp`
- **Empirical post-P1 baseline (Gothenburg core 1 m, `327×334×46`, 36 conditioned buildings; Gothenburg full 2 m, `518×518×34`, 629 buildings)**:
  - Now that P1.1/P1.2 cut solver sweeps to tens of milliseconds, **`initialization_seconds` dominates native runtime** (`401 ms` vs. `~45 ms` sweeps on core 1 m; `836 ms` on full 2 m `wake=2`; `1,904 ms` on full 2 m `wake=3`).
  - **Key finding**: On default `Parameterizations()` (`wake=2`, used by `wind.run` and all 16 directions of `comfort_dataset.py`), **`PolygonWake.cpp` (`prepareWake` + `applyWake`) alone accounts for ~96% of `init` (`386 ms` of `401 ms` on core 1 m)** — and `applySpreadingWake` (`wake=3`, `511 ms`) *also* runs `PolyBuilding::applyWake(..., spreading=true)` for every building (`386 ms`) before `SpreadingWake::accumulate` (`~125 ms`)! Furthermore, on 73.5M-cell 1 m full-city comfort runs where RAM caps `workers=1`, any single-threaded code in `init` leaves 13 of 14 cores idle across all 16 wind directions.

#### Implementation Steps

1. **Accelerate `PolygonWake` (`wake=1, 2` default & `wake=3` cavity pass) and `PolyBuilding::faceExposed` (`PolygonWake.cpp:345-685`, `PolyBuilding.cpp:254-301`, `Building.h:102-133`)**:
   - **Parallelize the vertical `k`-loop inside `PolyBuilding::applyWake` (`PolygonWake.cpp:403`)**:
     - Across `k = k_bottom .. k_top`, every write to `u0`, `v0`, `w0`, `icellflag` (`4` or `5` on fluid cells), and `wakeCavity` touches **strictly disjoint `k`-planes**, while solid checks (`icellflag == 0 || == 2` at `k` and `kk`) are invariant to fluid wake flags `4`/`5`.
     - Move `u0_modified`, `u0_mod_id`, `v0_modified`, `v0_mod_id` (`L377-378`) to per-layer / thread-local scratch and apply deferred far-wake writes (`L673-679`) at the end of each `k` layer so `#pragma omp parallel for schedule(dynamic)` over `k` is race-free and deterministic (thread-count invariant).
   - **Short-circuit and precompute `PolyBuilding::faceExposed` (`PolygonWake.cpp:427, 528, 589, 651`, `PolyBuilding.cpp:254-301`)**:
     - Currently `L528`, `L589`, and `L651` run a full 2D DDA + $O(V)$ `containsXY` raymarch on **every `0.5 * dxy` step** (`u`, `v`, `w` = 3× per step), even when `u_wake_flag == 0` (`xu > farwake_factor * dn_u`), `dn_u <= 0`, `yu` is outside `[yi[id+1], yi[id]]`, or the target cell is solid! Check cheap scalar/flag guards *first* (still setting `*_wake_flag = 0` when `dn <= 0` so the `L662` all-zero `break` fires at the exact same `x_id`), calling `faceExposed` only on candidate active cells.
     - Optimize `Building::containsXY` and `Building::isFace` (`Building.h:102-133`): iterate ring-by-ring (`if (offsets.empty())` single-loop fallback, else `for (size_t r = 0; r + 1 < offsets.size(); ++r) for (size_t edge = offsets[r]; edge + 1 < offsets[r + 1]; ++edge)`) to eliminate per-edge `std::binary_search` (`O(V log R) → O(V)`), and add `if (ringOffsets.size() <= 2) return true;` at the top of public `isFace(edge)`. Also add a fast 2D AABB reject on `(x, y)` before scanning polygon edges.
     - Precompute per-edge exposure metadata when `exposedFaces == true`: in `PolyBuilding::faceExposed`, the 2D normal ray from edge `edge` at parameter `along ∈ [0, 1]` and all `containsXY` tests are **independent of `k`** (`k` only tests `icellflag_initial[cell(i, j, k)] == 0 || == 2`). Pre-classify edges whose outward normal strip has zero solid cells at `k = 1` as **unconditionally exposed ($O(1)$ return `true`)** (~85%–95% of urban facade edges!), falling back to the exact `faceExposed` DDA only on party-wall / concave / terrain-contacting edges.
   - **Hoist trig, reciprocals, and fractional powers (`PolygonWake.cpp:403-667`)**:
     - Hoist `cos_u = std::cos(upwind_dir)`, `sin_u = std::sin(upwind_dir)`, `inv_dx = 1.0f / dx`, `inv_dy = 1.0f / dy`, and per-edge `inv_dyi = 1.0f / (yi[id + 1] - yi[id])`, `dxi_dyi`, `dLr_dyi`. Replace `pow(r, 1.5)` (`farwake_exp = 1.5` at `L533, 594`) with `r * std::sqrt(r)` and `pow(x, 2.0)` with `x * x`.

2. **Eliminate Per-Direction Full-Grid Serial Overhead in `WINDSGeneralData` (`WINDSGeneralData.cpp`, `LogProfile.cpp`, `LayerProfile.cpp`, `Wall.cpp`, `wind_runner.cpp`)**:
   - **`WINDSGeneralData::resetICellFlag` (`WINDSGeneralData.cpp:470-476`)**: Parallelize the `icellflag_initial → icellflag` copy with `#pragma omp parallel for` (runs 16× in comfort workflows).
   - **`WINDSGeneralData::applyWindProfile` (`WINDSGeneralData.cpp:255-280`, `LogProfile.cpp:129-169`, `LayerProfile.cpp:13-20`)**:
     - Stop calling `u0.clear(); v0.clear(); w0.clear(); u0.resize(numFaceCentered(), 0.0f); ...` (`L255-260`), which `munmap`/`mmap`s and single-thread page-faults `12 B/face` (`882 MB` per direction at 1 m Gothenburg!) right before `LogProfile`/`LayerProfile` overwrites `k = 1..nz-2`. Keep capacity allocated across solves, zero `w0` and boundary planes `k = 0, nz - 1` in parallel, and parallelize **both** `LogProfile.cpp:129-169` (`std::fill_n` per `k`-plane on flat terrain) **and** `LayerProfile.cpp:13-20` (used by power-law, uniform, and measured profiles).
     - Fix the worst-stride `(i, j)` + `pow(..., 2.0)` `max_velmag` scan at `WINDSGeneralData.cpp:270-275` (`O(1)` on flat terrain, `#pragma omp parallel for reduction(max: max_velmag)` in `(j, i)` order on terrain).
   - **Parallelize `Wall::setVelocityZero` (`WINDSGeneralData.cpp:396`, `Wall.cpp:170-189`)** (note adjacent solid cells share boundary faces, so write `0.0f` idempotently — safe under OpenMP on `float` stores, or test `solid(i,j,k) || solid(i-1,j,k)` per face so every face has a single writer) and parallelize the 3D `wake=3` / `tall_buildings` post-loops (`WINDSGeneralData.cpp:461-467`, `wind_runner.cpp:35-44`, `wind_runner.cpp:55-63`).

3. **`SpreadingWake` (`wake=3`) (`SpreadingWake.cpp:86-173`, `WINDSGeneralData.cpp:411-468`)**:
   - **Cache `PolyBuilding::WakePreamble`**: Store `std::vector<PolyBuilding::WakePreamble> preambles(count)` in Loop 1 (`WINDSGeneralData.cpp:431-439`) instead of calling `prepareWake()` a second time at `L454` (remembering to still set `b->u0_h = roof_u[n] * shelter[n]; b->v0_h = roof_v[n] * shelter[n];` before `b->applyWake(this, preambles[n], true)`).
   - **Invert `k`-innermost stride with 1D row buffers (`SpreadingWake.cpp:139-173`)**: Keep `#pragma omp parallel for schedule(dynamic, 4)` over `j = j0_..j1_` (disjoint `j` rows across threads, avoiding multi-MB 2D buffers on diagonal wakes), precompute 1D row arrays of length `ni = i1_ - i0_ + 1` (`gu, gv, inv_r2_sigma_u, inv_r2_sigma_v, top_u, top_v`) plus `max_top_j`, then iterate **`k = 1..k1_` middle** (breaking when `z[k] > max_top_j`) and **`i = i0_..i1_` innermost** for unit-stride SIMD writes into `wakeDeficitU`, `wakeDeficitV`, `wakeRoofSpeed2U`.
   - **Monotone fast `erf` shared by `point()` and `accumulate()`**:
     - **Test contract (`tests/native/check_wake.cpp:95, 98, 104, 118, 259`)**: `check_wake` asserts exact `float ==` between `wake.point(c, i, j, k)` and `accumulate()`, `du >= 0.0f && du <= 1.0f`, y-symmetry `< 1e-5f`, and strict centreline monotonicity `du[i+1] <= du[i]` out to `6 sigma` (`t` up to `~8.5`). Standard `float` Abramowitz & Stegun 7.1.26 has polynomial ripple near `t ≈ 3–4` that can violate `du >= 0` or `du[i+1] <= du[i]`!
     - Use a **strictly odd, monotonically non-decreasing** rational Chebyshev `fast_erf` (error `< 1e-7` to `< 1e-9`, saturating smoothly to `±1` for `|t| >= 4.0`), clamp `erf(t1) - erf(t2)` with `std::max(0.0, ...)`, and route **both** `point()` and `accumulate()` through the identical `across()`/`vertical()` helper and `inv_r2_sigma` reciprocal.

4. **`PolygonBlendedWake` & `BlendedWake` (`wake_blend > 0`) (`PolygonBlendedWake.cpp:155-400`, `BlendedWake.cpp:12-55`)**:
   - **CI gate note**: CTest skips `wake_blend` (`-E '^wake_blend$'`) only because `profiles` is pre-existing `FAIL` on `main`, while `.github/workflows/ci.yml:37` runs `./build/native/check_wake_blend` directly and enforces **`thread_count_invariant` (`check_wake_blend.cpp:259-277`: `std::memcmp` bit-exact across 1 vs. 4 OpenMP threads)**!
   - **Hoist Gaussian kernels (`BlendedWake.cpp:34-44`)**: Row `n`'s kernel scale depends only on `n`, `h`, and `spread`; precompute `kernels[n]` (`0 <= n < max_rows`) once per building and share read-only across all slices, `k`-layers, and passes.
   - **Replace `std::unordered_map<double, int>` ray hashing (`PolygonBlendedWake.cpp:188-222`)**: Canonicalize `y = (y == 0.0 ? 0.0 : y)` (merging `-0.0` and `+0.0`), collect into a flat `std::vector<double>`, `std::sort` + `std::unique`, and assign ray IDs via `std::lower_bound` (ray IDs only index independent `rays[r]` entries; receiver order `(j, i, component)` is unchanged, keeping `thread_count_invariant` bit-exact).
   - **Hoist per-`k` and per-row heap allocations into thread-local scratch**: Reuse `mask` (`L155`) and `near_solid` (`L314`, making sure to `std::fill` all of `near_solid` to `0` per slice since `L315` stops at `min(ny-2, box.j1)` while `L376` reads `box.j1`), **and** hoist the much hotter per-`k`/per-row allocations inside `#pragma omp parallel` (`dn`, `lateral_speed` at `L332`, `WakeLattice` `data_`/`eligible_` at `L348`, and `filtered`/`accumulation` in `BlendedWake.cpp:22-24`) into per-thread reusable buffers.

5. **Targeted Parameterization & One-Time `prepare()` Optimizations**:
   - **`UpwindCavity.cpp:159-290`**: Hoist `if (height_factor * vortex_height <= z_front) continue;` right after `z_front` (`L159`) to skip entire `(j, i)` planes when `upwindCavityFlag == 3`, and move `faceExposed(...)` (`L169, 212, 255`) **last** after fluid-cell, `abs(y_u) <= abs(yf2[id])`, and `x_u` range checks.
   - **`Sidewall.cpp:72-77, 144-380`**:
     - Note `base_u, base_v` allocate nothing when `angleFade == 0` (default), have whole-building scope, and access `(i, j)` **far outside** `[i_start..i_end] × [j_start..j_end]` (downstream up to `max(face_len, 0.9 * R_scale_side)` and laterally into streets) — **do NOT index a dense footprint box**! When `angleFade > 0`, use a small reusable flat open-addressed hash table (or sparse log).
     - Parallelize the outer `k = k_start .. k_end - 1` loop inside `PolyBuilding::sideWall` (`Sidewall.cpp:144`): every `k` layer touches strictly disjoint `k`-planes of `u0, v0, icellflag, base_u, base_v`!
   - **`TallBuildingZone.cpp:90-184`**: Add 2D AABB squared-distance pruning (`dx_box^2 + dy_box^2 <= limit^2`) before the $O(V_a V_b)$ `tower.distance(other) <= limit && other.distance(tower) <= limit` pair check (`L90-105`, cuts >95% of pair checks on 550+ buildings); precompute staggered `u`-face and `v`-face 2D `zone()` weights once per `(i, j)` patch (`L157-182`) before looping `k` outer, `j` middle, `i` inner; and **delete the redundant `wall->setVelocityZero(this);` at `L184`** (`WINDSGeneralData.cpp:396` already ran it, and `!solid` guards at `L166, 174` never write solid faces).
   - **`StreetCanyon.cpp:344-440` & `StreetCanyonModified.cpp:366-460`**: Precompute per-edge midpoints, lengths, and unit normals on `PolyBuilding` once so `(LoopDB)` stops calling `atan2`, `cos`, `sin`, and `hypot` on every polygon edge of downstream buildings for every canyon ray; also replace `pow(x, 2.0)` with `x * x` across `Rooftop.cpp`, `UpwindCavity.cpp`, `Sidewall.cpp`, and `StreetCanyon*.cpp`.
   - **Safe building-level parallelism (`WINDSGeneralData.cpp:115-134, 323-393`)**:
     - Parallelize independent per-building geometry setup (`setPolyBuilding` + `prepareParameterFaces` / $O(V^3)$ `FacadeRuns.h`) in `WINDSGeneralData` constructor with `#pragma omp parallel for`.
     - Use greedy AABB graph coloring (falling back to sequential when `building_observer` is attached!) **only** where horizontal scopes are provably bounded and exact: `setCellFlags` (exact `[i_start, i_end] × [j_start, j_end]`, input order `0..N-1`), `rooftop` (exact `[i_start, i_end - 2] × [j_start, j_end - 2]`, height-sorted order), and `upwindCavity` (colored on each building's windward cavity union AABB, height-sorted order). **Do NOT color `sideWall` on footprint AABBs** (when `!exposedFaces`, `Sidewall.cpp:189-206` reads `icellflag == 9` written by earlier buildings' extended sidewall zones and reads solid boundary `u0`).

#### Verification & Expected Impact
- **Tests**: `ctest --test-dir build/test -E '^wake_blend$'` + `./build/test/tests/native/check_wake_blend` (verifying `thread_count_invariant` passes) + `pytest tests/test_parameterizations.py tests/test_wake_v3.py tests/test_wake_blend.py tests/test_tall_buildings.py tests/test_angle_fade.py tests/test_building_contacts.py`.
- **Expected impact**: **3×–6× speedup** on `initialization_seconds` across default `wake=2`, `wake=3`, `wake_blend`, and `tall_buildings` (cutting Gothenburg core 1 m `init` from `~400–560 ms` to `<100 ms` and full 2 m `init` from `0.84–1.90 s` to `~0.15–0.35 s`).

---

### P2.2 Memory Footprint Reduction, Parallel Solver Setup/Finalize & Zero-Copy Boundary

- **Targets**:
  - `src/qes_core/winds/WINDSGeneralData.h`, `src/qes_core/winds/WINDSGeneralData.cpp`, `src/qes_core/winds/Wall.cpp`, `src/qes_core/winds/TURBGeneralData.h`, `src/qes_core/winds/TURBGeneralData.cpp`
  - `src/qes_core/solver/solver.h`, `src/qes_core/solver/solver.cpp`, `src/qes_core/solver/cpu_float32.cpp`, `src/qes_core/solver/cpu_float64.cpp`, `src/qes_core/solver/mass_diagnostics.h`, `src/qes_core/solver/multigrid.cpp`
  - `src/qes_core/dtcc/wind_runner.cpp`, `src/dtcc_qes/comfort_dataset.py`
  - `src/cpp/bindings.cpp` and `owndata` test assertions in `tests/`
- **Post-P1 audit note**: P1.1–P1.3 already parallelized `rhs32`, `rhs64`, `centers`, `check_estimate`, `snapshot_`, `rb_masks_`, and default `mass_diagnostics`. The remaining bottlenecks are: (a) `24 B/cell` temporary `e..n` wall arrays during `prepare()`, (b) serial `SolverState::begin()` finiteness/zero-fill scans and un-fused 3-pass `finalize()` in both SOR and MGCG, (c) duplicated read-only arrays across `clone_worker` instances and retained scratch arrays, and (d) `owned_array` `std::memcpy` doubling output RAM in `bindings.cpp`.

#### Implementation Steps

1. **Bypass `e, f, g, h, m, n` (`24 B/cell`) in Production while Preserving Native Cut-Cell Tests (`WINDSGeneralData.cpp:53-75, 213-218`, `Wall.cpp:45-211`, `solver.cpp:18-84`, `wind_runner.cpp:173-176`)**:
   - **Native test contract**: Four C++ test binaries (`check_solver_phases`, `check_equation_residual`, `check_precision`, `check_safety`) directly mutate or read `WGD->e..n` to test explicit/cut-cell stencils, `CoefficientOwnership::Take`, dense residual oracles, and malformed nonfinite coefficients — do **not** remove `WGD->e..n` or `PoissonOperator`'s explicit path!
   - Add an opt-out parameter (e.g. `bool materialize_coefficients = true`, passed `false` by `WindRunner::Impl` at `wind_runner.cpp:173`) on `WINDSGeneralData` that skips allocating `e..n` (`240 MB` at 10M cells, `1.2 GB` at 50M cells) and skips serial `wall->defineWalls` + `wall->solverCoefficients` (`~47 ms` on core 1 m).
   - When `wind.e.empty()`, build `PoissonOperator::masks_` and `rb_masks_` **directly from `wind.icellflag` in one OpenMP `collapse(2)` `(k, j, i)` pass**, preserving the exact boundary mask conventions of `Wall::defineWalls` (`k = 0` and `k = nz - 2` get `mask = 63`; solid cells `icellflag == 0 || == 2` get `mask = 63`; `f` checks `i > 0`, `h` checks `j > 0`, `e/g/m/n` check neighbor `icellflag != 0 && != 2`). Also parallelize `PoissonOperator::build` when `e..n` *are* present.

2. **Trim Persistent & Multi-Worker Memory (`WINDSGeneralData`, `TURBGeneralData`, `MGCGSolver`, `comfort_dataset.py`)**:
   - **Share immutable arrays across `WindRunner::clone_worker` (`WINDSGeneralData.cpp:163-196`, `TURBGeneralData.cpp:183-199`)**: `ibuilding_flag` (`4B`), `icellflag_initial` (`4B`), `iturbflag` (`4B`), `icellfluid` (`~4B`), and `Lm` (`4B`) are 100% read-only after `prepare()`. Sharing them via `std::shared_ptr<const std::vector<...>>` saves **`~20 B/cell` per worker** (`~200 MB/worker` at 10M cells) and allows lowering `_WORKER_BYTES_PER_CELL` in `comfort_dataset.py:189` (`72 → ~48`), enabling higher worker concurrency on large grids within the RAM budget.
   - **Release one-shot scratch buffers & dead fields**:
     - After `TURBGeneralData` converts `WGD->mixingLengths` (`double`, `8 B/cell` = `400 MB` at 50M cells) into `Lm` (`float`, `4 B/cell`), `swap` `WGD->mixingLengths` with `{}` (recomputing via fast P0.1 EDT only if `WindRunner::mixing_length()` is explicitly called, and parallelizing `wind_runner.cpp:283-295`).
     - Release `wakeDeficitU`, `wakeDeficitV`, `wakeRoofSpeed2U`, and `wakeCavity` (`13 B/face`) at the end of `solve()` once `WindData::wake` is extracted (`wind_runner.cpp:696`), remove unused `z0_domain_u` and `z0_domain_v` (`WINDSGeneralData.h:136`), and free `MGCGSolver::CoarseLevel::diag` (`lv.diag = {};` at the end of `MGCGSolver::build_hierarchy` in `multigrid.cpp:440`, never read during `solve()`).

3. **Parallelize `SolverState::begin()`, `equation_residual()`, and Fuse `finalize()` (`solver.cpp`, `cpu_float32.cpp`, `multigrid.cpp`)**:
   - **`SolverState::begin()` (`solver.cpp:155-183`)**: Replace the serial `std::all_of` finiteness scan over `u0, v0, w0` with an OpenMP reduction (still throwing `qes::InputError` on nonfinite inputs as tested by `check_solver_phases:171`, `check_precision:66`, `check_safety:160`), parallel-fill `lambda` and `snapshot_` for multi-core page placement, and only zero `k = 0` and `k = cz - 1` of `R` (since `rhs32/64` overwrites all `k = 1..cz - 2`).
   - **Remove `double` `pow(alpha1, 2.0)` in `float32` kernels**: Replace `pow(alpha1, 2.0)` / `pow(alpha2, 2.0)` with precomputed `float` `alpha1_sq`, `alpha2_sq` in **both** `rhs32()` (`cpu_float32.cpp:119`) and `corrected_face` (`cpu_float32.cpp:488, 491, 494`).
   - **Fuse `finalize()` in both `SolverState` (`solver.cpp:409-446`) and `MGCGSolver` (`multigrid.cpp:1483-1581`)**:
     - Currently `finalize()` serially zero-fills `out.u/v/w` on first `resize`, runs 3 `corrected_face` calls per cell (calling `operator_.stencil` 3× and `rb_index` 6× per cell), runs a serial `std::all_of` in `float64`, then re-reads `out.u/v/w` in `centers()` and re-reads `out.u/v/w` a 3rd time in `mass_diagnostics()` (`~50 ms` on 9M cells — slower than 25 SOR sweeps!).
     - Template on `bool Compact` / `SweepOrder`, compute each cell's projected east/north/top faces once in registers, and fuse face projection + `centers(centered_layers)` + per-layer `LayerAccum` `mass_diagnostics` + finiteness check into **one OpenMP `collapse(2)` pass**!
     - Furthermore, when neither `turbulence`, `experiment`, nor `trace_recorder` is active (nor standalone test `SolverState::finalize(WINDSGeneralData&)`), skip allocating/writing `WINDSGeneralData::u, v, w` entirely — saving another **`12 B/face`** (`600 MB` at 50M cells)!
   - **Parallelize `equation_residual()` (`solver.cpp:500-542`)**: Use the deterministic per-`k` `LayerAccum` reduction pattern from `mass_diagnostics.h:38` so residuals stay bit-identical across thread counts.

4. **Zero-Copy `nb::capsule` Array Transfer (`src/cpp/bindings.cpp:94-280, 412-445`)**:
   - Plumb rvalue references (`WindData &&`, `TurbulenceData &&`, mutable `MixingLengthData`) through `transfer_result`, `python_result`, `turbulence_dict`, and the `mixing_length` binding (`L433: auto data = ...` instead of `const auto`).
   - Change `owned_array(std::vector<T> &&values, const nb::tuple &shape, const char *dtype)` to:
     1. **Empty-vector guard**: `if (values.empty())` return the existing 2-line `numpy.empty(shape, dtype=dtype)` fallback so empty `experiment`/`trace` vectors never pass `data() == nullptr` to `nb::ndarray`.
     2. **Non-empty zero-copy**: Heap-allocate `auto *owner = new std::vector<T>(std::move(values));`, wrap in `nb::capsule deleter(owner, [](void *p) noexcept { delete static_cast<std::vector<T> *>(p); });`, and return `nb::ndarray<nb::numpy, T, nb::c_contig, nb::device::cpu>(owner->data(), shape_arr.size(), shape_arr.data(), deleter).cast()` (keeping `T` **non-`const`** so returned NumPy arrays remain `writeable=True` as required by `tests/test_vertical_grid.py:156`!).
   - **C++17 evaluation-order guard**: At `bindings.cpp:200, 202, 224-243`, hoist all `.size()` expressions into `const std::size_t` locals **before** calling `owned_array(std::move(vec), nb::make_tuple(...))` so argument evaluation order can never read `.size()` from a moved-from vector.
   - **Update `flags.owndata` proxy assertions in 6 test files**: NumPy arrays backed by a `PyCapsule` / `nb::ndarray` base report `arr.flags.owndata == False` (`arr.base` is the capsule wrapper, completely independent of `WindRunner`). Update the 6 tests that used `flags.owndata` as a proxy for buffer independence (`tests/test_runner.py:43,89`, `tests/test_turbulence.py:204`, `tests/test_solver_control.py:42`, `tests/test_wind.py:36`, `tests/test_vertical_grid.py:160`, `tests/test_adaptive_control.py:52`) to assert non-aliasing (`not np.shares_memory(...)`) and lifetime survival across `del runner; gc.collect()`.

#### Verification & Expected Impact
- **Tests**: Full CTest (`check_solver_phases`, `check_equation_residual`, `check_precision`, `check_safety`) + `pytest tests/test_native_safety.py tests/test_runner_lifecycle.py tests/test_runner.py tests/test_precision.py tests/test_vertical_grid.py tests/test_adaptive_control.py` + AddressSanitizer build (`-DDTCC_QES_ENABLE_SANITIZERS=ON`) verifying zero leaks or use-after-free in `nb::capsule` deleters.
- **Expected impact**: **~35%–50% lower peak RAM** on single and multi-worker solves, near-zero `output_transfer_seconds` (`~90 ms → <1 ms` on 9M cells), and **3×–5× faster** `native_preparation_seconds` + `finalization_seconds`.

---

### P2.3 Python Prep $O(N^2)$ Fixes & Compiler/Build Flags

- **Targets**:
  - `src/dtcc_qes/_footprints.py`, `src/dtcc_qes/geometry.py`, `src/dtcc_qes/wind.py`
  - `src/qes_core/dtcc/model_inputs.cpp`
  - `CMakeLists.txt`, `src/qes_core/CMakeLists.txt`, `src/qes_core/solver/cpu_float32.cpp`, `src/qes_core/solver/cpu_float64.cpp`, `src/qes_core/solver/multigrid.cpp`
- **Real-city attribution note**: Profiling `wind.prepare` on Gothenburg (`759` raw buildings, `18.9 s` total) shows **~18.1 s (~96%)** is spent inside upstream `dtcc_core.builder.clean_footprints` (`_footprints.py:294`), while **`dtcc-qes`'s own `_footprints.py` code takes ~0.82 s** (`0.54 s` across 3 calls to `_node_cells`, `0.24 s` in `merge_roof_cells`, plus $O(N^2)$ scans that blow up at $10^4$+ buildings). Optimizing upstream `dtcc-core` wall conditioning is out of scope for this repo; P2.3 eliminates `dtcc-qes`'s quadratic scaling and redundant passes (`~0.82 s → <0.10 s` at 759 buildings; linear scaling to 10,000+ buildings).

#### Implementation Steps

1. **Eliminate $O(N^2)$ Loops & Redundant GEOS Passes in `_footprints.py` and `model_inputs.cpp`**:
   - **Inverted source index (`_footprints.py:377, 607`)**: Replace both `[i for i, c in enumerate(cells) if source_id in c.source_ids]` scans with a single $O(N)$ `source_to_cells: dict[int, list[int]]`.
   - **Vectorize `_node_cells` with Shapely 2.x array queries (`_footprints.py:199-237`)**:
     - Build unique `vertex_coords` `(V, 2)` and `pts = shapely.points(vertex_coords)`; run `touches = polygon_tree.query(pts, predicate="touches")` once. Because `_validate_partition` guarantees a non-overlapping polygon partition and every candidate vertex on an edge of `polygons[index]` touches `polygons[index]` itself, `any(other != index ...)` at `L230-233` is **bit-for-bit equivalent to `np.bincount(touches[0], minlength=len(vertex_coords)) >= 2`**!
     - Batch all directed ring segments `(E, 2, 2)` via `edges = shapely.linestrings(edge_coords)` and `point_tree.query(edges, predicate="intersects")` once (guarding empty `V == 0` / `E == 0`), preserving exact projection-sorted vertex insertion, `canonical_polygon`, and `_sorted_cells` determinism.
   - **Cache `finalize_footprints` across the 2-pass loop in `plan_footprint_domain` (`_footprints.py:622-650`)**:
     - Currently whenever *any* roof cells merge (`merges > 0`), `signature != final_signature` (`L646`) triggers a second `_city.prepare_domain` call that re-runs `merge_roof_cells` + `_node_cells` + `2× _validate_partition` with **identical `(origin, shape, resolution, effective_faces)` inputs**! Caching `(origin, shape, resolution, tuple(faces)) -> FinalizedFootprints` eliminates the duplicate 3rd `_node_cells` and 2nd `merge_roof_cells` pass completely.
   - **Single-cell / single-row fast-paths (`_footprints.py:38-51, 367, 476-490`)**:
     - In `merge_roof_cells` (`L476-490`), when `len(cells) == 1` (>80% of `(building_ids, roof)` groups), return `replace(cells[0], represented_roof=float(faces[roof]))` directly without calling GEOS `unary_union`, `intersection`, or `canonical_polygon`. Similarly skip `unary_union` when `len(rows) == 1` at `L367`, and replace the `while changed:` `points.pop(i)` loop in `_ring_key` (`L38-51`) with a single linear stack pass and `set` lookup.
   - **Monotonic cursors in `src/qes_core/dtcc/model_inputs.cpp:271-287`**:
     - Advance a persistent monotonic cursor `r_idx` through strictly increasing `ring_offsets` across buildings at **`L272-273`** ($O(B + R)$ vs. $O(B \cdot R)$), **and** advance a local ring cursor inside the vertex loop at **`L282`** to eliminate per-vertex `std::binary_search(ring_offsets.begin(), ring_offsets.end(), v)` ($O(V)$ vs. $O(V \log R)$).

2. **Native C++ 4-Connected `_raster_labels` (`src/dtcc_qes/geometry.py:51-75`, `src/cpp/bindings.cpp`)**:
   - Note `scipy` is a dev-only dependency (`pyproject.toml:57`), **not** a runtime dependency, and `tests/test_geometry_witnesses.py:32-38` asserts exact `np.testing.assert_array_equal` against `scipy.ndimage.label` (`0` on solid/False, sequential `int32` IDs `1..count` assigned in **row-major `(j, i)` seed order** with 4-connectivity).
   - Expose a ~30-line C++ row-major 4-connected BFS `_qes._label_fluid_2d(fluid)` in `bindings.cpp` and call it from `_raster_labels` (keeping the pre-call `_deadline` checks at `geometry.py:193, 229` intact).

3. **Eliminate Slow `deepcopy`s in `PreparedWindModel.run` (`src/dtcc_qes/wind.py:347-355`)**:
   - **At `wind.py:347` (`deepcopy(self._prepared.domain)`)**: Replace with the 2-line shallow copy already used by `_run_plane_on_runner` (`wind.py:386-388`: `domain = dict(self._prepared.domain); domain["vertical_grid"] = dict(domain["vertical_grid"])`).
   - **At `wind.py:355` (`deepcopy(result.metadata)`) — Mutation & JSON contract**:
     - `tests/test_prepared_wind.py:69-75` explicitly mutates returned nested lists/dicts in-place (`.metadata["footprints"]["solids"].clear()`, `.metadata["terrain"].clear()`, etc.) and `tests/test_qualification.py:75` calls `json.dumps(solved.metadata)`, so `MappingProxyType` or shared nested containers **will fail tests**!
     - Instead, pre-serialize static prepared metadata (`footprints`, `terrain`, `ignored_city_objects`, static `domain` base) once as a JSON string in `wind.prepare()` and materialize fresh mutable dicts via C-speed `json.loads(...)` in `PreparedWindModel.run()` (~10×–15× faster than Python `copy.deepcopy` on multi-hundred-building footprints).

4. **Compiler, `nanobind`, LTO & SIMD Build Flags (`CMakeLists.txt`, `src/qes_core/CMakeLists.txt`)**:
   - **Fix `nanobind` `-Os` override on `bindings.cpp` (`CMakeLists.txt:134`)**: `nanobind_add_module(_qes NB_STATIC ...)` currently omits `NOMINSIZE`, causing nanobind to append **`-Os` after `-O3`** in Release builds and throttling all OpenMP loops in `bindings.cpp` (`_stress_validity`, eigensolver, `_transpose_zyx_to_yxz`, turbulence stats). Add **`NOMINSIZE`** to `nanobind_add_module`.
   - **Safe IEEE-preserving math & loop-vectorization hints**:
     - Add `-fno-math-errno -fno-trapping-math` to `qesbuild INTERFACE` on `AppleClang|Clang|GNU` when `NOT DTCC_QES_ENABLE_SANITIZERS` (preserves IEEE NaN/Inf required by `std::isfinite` runtime gates and leaves the `CMakeLists.txt:62-91` `-ffp-contract` probe untouched).
     - Add `#elif defined(__GNUC__) \n #pragma GCC ivdep` alongside `#pragma clang loop vectorize(enable)` on the 8-wide interior kernels in `cpu_float32.cpp:54,78`, `cpu_float64.cpp:53,77`, and `multigrid.cpp:27` so Linux GCC vectorizes identically to Clang.
   - **Scoped Release LTO (`DTCC_QES_ENABLE_LTO`, default `ON` for Release when `NOT DTCC_QES_BUILD_TESTS`)**:
     - Guard with `check_ipo_supported()`. Keep LTO off by default when `DTCC_QES_BUILD_TESTS=ON` (so building 20+ native test targets and running `tests/test_openmp_configuration.py`'s nested `cmake --build` stays fast), and under GNU GCC append `-ffat-lto-objects` whenever LTO is active so `tools/check_native_symbols.py` (`nm -u -C`, tested in `tests/test_build.py:67`) can still inspect `.a`/`.o` symbol tables. Include the LTO setting in `DTCC_QES_POLICY_IDENTITY` (`CMakeLists.txt:101`).
   - **Portable `x86_64` AVX2 runtime dispatch (`cpu_float32`, `cpu_float64`, `multigrid`)**:
     - **Build-test constraint (`tests/test_openmp_configuration.py:48-52`)**: That test parses `compile_commands.json`, filters `("cpu_float32.cpp", "cpu_float64.cpp", "/solver/solver.cpp")`, asserts **`len(kernels) == 3`**, and asserts each command ends with `-ffp-contract=<mode>`! Therefore, **never** compile `cpu_float32.cpp` or `cpu_float64.cpp` twice under the same filename, and **never** force FMA contraction when `DTCC_QES_FP_CONTRACT` is `off`.
     - Use single-TU `__attribute__((target("avx2")))` (or `"avx2,fma"` **only** when `DTCC_QES_FP_CONTRACT` is not `off`, or distinct `*_avx2.cpp` TUs linked to `qesbuild`) on the 8-wide interior solver/MGCG kernels (`sor32_interior8*`, `sor64_interior8*`, `spmv0_interior8_dot`) dispatched once per batch via `__builtin_cpu_supports("avx2")`.

#### Verification & Expected Impact
- **Tests**: `pytest tests/test_footprints.py tests/test_dataset_footprints.py tests/test_geometry_witnesses.py tests/test_prepared_wind.py tests/test_qualification.py tests/test_build.py tests/test_openmp_configuration.py`.
- **Expected impact**: **8×–10× speedup** on `dtcc-qes` `_footprints.py` conditioning/merging (`~0.82 s → <0.10 s` on 759 Gothenburg buildings; linear scaling to 10,000+ buildings), **10×+** faster `PreparedWindModel.run` metadata/ witness labeling, **10%–25%** C++/bindings uplift from `NOMINSIZE` + math/LTO flags, and **2×–4×** solver SIMD uplift on portable `x86_64` wheels.

---

## 6. Execution Status & Remaining Sequence

| Stage | Status | Work Items | Key Risk / Guardrail | Validation Suite |
|---|---|---|---|---|
| **Milestone 1 (P0)** | **Done (`2636bfd`, `47446d6`, `ae3d8e2`)** | P0.1 (3D box-EDT) → P0.2 (OpenMP fused turbulence + lazy buffers) → P0.3 (Sylvester + Smith 3×3 eigensolver + tiled transpose) | Preserved PSD certificate & exact wall-distance mixing length | `test_mixing_length.py`, `test_turbulence*.py`, `test_physical_k.py`, `check_stress_certificate` |
| **Milestone 2 (P1)** | **Done (`e14353a`, `4f4dcf9`, `878bca5`, `d4a10cc`)** | P1.1 (split RB layout, 8-wide SIMD interior, hoisted OpenMP, batched controller) → P1.2 (opt-in Galerkin MGCG + semi-coarsening) → P1.3 (1-layer extraction, dual `fixed_8m`+`local` turbulence, multi-worker comfort) | `Solver.method` schema synced; single-layer finalize works for both SOR and MGCG | `test_solver*.py`, `test_mgcg.py`, `test_comfort*.py`, `test_native_deadlines.py` |
| **Milestone 3A (P2.1)** | **Next (worktree 1)** | `PolygonWake` OpenMP `k`-loop + `faceExposed` fast-path/guards → per-direction `WINDSGeneralData` parallel profile/reset → `SpreadingWake` row-buffer + monotone `erf` → `PolygonBlendedWake` scratch/sorted rays → `TallBuildingZone` / `Sidewall` / `StreetCanyon` / colored `rooftop` & `upwindCavity` | Keep `check_wake` (`point == accumulate`, monotone tail) and `check_wake_blend` (`thread_count_invariant` `memcmp`) bit-exact; do **not** color `sideWall` on footprint AABBs | `check_wake`, `check_wake_blend`, `test_parameterizations.py`, `test_wake*.py`, `test_tall_buildings.py`, `test_angle_fade.py`, `test_building_contacts.py` |
| **Milestone 3B (P2.2)** | **Next (worktree 2)** | Production `e..n` bypass → `clone_worker` shared `shared_ptr` buffers & scratch release → parallel `begin()`/`equation_residual()` & fused `finalize()` (SOR + MGCG) → zero-copy `nb::capsule` + `owndata` test updates | Keep `WGD->e..n` populated for standalone native tests; handle `values.empty()`, non-`const` writeable `T`, and `.size()` sequencing; verify under ASan | `check_solver_phases`, `check_equation_residual`, `check_precision`, `check_safety`, `test_native_safety.py`, `test_runner_lifecycle.py`, ASan build |
| **Milestone 3C (P2.3)** | **Next (worktree 3)** | `_footprints.py` (`_node_cells` batching, `plan_footprint_domain` cache, `merge_roof_cells` fast-path, `source_to_cells`) + `model_inputs.cpp` cursors → C++ `_label_fluid_2d` → `PreparedWindModel` shallow/JSON metadata copy → `NOMINSIZE`, `-fno-math-errno -fno-trapping-math`, scoped LTO, `x86_64` AVX2 dispatch | Preserve `test_prepared_wind.py` mutable metadata + `json.dumps`, `test_geometry_witnesses.py` row-major labels, `check_native_symbols.py` (`-ffat-lto-objects`), and `test_openmp_configuration.py` (`len(kernels) == 3`, `-ffp-contract`) | `test_footprints.py`, `test_geometry_witnesses.py`, `test_prepared_wind.py`, `test_build.py`, `test_openmp_configuration.py` |
| **Milestone 4 (Qualification)** | **After P2 merge (if requested)** | Re-qualify `pedestrian_qualification.h` (`DTCC_QES_POLICY_REVISION`) and regenerate `tests/fixtures/reference/audited-physics/` via `tools/make_physics_reference.py` | Explicit qualification review gate once all C++/CMake changes stabilize | Full `ctest` + full `pytest` (including `physics_reference` and `test_qualification.py`) |

