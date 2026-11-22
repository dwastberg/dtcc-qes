# Wake Edge Blending Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Give the wake-code-2 cavity and far wake physical shear-layer edges instead of
one-cell steps. The comfort experiment tests whether this reduces gust ridges and grid dependence. It ships as an opt-in option `Parameterizations(wake_blend=c)`; the
default stays bitwise unchanged.

**Architecture:** When `wake_blend > 0`, a new per-building pass `PolyBuilding::applyBlendedWake`
replaces the per-face ray marching of `PolyBuilding::applyWake`.

1. It evaluates the unchanged Röckle/Fackrell cavity and far-wake formulas on a lattice in the
   building's wind frame, keeping the existing termination and exposure rules per strip.
2. It blurs the lattice across the wind with a Gaussian of width σ = c·(x − x1). This is the
   side shear layer growing from the upwind corners, as `wake=3` already does.
3. It interpolates the result onto the staggered faces.

The planned kernel, `winds/BlendedWake`, isolates lattice arithmetic from QES geometry.

**Tech Stack:** C++17 (vendored QES core, OpenMP), nanobind bridge, Python 3.13, pytest,
CMake/ctest, `uv`.

**Spec:** [`COMFORT_STREAK_INVESTIGATION.md`](COMFORT_STREAK_INVESTIGATION.md), fix direction 1
and the section "Where the steps come from".

## Implementation record

The geometry pass lives in `src/qes_core/winds/PolygonBlendedWake.cpp`. Code 2 dispatches
to it only when the coefficient is positive. The public model and the native
parameterizations keep the coefficient in double precision. The new public fields are
trailing fields to preserve positional calls and aggregate initialization. The precision
probe reads both archived and extended rows.

The production Gaussian and batched obstacle traversals were compared to the scalar
reference across all 16 directions of the frozen 1 m city. A displaced-wall test also
checks visibility of each bilinear donor from an eligible target. The city experiment
uses the buffered domain from the original speed-step investigation for S1 and the
published 250 m × 250 m map for the remaining comfort gates.
Checked steps record execution. The results report identifies the passing and failing
criteria under their original thresholds. [Measured gate results](WAKE_EDGE_BLEND_RESULTS.md)

## Global Constraints

- `wake_blend` default `0.0`. With 0, every native and Python numerical field, flag and solver decision must be **bitwise
  identical** to `main` 82fa233 (same check as W1c in `WAKE_UPDATE_V2.md`).
- Require a finite number in `0 ≤ wake_blend ≤ 0.5` in both Python and the native bridge. A value > 0 requires `wake == 2`, otherwise `ValueError`
  in Python and a native bridge error.
- Predeclared primary value **c = 0.072**. Source: Brown & Roshko (1974), mixing-layer
  vorticity thickness growth dδ_ω/dx = 0.181 for λ = 1, and σ = δ_ω/√(2π) for an erf profile.
  The plane mixing layer motivates the lateral spread. Reusing this scale at the streamwise
  cavity junction is a separate modeling assumption. [Brown & Roshko (1974)](https://doi.org/10.1017/S002211207400190X)
  Variants 0.036, 0.144 and 0.2 (the `wake=3` spread) are **reported, never gated, never
  tuned** (memory: physics first, no overfit). Do not tune any constant on Cases D or E.
- Constants fixed in `BlendedWakeModel`: `lattice_step = 0.5` (× dxy), `taper_from = 2.5`,
  `taper_to = 3.5` (× dn, centred on QES's cut at 3·dn), `flag_threshold = 0.5`,
  `skip = 1e-4`, `gaussian_cutoff = 6` (× σ).
- Any `wake_blend ≠ 0` is outside `pedestrian-v1`: `unqualified_model_settings`, like
  `angle_fade`.
- Any edit under `src/qes_core` or `src/cpp` breaks policy identity. Re-qualify with
  `tools/check_policy_compatibility.py` (Task 7).
- Commit messages: short and focused, **no attribution or `Co-Authored-By` lines** (user rule).
- Never run docker.
- Rebuild the Python extension after native edits:
  `uv sync --frozen --all-groups --reinstall-package dtcc-qes`.
- Native checks:
  ```sh
  cmake -S . -B build/extension -DPython_EXECUTABLE:FILEPATH="$PWD/.venv/bin/python" -DPython_INCLUDE_DIR:PATH="$(.venv/bin/python -c 'import sysconfig; print(sysconfig.get_path("include"))')" -DDTCC_QES_BUILD_TESTS=ON -DCMAKE_BUILD_TYPE=Release
  cmake --build build/extension --parallel 8
  ctest --test-dir build/extension --output-on-failure
  ```

## Reference checks run before implementation

Run from the repository root with the validation dependencies installed:

```sh
OMP_NUM_THREADS=6 .venv/bin/python -m pytest -q \
  validation/tests/test_wake_blend_reference.py validation/tests/test_full_validation.py \
  tests/test_wake_v3.py::test_wake_edge_has_no_step
```

On baseline `82fa233` the cell-integrated Gaussian passed the analytic box test from
σ/h = 0.125 to 8. The original three-box rule gave a maximum error of 0.04020 at σ/h = 8.
The reference tests cover convex mixing, recovery of nonzero vertical wind, blocked
convolution, displaced edges on frozen masks, the ridge denominator and AIJ matrix identity.
The AIJ control enumerated 22 fast and 92 full specs per setting and ran Case A at
4 m with the default and the shipped `angle_fade=2.5` option. Fresh and cached model
metadata matched each request. A baseline record relabeled with the candidate key
failed verification. Task 6 requires the same checks with the implemented field.
The command above passed all 25 tests. The case matrices and controls can be rerun independently of the comfort dataset.

Two converged code-2 solves at 1 and 0.5 m took 375 and 600 sweeps. At 1.5 m height the
peak lateral speed gradients in the window 40–60 m behind the lee wall were 0.77487
and 1.36698 s⁻¹ (ratio 1.764). The original 10–60 m window gave 2.54756 and 3.13074 s⁻¹
(ratio 1.229) and would pass the proposed blended bound even on the baseline. Use the
farther window for both gradient gates. Before projection the native u-face peaks there
were 0.79905 and 1.41029 s⁻¹ (ratio 1.765). The source-only obstacle control at x = 166 m
registered a deficit behind the 4 m block, zero behind the 48 m block and a deficit on the
open strip in both runs. Both Release/OpenMP CTests passed (`wake_obstacles` and
`spreading_wake`). Candidate field, obstacle, parallelism, cost and comfort results
belong to the implementation tasks below.

## Review Focus

1. **Buildings with holes, courtyards or concave lee facades.** Each strip's lee is the
   downstream-most face crossing. A courtyard must not get a wake inside the building, and
   strip seams must be continuous. Test `courtyard_and_notch` in Task 2.
2. **A wake reaching the domain edge or a solid neighbour.** Only writable interior fluid faces receive updates. A geometric stop must
   still protect its shadow after convolution and interpolation. Task 2 separates the outflow and obstacle fixtures.
3. **Rotated wind (22.5°, 45°) on a 1 m grid.** No ray gaps or aliasing stripes may appear.
   Test `rotated_wind_no_stripes` in Task 2 (max lateral step at 22.5° within 1.2× that at 0°).
4. **Tall building (`high_rise=1`, `tall_flag`) cavity w-terms.** They must scale with the
   blended cavity weight, not switch on or off. Test `tall_cavity_w_continuous` in Task 2.
5. **Rounding differences across OpenMP thread counts.** The result must not depend on the
   thread count. Test `thread_count_invariant` in Task 2 (1 vs 4 threads, bitwise).

---

## File Structure

| File | Responsibility |
|---|---|
| `src/qes_core/dtcc/api/wake_model.h` | Add `struct BlendedWakeModel` constants |
| `src/qes_core/winds/BlendedWake.h/.cpp` (new) | Pure lattice kernel: storage, the across-wind blur with variable σ per row, bilinear sampling. No `WINDSGeneralData` |
| `src/qes_core/winds/PolygonWake.cpp` | `applyBlendedWake`: strip geometry, termination and exposure rules, filling the sharp lattice, writing faces and flags; dispatch in `polygonWake` |
| `src/qes_core/winds/PolyBuilding.h` | Declare `applyBlendedWake` |
| `src/qes_core/winds/WindModelInputs.h`, `dtcc/api/wind_config.h`, `dtcc/model_inputs.cpp`, `dtcc/pedestrian_policy.cpp`, `dtcc/api/canyon_contract.h`, `src/cpp/bindings.cpp` | Plumbing for `wake_blend`, range and dependency checks, policy |
| `src/dtcc_qes/parameterizations.py`, `src/dtcc_qes/wind.py` | Python option and metadata |
| `tests/native/check_wake_blend.cpp` (new), `CMakeLists.txt` | Native unit and integration checks |
| `tests/test_wake_blend.py` (new), `tests/test_parameterizations.py` | Python checks |
| `experiments/comfort_streaks/` (new) | Comfort-map experiment and metrics (S1–S4) |
| `validation/run_full_validation.py`, `validation/tests/test_full_validation.py` | Select, identify and verify each AIJ variant, including cached runs |
| `WAKE_EDGE_BLEND_RESULTS.md` (new, root) | Gate results and decision record |

---

### Task 1: Blended lattice kernel

**Files:**
- Create: `src/qes_core/winds/BlendedWake.h`, `src/qes_core/winds/BlendedWake.cpp`
- Modify: `src/qes_core/dtcc/api/wake_model.h` (append `BlendedWakeModel`); add `BlendedWake.cpp`
  to the core source list in `CMakeLists.txt` / `src/qes_core/CMakeLists.txt`, next to
  `SpreadingWake.cpp`
- Test: `tests/native/check_wake_blend.cpp` (unit section). Register it in `CMakeLists.txt`
  exactly like `check_wake` (lines 228–230), with test name `wake_blend`

**Interfaces:**
- Produces:
  ```cpp
  struct BlendedWakeModel { static constexpr double lattice_step = 0.5, taper_from = 2.5, taper_to = 3.5,
      flag_threshold = 0.5, skip = 1e-4, gaussian_cutoff = 6; };   // in wake_model.h
  enum class WakeField : int { CavityWeight = 0, CavityValue = 1, FarWeight = 2, FarDeficit = 3, CavityW = 4 };
  class WakeLattice {                     // one building, one layer, wind frame
  public:
    WakeLattice(double x0, double y0, double h, int rows, int strips);  // node (n,t) at (x0+(n+.5)h, y0+(t+.5)h)
    float &at(WakeField f, int n, int t); float at(WakeField f, int n, int t) const;
    double rowX(int n) const; double stripY(int t) const; int rows() const; int strips() const;
    void setEligible(int n, int t, bool eligible);  // geometry supplied by the caller
    void blurAcross(double spread, double x_origin);   // per row: σ_n = spread * max(rowX(n) - x_origin, 0)
    float sample(WakeField f, double xr, double yr) const;  // bilinear; 0 outside the lattice
  };
  double blendedTaper(double ratio);   // xu/dn -> 1 for <= 2.5, smoothstep down to 0 at 3.5
  ```

- [x] **Step 1: Write the failing unit checks** in `check_wake_blend.cpp`, functions called from `main`:
  - `lattice_blur_conserves_row_integral`: one row, strips with value 1 on t ∈ [40, 60) of 100,
    h = 0.25, spread 0.1, `x_origin` 0, row x = 20 (σ = 2). After `blurAcross`, the sum of
    the row's values is 20 within 1e-5. The max |difference| from the analytic box ⊗ Gaussian
    `0.5*(erf((y-a)/(√2σ)) - erf((y-b)/(√2σ)))` (y relative to the box centre, a = −2.5,
    b = 2.5) over all strips is < 1e-6 for the reference. Repeat on a padded row for
    σ/h = {0.125, 0.25, 0.5, 0.99, 1, 1.01, 2, 4, 8}. Check continuity of the
    numerical profile on either side of integer and half-integer widths.
  - `lattice_blur_zero_sigma_is_identity`: a row with x ≤ x_origin is bitwise unchanged.
  - `lattice_blur_rows_independent`: blurring a two-row lattice equals blurring each row alone,
    bitwise.
  - `lattice_sample_bilinear`: sampling at node centres returns node values exactly; sampling
    midway returns the mean within 1e-6; outside returns 0.
  - `taper_shape`: `blendedTaper(2.5)==1`, `blendedTaper(3.5)==0`, `blendedTaper(3.0)==0.5`;
    monotone non-increasing on a 0.01 grid over [0, 4].
- [x] **Step 2: Run and see them fail.** `cmake --build build/extension --target check_wake_blend`
  should fail to compile (`BlendedWake.h` is missing).
- [x] **Step 3: Implement the reference Gaussian.** At each row centre take σ =
  spread·max(x−x_origin, 0). Treat each strip as piecewise constant. At integer offset j
  integrate its bin using K[j] = Φ((j+0.5)h/σ) − Φ((j−0.5)h/σ), with Φ the standard
  normal CDF. Use offsets −ceil(6σ/h) through +ceil(6σ/h), normalize these kernel weights
  once, accumulate in double and store floats. For σ = 0 copy eligible inputs exactly.
  Filter each contiguous eligible segment separately. Blocked nodes receive zero and
  contribute zero. Use zero extension at segment and lattice ends, with no local
  renormalization. Row-integral conservation applies to fully padded, unobstructed rows.
  Test a narrow barrier with nonzero donors on one side only. Port the reference test
  for the 50/50 face update and recovery of nonzero background w at the downstream end.
  Optimize only against this reference and the cost gate in Task 4.
- [x] **Step 4: Run** `ctest --test-dir build/extension -R wake_blend --output-on-failure`.
  Expected: PASS.
- [x] **Step 5: Commit.** `git commit -m "Add blended wake lattice kernel"`

### Task 2: `applyBlendedWake` in the wake pass

**Files:**
- Modify: `src/qes_core/winds/PolygonWake.cpp` (new member function; dispatch in
  `PolyBuilding::polygonWake` at lines 55–58: `if (WGD->parameterizations.wakeBlend > 0)
  applyBlendedWake(WGD, building_id, wake); else applyWake(WGD, building_id, wake);`),
  `src/qes_core/winds/PolyBuilding.h`, and `src/qes_core/winds/WindModelInputs.h` (add
  `float wakeBlend = 0;` and extend `validateWakeDependencies()`: `wakeBlend > 0` requires
  `wakeFlag == 2`)
- Test: `tests/native/check_wake_blend.cpp` (integration section; fixtures from
  `building_fixtures.h`, set up as in `check_wake.cpp`)

**Interfaces:**
- Consumes: `WakeLattice`, `WakeField`, `blendedTaper`, `BlendedWakeModel` (Task 1); the
  `WakePreamble` from `prepareWake` (unchanged); `faceExposed` and `containsXY` (unchanged).
- Produces:
  `void PolyBuilding::applyBlendedWake(WINDSGeneralData *WGD, int building_id, const WakePreamble &wake);`
  and `BuildingParameterizations::wakeBlend`.

Geometry and labels have separate lifetimes. Before the parallel loop, prepare read-only
obstacle data for every queried layer (including the shared three-quarter-height layer
`kk`). Derive occupancy from the same pre-pass flags the corresponding legacy checks
use, preserving the initial-flag 7 rule for exposure and the 0/2 rule for termination.
Reuse immutable geometry/owner arrays where equivalent. Read `kk`, owner and stencil
occupancy exclusively through this data, including helper calls. A layer owns its lattice,
faces and centre labels at k. No worker may read another layer's mutable labels or
velocities. Complete the parallel region before starting the next building. A 1-vs-4
comparison checks reproducibility; review the read/write sets independently for races.

1. **Lattice.**
   - `h = lattice_step·dxy`. Strips cover `[y1 − m, y2 + m]` with `m = 6·σ_end + h`.
   - Rows run from `x1` to `x_end = max_t x_lee(t) + taper_to·max_t dn(t,k)`.
   - `σ_end = wakeBlend·(x_end − x1)`.
2. **Per strip t whose centre y_t lies in (y1, y2):**
   - `x_lee(t)` and its owning face: the downstream-most crossing of the centreline with a face
     edge, the same rule as `SpreadingWake`'s `lee_` table. Record the face id.
   - A strip has no wake unless the owning face satisfies `|upwind_rel_dir| < π/2`.
   - `y_norm = y_t ≥ 0 ? y2 : y1`.
   - `Lr_local` is interpolated on the owning face as in `applyWake`.
   - `exposed(t,k) = faceExposed(WGD, id, seed, k)` at the lee seed point.
   - `canyon_factor(t)` comes from the first `applyWake` loop's rules, walked along the centreline
     at layer `kk` with step `dxy`.
   - `x_stop(t,k)` comes from the second loop's termination rules (same `break` conditions,
     including the tall-building pass-over), walked at step `0.5·dxy` through the
     new taper end. Only geometric termination stops a strip here. The legacy 3·dn
     cutoff and the “all wake flags zero” cutoff would truncate the new taper.
   - `dn(t,k)` uses the existing three formulas (`tall_flag`, `z_s`, `x_sep`) with
     `yu = y_t` and `z_build(k)`.
3. **Receiver eligibility.** Distinguish an empty donor from a forbidden receiver.
   Clear strips beside the source can receive lateral spread. In the source silhouette,
   block positions upstream of their own lee, unexposed strips and positions at or
   beyond a geometric stop. Outside the silhouette trace obstacles from x1 along each
   padded strip, using the same layer/kk solid and pass-over rules. In all strips a solid
   is a barrier while occupied. Fluid behind a passable low obstacle reopens; a
   terminating obstacle blocks the rest of its strip. Split each row at these barriers.
   Hard shadow boundaries are intentional and must be included in the residual step counts.
4. **Sharp nodes.** For an exposed donor with dn > 0 and xu = x−x_lee > 0:
   - Let b = min(σ, 0.5·dn). Across [dn−b,dn+b], s is cubic smoothstep from 0 to 1,
     extended by 0 and 1 outside. For zero width use s = 0 at xu ≤ dn and 1 beyond.
     The cap keeps the junction clear of the wall and downstream taper at every allowed c.
   - X = 1−s. F = s·blendedTaper(xu/dn) when canyon_factor == 1, otherwise F = 0.
     The unassigned fraction is ambient, including the end of a fitted canyon cavity.
   - C = X·c_raw, where c_raw is −min(max(1−xu/(cavity_factor·dn),0)²,1)
     ·min(√(1−|y_t/y_norm|),1). D = F·min((dn/(xu+wake_factor·dn))^1.5,1).
   - W = X·w_cavity. At the sharp node compute w_cavity from the legacy tall u branch
     followed by the v min/max using the **raw** cavity velocities u0_h·c_raw and
     v0_h·c_raw, or zero for a normal building. Use the layer's horizontal centre
     coordinates and legacy z_build convention for w/flags. Preserve the distinct
     below-saddle dn formula for w/flags in PolygonWake.cpp; evaluate their weights in
     a separate lattice pass when it differs from horizontal dn. Zero all donor fields
     outside their support. Fill the five fields before filtering.
5. **Filter and write.** Blur the weighted fields using the eligible row segments. At
   each actual u, v, w face and cell centre recheck receiver eligibility in physical
   coordinates, including the exact crosswind strip's lee, exposure and obstacle trace.
   Use zero for forbidden bilinear donors or donors separated from the target by a
   barrier on the interpolation stencil. Use the original interpolation weights.
   At an external boundary skip faces outside the solver's writable interior. Skip a
   staggered face if either incident cell is solid (u: i−1/i, v: j−1/j, w: k−1/k).
   This guard also protects projected solid faces at rotated angles.
   - Write each component once, at its own face centre. For sampled fields X,C,F,D,W,
     skip if max(X,F) < skip. Horizontal velocity is
     u_new = u0_h·C + u_old·(1−X−D), and analogously for v. The three contributions
     are cavity, far wake and ambient with weights X, F and 1−X−F.
     With X = F = 0.5 and raw far deficit 0.8 the old-velocity coefficient is 0.10.
   - w_new = (1−X−F)·w_old + W. Tapering F recovers a nonzero incoming w continuously.
   - On eligible fluid centres give flag 4 to X ≥ 0.5, otherwise 5 to F ≥ 0.5;
     preserve 7 and 8. Across buildings the pass uses velocities from the preceding building.

- [x] **Step 1: Write the failing integration checks** (single 20 × 30 × 20 m building, 200 ×
  200 × 60 m domain, wind along +x unless stated; read `u0` after `applyParametrizations`):
  - `blend_off_is_code_two`: `wakeBlend = 0` gives `u0`, `v0`, `w0` and `icellflag` bitwise
    equal to a run without the field set.
  - `lateral_step_bounded_and_converges`: `wakeBlend = 0.072`. Take the max |Δu0| between
    laterally adjacent fluid faces at z = 1.5 m over global x ∈ [150,170] m (40–60 m behind the lee), divided by the
    spacing. Use the z faces and footprint from `sharp_lateral_gradient`. Compare dx = 1 m and dx = 0.5 m: the ratio (0.5 m / 1 m) is ≤ 1.25. With
    `wakeBlend = 0` the same ratio is ≥ 1.6, which asserts that the fixture shows the defect.
  - `lateral_integral_conserved`: at x = x2 + 30, the lateral integral of the deficit (1 − u0/u_inflow)
    with blending lies within 3 % of the same integral at `wakeBlend = 1e-6`.
  - `centreline_matches_sharp_interior`: on the centreline for xu ∈ [1.2·dn, 2.4·dn], `u0`
    with blending is within 0.01·u_inflow of `wakeBlend = 1e-6`.
  - `far_wake_ends_smoothly`: along the centreline, no adjacent step exceeds 0.03·u_inflow
    for xu ∈ [2·dn, 4·dn]. Extend the downstream domain beyond 4·dn plus two
    cells; require nonempty samples in every interval. Beyond 3.5·dn plus the
    interpolation stencil the velocity equals inflow. Seed nonzero background w
    to test its continuous recovery across the same taper.
  - `courtyard_and_notch` (review focus 1): a 40 × 40 m building with a 10 × 10 m courtyard,
    plus an L-shape with a 6 m notch in the lee facade. No wake writes inside the footprint.
    The max lateral step behind the notch is ≤ that behind a straight facade of equal extent
    plus 0.02·u_inflow.
  - `domain_edge`: put the lee wall 20 m from the outflow. Compare pre/post single-building
    writes to sentinel values on boundary and solid faces, including both incident cells.
  - `tall_block_and_low_pass_over`: use the dimensions from `check_wake_obstacles.cpp` in
    a 400 × 200 × 120 m domain. Source spans x = 100–120, y = 90–110, height 60 m.
    Blocker spans x = 150–156, y = 97–103; compare heights 48 and 4 m. Retain both
    geometries, run just the source wake on a frozen pre-wake field and difference it
    against that field. At z = 1.5 m test both the obstacle interior and fluid on the
    centreline 10 m behind its trailing edge. The tall block gives exactly zero source
    contribution in its protected shadow; the low block keeps its solid faces untouched
    and allows a measurable downstream source deficit (> 1e-4·u_inflow). Require a
    nonzero open-strip control at the same x. Repeat with the wind and pair rotated
    together by 22.5° to exercise the bilinear and staggered-face guards.
  - `rotated_wind_no_stripes` (review focus 3): at 22.5° and 45° on dx = 1 m, the max lateral
    step in the far wake is ≤ 1.2× the 0° value.
  - `tall_cavity_w_continuous` (review focus 4): `high_rise = 1` with a 15 × 15 × 60 m tower.
    Use a domain at least 120 m high. Across the external cavity transition the largest
    adjacent w0 step is ≤ 0.1·u_inflow. Test both signs of the internal tall-building
    prescription separately, including its legacy branch at xu = dn/2.
  - `thread_count_invariant`: reuse the obstacle pair with active labels on kk in an
    OpenMP build. Disable dynamic team sizing, verify teams of 1 and 4 actually ran,
    repeat four-thread runs and compare u0, v0, w0 and flags bitwise.
  - Compare both interior/integral controls above to actual legacy `wake=2,c=0` as
    well as `c=1e-6`. Record the three profiles and both differences: tiny positive c
    already changes strip ownership, resampling and taper. Investigate changes in the
    legacy interior before exposing the option. Run these prototype checks at both
    resolutions before Task 3.
- [x] **Step 2: Run and see them fail.** Run `ctest -R wake_blend`. Expected: FAIL on the first
  blended check (dispatch absent).
- [x] **Step 3: Implement** the dispatch, `BuildingParameterizations::wakeBlend`, the dependency check
  and `applyBlendedWake` as specified above.
- [x] **Step 4: Run.** `ctest --test-dir build/extension --output-on-failure` should pass
  completely, including `spreading_wake`, `wake_obstacles` and `check_facade_runs`.
- [x] **Step 5: Commit.** `git commit -m "Blend code-2 cavity and far-wake edges over a shear layer"`

### Task 3: Option, bridge, policy and metadata

**Files:**
- Modify: `src/qes_core/dtcc/api/wind_config.h` (`double wake_blend = 0.0;` beside
  `angle_fade`), `src/qes_core/dtcc/model_inputs.cpp` (range [0, 0.5] and
  `wake_blend > 0 ⇒ wake_flag == 2`, then `parameterizations.wakeBlend = float(...)`, next to
  lines 229–231), `src/qes_core/dtcc/pedestrian_policy.cpp:45` (`|| m.wake_blend != 0`),
  `src/qes_core/dtcc/api/canyon_contract.h:11` (same), `src/cpp/bindings.cpp:327`
  (`.def_rw("wake_blend", ...)`), `src/dtcc_qes/parameterizations.py` (field, validation,
  `_apply`, `_from_model`, docstring), `src/dtcc_qes/wind.py:459` (add `"wake_blend"` to
  `model_names`), `tools/precision_stagnation_probe.cpp:29` and
  `tools/validate_precision_stagnation.py:51` (field lists)
- Test: `tests/test_wake_blend.py`, `tests/test_parameterizations.py:25`

**Interfaces:**
- Consumes: `BuildingParameterizations::wakeBlend` (Task 2).
- Produces: `Parameterizations.wake_blend: float = 0.0`, `_qes.ModelSettings.wake_blend`,
  `metadata["model"]["wake_blend"]` and `metadata["model"]["parameterizations"]["wake_blend"]`.

- [x] **Step 1: Write the failing tests** in `tests/test_wake_blend.py`, modelled on
  `tests/test_angle_fade.py`:
  - `test_default_and_round_trip`: `Parameterizations().wake_blend == 0.0`;
    `_qes.ModelSettings().wake_blend == 0.0`; `from_dict(to_dict())` keeps 0.072.
  - `test_invalid_values` parametrised over `-0.01`, `0.51`, `nan`, `"x"`: `ValueError`
    matching `wake_blend`.
  - `test_requires_wake_two`: `Parameterizations(wake=3, wake_blend=0.072)` and
    `wake=1, wake_blend=0.072` raise `ValueError` matching `wake_blend requires wake=2`. The
    bridge also rejects `model.wake_flag=3; model.wake_blend=0.072` with `ValueError` matching
    `wake_blend`.
  - `test_metadata_records_value`: a `wind.run` on `tests/test_wake_v3.py::single()` with
    `wake_blend=0.072` gives `metadata["model"]["wake_blend"] == pytest.approx(0.072)`.
  - `test_unqualified_under_policy`: an adaptive solve with `wake_blend=0.072` reports
    `unqualified_model_settings`, the same assertion `test_angle_fade.py` makes.
  - `test_default_bitwise_unchanged`: `wind.run(single(), **SINGLE)` with and without an
    explicit `Parameterizations(wake_blend=0.0)` gives `np.array_equal` velocity and
    cell_flags.
  - `test_final_field_lateral_gradient_converges`: exactly the fixture in
    `test_current_code_two_far_wake_fixture` (wind 270°, 5 m/s, common explicit z faces,
    velocity stop, dx = 1 and 0.5 m). Require convergence and sampled height 1.5 m for
    all four solves. On adjacent valid cell centres of the sampled speed plane, take adjacent
    y differences divided by dx at global x = 150–170 m. Require the fine/coarse peak
    ratio ≤ 1.25 with c = 0.072 and ≥ 1.6 with true code 2. Also require a smaller
    fine-grid peak than the baseline. Report the original wider window separately.
  - Update `tests/test_parameterizations.py:25` so the expected dict includes `wake_blend=0.0`.
- [x] **Step 2: Run** `.venv/bin/python -m pytest tests/test_wake_blend.py tests/test_parameterizations.py -q`.
  Expected: FAIL (`unexpected keyword argument 'wake_blend'`).
- [x] **Step 3: Implement** the plumbing. The `Parameterizations` docstring gets one paragraph
  in the style of `angle_fade`: what it does, `0` keeps QES's sharp zones, 0.072 is the
  primary experimental value motivated by a plane mixing layer (Brown & Roshko 1974), and the option requires `wake=2`. Add the same to the
  README parameterization section (around line 185).
- [x] **Step 4: Rebuild and run.** `uv sync --frozen --all-groups --reinstall-package dtcc-qes`,
  then `.venv/bin/python -m pytest tests -q -x --ignore=tests/test_openmp_benchmark.py`.
  Expected: PASS, apart from the 4 known openmp preflight failures on the 14-core Mac (memory:
  release readiness). Report those and do not fix them.
- [x] **Step 5: Commit.** `git commit -m "Expose wake_blend as an opt-in parameterization"`

### Task 4: Default identity and cost

**Files:**
- Create: `experiments/comfort_streaks/identity_and_cost.md` (results only)
- Test: existing `tools/compare_native_builds.py` and `tests/test_compare_native_builds.py`

**Interfaces:**
- Consumes: the built extension from Task 3.

- [x] **Step 1:** Run the native build comparison used for W1c (`tools/compare_native_builds.py`
  between `main` 82fa233 and this branch, both backends) with `wake_blend = 0`. Expected: every
  case bitwise identical. Record the case count. W1c used 509 cases; a different count must
  be explained.
- [x] **Step 2:** After the Task 5 harness exists, time the total offline 16-direction demo
  at 1 m using the same cached inputs, hardware and thread count. Compare median wall
  time across three alternating baseline/candidate pairs. Also record parameterization
  timings for 247.5° and 270° to localize cost. **Gate P1:** total time rises by ≤ 10 %. If not, optimise the
  way W1d did (field tolerances max |Δu0| ≤ 0.005·U_ref against the unoptimised build; the
  largest adjacent step must not grow).
- [x] **Step 3: Commit.** `git commit -m "Record wake_blend identity and cost"`

### Task 5: Comfort-map experiment (the user's symptom)

**Files:**
- Create: `experiments/comfort_streaks/run_streaks.py` and `experiments/comfort_streaks/metrics.py`.
  Port `capture.py`, `edges.py` and `filtered.py`'s ridge metric from the investigation;
  the scratchpad copies are not durable.
- Create: `WAKE_EDGE_BLEND_RESULTS.md` (root), section 1.

**Interfaces:**
- Consumes: `Parameterizations(wake_blend=...)`.
- Produces: `run_streaks.py --resolution {1,2} --wake-blend C --out DIR`, which writes
  `planes.npz` (per-direction mean, GEM, σ_u at 1.5 m, cell flags and the published comfort),
  with global grid coordinates, geometry/validity masks, convergence diagnostics and input
  hashes. Run `metrics.py --baseline BASE1 BASE2 --candidate C1 C2` on the four
  captures (1 m then 2 m in each pair). Return counts, denominators and pass/fail per gate.

The comfort dataset takes no parameterizations argument. The script applies them by wrapping
`comfort_dataset.plan_footprint_domain` (as the investigation did) and **must assert** that
`metadata["model"]["wake_blend"]` equals the requested value. Use the investigation's UTM bounds (319845, 6397785, 320095, 6398035),
Lawson 2019 and October 2025–October 2026 ERA5 weather; pin the exact hourly timestamps
and record the input hashes in the first capture. Store the fetched city and weather with the
results, so that reruns are offline. Compare the same frozen city, weather window,
directions, vertical levels and solver settings. Require successful convergence at every
direction, exact coordinate alignment at each resolution, and identical geometry and
validity masks within each same-resolution pair. Treat a mismatch as an invalid comparison.

**Gates (fixed now, before any run), c = 0.072 against c = 0, demo case:**

| Id | Measure | Gate |
|---|---|---|
| S1 | Count horizontal and vertical common-fluid neighbour pairs with absolute speed difference > 1 m/s in the final 1 m plane. Freeze the subset where either **baseline** endpoint has flag 4 or 5. Count each pair once. | For **each** of 247.5° and 270°, ≥ 80% fewer on the frozen subset, and no increase over all common-fluid pairs. |
| S2 | Share of assessed cells rated “strolling” or worse in the published worst-season map, absolute 1 m vs 2 m gap | ≤ half of the same-run baseline gap (investigation baseline 7.6 percentage points). |
| S3 | Open-ground ridge share at 1 m, where σ_u exceeds the median of its 5 × 5 neighbourhood by > 0.5 m/s | For **each** of 247.5° and 270°, ≥ 50% relative reduction from baseline. Report every direction and its denominator. |
| S4 | Mean-only comfort class changed against c = 0, using the same weather and seasonal aggregation, 1 m | ≤ 10% of assessed cells. |

For S3 freeze open ground from baseline geometry: take assessed fluid cell centres at
least 10 m (horizontal Euclidean distance) from any building footprint. Require all 25
stencil cells to be in bounds, valid and finite in both fields. Compute the median on
the original plane before selecting centres. Use this same region for the two runs,
including open ground outside flag 5 so a shifted streak still counts. Report the
original full-plane ridge share alongside it. The 50% target is a predeclared acceptance
choice for the observed symptom. Record a zero baseline event count or empty region
as inconclusive for a relative-reduction gate. Candidate flags are descriptive only.

- [x] **Step 1:** Write `metrics.py` with a test `tests/test_comfort_streak_metrics.py`.
  - `ridge_share` on a synthetic plane with one 2-cell ridge of height 1 returns that ridge's
    cell share.
  - `step_pairs` on a plane with a single step of 2 m/s between flags 5 and 1 returns
    `{("far wake","fluid"): n}` with n equal to the step length.
  - Freeze the baseline mask, relabel every candidate wake cell as fluid while keeping
    its speed, and require identical counts. Translate the step outside the frozen mask:
    its all-fluid count must persist. Test masked holes, incomplete median windows,
    zero reference counts and rejection of misaligned grids. Compare fresh and cached
    captures for matching effective settings and convergence.
  - Run the tests before and after implementing the metrics.
- [x] **Step 2:** Run c ∈ {0, 0.036, 0.072, 0.144, 0.2} at 1 m and 2 m with separate output directories.
- [x] **Step 3:** Fill section 1 of `WAKE_EDGE_BLEND_RESULTS.md`: the S1–S4 table for every
  variant (gates on 0.072 only), plus figures (comfort at 1 m and 2 m for c = 0 and 0.072; a σ_u
  zoom like the investigation's `r1_zoom.png`). Add the residual step attribution by flag pair
  after blending: this decides whether canyon and sidewall need the same treatment
  (Phase 2 below).
- [x] **Step 4: Commit.** `git commit -m "Measure wake_blend on the comfort streak case"`

### Task 6: AIJ validation against wake=2

**Files:**
- Modify `validation/run_full_validation.py` (the runner used for the published scores)
  and `validation/tests/test_full_validation.py`. The runner imports `aij.campaigns`;
  adding an experiment name elsewhere cannot select a variant here.
- Record results in `WAKE_EDGE_BLEND_RESULTS.md`, section 2.

**Gates (fixed now), c = 0.072 against `wake=2` with c = 0, same build, turbulence on:**

| Id | Cases | Gate |
|---|---|---|
| V1 | A, B (held out), \|U\|/U_H at 2 m and 1 m | q and R each ≥ the c = 0 value − 0.01 |
| V2 | D, E (development), each matched headline comparison | q and R may fall by at most 0.01, as may FAC2. Absolute bias, absolute fractional bias (FB) and absolute slope deviation from 1 may grow by at most 0.01 in their reported dimensionless units. Use identical probe coverage. |
| V3 | D, E windy tail (first condition of C4 in `WAKE3_COMFORT_DEFAULT_PLAN.md` §6) | no worse than c = 0 |
| V4 | Cases A and B, 4 m, 2 m, 1 m, 0.5 m | reported: q and R against spacing for both values of c (grid convergence) |

- [x] **Step 1:** Add a validated `--wake-blend C` (default 0) to the full runner.
  Feed C into **every** baseline factory or replace every selected spec before hashing,
  execution, loading and reporting. Verify resolved wake=2, C, turbulence and distinct
  keys for each positive-C treatment. Require identical keys for omitted and explicit 0.
  Preserve the existing fast/full coverage (22 / 92 distinct specs per setting).
  Include the effective settings in `--list` and the report.
- [x] **Step 2:** Run the following commands after Task 3 and the runner change:
  ```sh
  for c in 0 0.072 0.036 0.144 0.2; do
    uv run --group validate python validation/run_full_validation.py --fast --wake-blend "$c" --output-root "validation/output/wake-blend/$c"
  done
  ```
  Run the same commands without `--fast` for the full comparison if the primary fast
  screen passes. For V4 use `aij.campaigns.ab_baseline(r, parameterizations=settings)`
  through `aij.execution.execute` at 4 and 0.5 m, reusing the 2 and 1 m records from
  the full runs. Score the same A/B K comparisons. For both fresh and cached records
  verify the record key, serialized spec, current fingerprint, wake flag and both
  `provenance.model.wake_blend` and `provenance.model.parameterizations.wake_blend`
  against the requested setting (absolute tolerance 1e-7). Compare equal case, state,
  direction, resolution and probe IDs. Missing records, missing metadata, unequal
  coverage or a settings mismatch invalidate the comparison. Test a deliberately
  mislabeled baseline record. Run V3 on the full 2 m D/E wind directions.
- [x] **Step 3:** Fill section 2 of the results file: all variants, held-out and development
  blocks separate, gates applied to 0.072 only.
- [x] **Step 4: Commit.** `git commit -m "Validate wake_blend on the AIJ cases"`

### Task 7: Re-qualification, changelog, decision

**Files:**
- Modify: `CHANGELOG.md` (Unreleased: experimental `wake_blend`), `WAKE_EDGE_BLEND_RESULTS.md`
  (section 3, decision)

- [x] **Step 1:** Follow `docs/solver-control-requalification.md`, including the isolated
  qualified builds and the serial, OpenMP and fresh output directory arguments to
  `tools/check_policy_compatibility.py`. Record
  the new identity and whether `pedestrian-v1` re-qualifies with `wake_blend = 0`. Do not use
  `validate_solver_release.py`.
- [x] **Step 2:** Write the decision. If the native/reference checks, default identity and qualification, S1–S4, V1–V3 and P1 all pass, recommend `wake_blend`
  as the comfort-dataset setting. A default switch for `wind.run` is a separate decision for
  the user, as with `wake=3`. If any gate fails: keep the option opt-in, record the failure,
  change no constant.
- [x] **Step 3: Commit.** `git commit -m "Record wake_blend decision"`

---

## Phase 2 (not planned in detail)

Street-canyon and sidewall zones own roughly 20–35 % of the remaining steps
(`COMFORT_STREAK_INVESTIGATION.md`). Their edges are near walls and do not draw the long
streaks. Task 5 Step 3's residual attribution decides whether they need the same shear-layer
treatment. If they do, write a separate plan with its own predeclared constants. The sidewall
already has angle-based fade weights to build on.

## Out of scope

- Changing the comfort pipeline (GEM formula, peak factor, the turbulence model's strain stencil).
  Fix direction 2 of the investigation is a separate plan.
- `wake=3`, and adding `result.wake.tke` to the comfort GEM. That gap is recorded in the
  investigation.
- A default switch.
