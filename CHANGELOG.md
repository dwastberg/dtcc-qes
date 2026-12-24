# Changelog

Versions before 0.1.0b2 were not released. Their features (unified `run()` API, solver control and the `pedestrian-v1` policy, turbulence, wind profiles, prepared models) are described in [README.md](README.md) and `docs/`.

Plan and result documents named below (for example `SOLVER_STOP_RULE.md`) are internal records kept with the archived qualification evidence; they are not part of the source distribution.

Every version below changes default results. Each one states what changes, how it was checked, and how to keep the previous behaviour where that is possible. The native identity is the source and arithmetic identity of the build (`_qes.solver_policy_revision`).

## Unreleased

Native identity `ba388e6708cf7d04ddc282dec2bfc92cc2bd6e42aed1c4ae0b3ed270912f377f`
(AppleClang 17 Release, default arithmetic). Default results change in the turbulence stress of
energy-capped cells and, through the gated lee cavity and the signed street tangent with the along-street bound
joining the default package, in the wake cavity behind lee faces turned more than 22.5 degrees from the wind and
inside street canyons. The default solver is now MGCG, and the `pedestrian-v1` policy is removed.

- **`lawson_2019` weather is checked before any solve.** The early check that every season has weather
  compared the criterion name with `"city_of_london"`, so the alias `lawson_2019` solved every direction before
  failing. Both names now fail before the city is fetched.
- **Python cleanup; no change to results.** The comfort dataset has one path for all worker counts, `wind.run`
  and prepared runs share their set-up, the long domain, footprint and sampling functions are split, and the
  parameterizations are table-driven. Their full description moved from the docstring to
  `docs/parameterizations.md`. `domain` metadata of prepared footprint runs lists `profile` and `footprints` in
  the same order as `wind.run`. The unused property `QESWindArgs.reference_condition` is removed.
- **Native cleanup; no change to results.** The turbulence closure of one cell is written once instead of three
  times, and the post-processing bindings are one overloaded function per operation instead of one per data type.
  The finished canyon study models `horizontal_reference_v1` and `joined_v1` are removed, with the private
  `canyon_*` arguments and records of `_solve_experiment` and the build option `DTCC_QES_CANYON_TEST_HOOKS`.
  Outputs are bitwise identical in the 509 cases of `tools/compare_native_builds.py`, serial and OpenMP.
- **MGCG is the default solver; changes default results.** `wind.Solver()` now resolves `method="mgcg"`, and
  the comfort and wind datasets use it. Bounded (time-budgeted, monitored) solves run SOR only, so with a
  budget and monitor, and with an explicit `relaxation`, a left-out method resolves to `"sor"`;
  `method="mgcg"` with a relaxation is rejected. `Solver(method="sor")` restores the previous default
  (`Solver(method="sor", stop="multiplier_change")` the one before the stop rule), and a stored spec without
  `method` still reads as SOR. Checked against SOR (`benchmarking/SOLVER_METHOD_COMPARISON.md`):
  - Fields on `mixed_downtown`: both within 4e-4 of the inflow speed of a float64 reference everywhere; MGCG
    is 4–14× closer to it (rms 6e-6 against 3e-5–1e-4).
  - AIJ A–E, 92 configurations at 2 m and 1 m: every score identical to three decimals; probe speed-ups
    differ by at most 7.3e-5; the revised gates show no harm.
  - Work at 1 m (51 M cells): 33 iterations and 1.4 s of solve against 1,575 sweeps and 8.4 s; whole run
    6.1 s against 13.0 s. On small grids the two are about equal (AIJ Case E, about 400 ms each).
  - Memory: the MGCG workspace is 21.4 B/cell against 12.1; the comfort worker estimate rises from 48 to
    60 B/cell, so a small machine may plan fewer parallel directions.
  - At its velocity stop MGCG leaves more divergence than SOR (2.9e-5 against below 1e-5 s⁻¹ on the
    one-building case); the velocity rule bounds velocity, not divergence.
- **Edge diffusion is about 2–3× faster; results unchanged.** It was 70 % of a default 2 m run once MGCG became
  the default, and got slower above 8 threads. Every change below is exact by construction, and fields are
  bit-for-bit equal on eleven cases (axis-aligned, oblique and 45° winds, 1 m, a veering profile, non-default
  edge-diffusion options) at 1 and 14 threads (`benchmarking/EDGE_DIFFUSION_PERFORMANCE.md`):
  - The shear-layer age sweep opened an OpenMP region per lattice row (about 8,000 per 2 m solve). Its solid
    lookups now run for all rows at once; the cheap row-to-row recurrence stays serial, one thread per sweep
    direction.
  - A face whose stencil holds only +0 keeps its +0 without sampling: about 90 % of faces, since the
    perturbation is local.
  - A band keeps a face's wall distances when its width is unchanged and no cell that changed since the
    previous band lies within reach: about 95 % of faces.
  - Each face's Gaussian weights are computed once for both sides, from a table when the sample ratio is
    exactly m/4.

  On `mixed_downtown`, 14 threads: a 2 m run 0.90 → 0.40 s, a 1 m run 6.2 → 3.2 s, 16 prepared directions
  13.8 → 5.7 s. One thread, 2 m initialization 1.97 → 0.59 s.
- **Comfort workers use about a third less memory; results unchanged.** A cloned worker's peak in a Lawson
  comfort build went from 61–63 to 39–41 B/cell, and what it keeps between directions from 51 to 24 B/cell.
  Plane solves now free the MGCG iterates and the volume faces after each direction, and read the
  tall-building weights on the output layer only. The worker budget is now 44 B/cell instead of 60, so where
  memory decides the plan more workers run: with the 1.5 GiB floor, the 1 m demo grid gets 2 workers
  instead of 1 (about 24 s instead of 31 s). The 1 m demo build with 4 workers now peaks at 7.1 GiB of heap
  instead of 10.1 GiB, with the same wall time. All plane-solve outputs, on main and cloned runners, are
  bit-for-bit equal (`benchmarking/COMFORT_PERFORMANCE.md`).
- **GCC builds contract within expressions only.** GCC's default `-ffp-contract=fast` fused multiply-adds
  across statements, so equal arithmetic in two code paths rounded differently and the native checks of
  compact against explicit operators and of monitored against plain sweeps failed (Linux CI since 2026-12-03).
  GCC now uses `-ffp-contract=on`, Clang's default, unless the build flags choose a mode. The canyon core and
  wedge helpers keep every operand valid on the branch not taken, since `-fno-trapping-math` lets GCC
  evaluate it. Clang builds give unchanged results.
- **MGCG is reproducible.** Its inner products are now summed per grid row in a fixed order instead of by an
  OpenMP reduction, whose combining order varies. Repeated solves and different thread counts give
  bit-identical iterates (previously the last bits of the double-precision CG scalars varied between runs).
  Cost per iteration on `mixed_downtown`: +1.9 % at 1 m (43.1 → 43.9 ms); at 2 m the fastest of three is
  unchanged (5.22 ms) and the median noisier on a busy machine.
- **`pedestrian-v1` removed.** The adaptive policy had been unqualified on every build since 0.1.0b5. Removed:
  `Solver(policy=...)`, adaptive mode, `UnacceptedResultError`, `NumericalFailureError`, preflight eligibility
  (`preview_grid(solver=...)` and `GridPreview.eligibility`), the `assessment*` and `exclusions` fields of
  `result.qualification` and of bounded records, `_qes.solver_policy_build_supported`, the native policy and
  its qualification header, and the policy tools (`validate_solver_policy.py`, `check_policy_compatibility.py`,
  `validate_solver_release.py` and the rest). `_qes.solver_policy_revision` stays as the native identity.
  Stored solver specs and dataset requests with `policy: null` still load; a stored adaptive spec raises.

- **Signed street tangent with the along-street bound in the default package; changes default results.** With
  the default `wake=2` (without `wake_blend`), `street_canyon=1` and no `canyon_end_fade`,
  `wind.Parameterizations()` now resolves `along_street_projection="signed"`, `canyon_search="street_axis_v1"` and
  `along_street_profile="mw_cap_v1"`; otherwise they resolve to `"legacy"`. Setting
  `along_street_projection="legacy", canyon_search="legacy"` restores the earlier street canyon (the profile then
  resolves to `"legacy"`). The along-street wind in a canyon follows the wind's own sense along the street, and
  where a street runs with the wind its speed is capped at the Wang / Maison profile; flags are unchanged. The
  native `ModelSettings` defaults stay legacy, and a payload without the fields reads as legacy.
  - The bound only moves a face component of the initial field toward zero, never raising or reversing it. On a
    street turned against the grid, capping the along-street part of a face's vector could raise or reverse the
    face's own component (1–4 % of capped faces at 20° and 35°, up to +2.5 m/s); the cap is now clamped so it
    cannot. The solve then redistributes the flow: more cells slow down than speed up, but cells beside capped
    streets (mostly cross streets) can get faster by 0.1–0.3 m/s, and up to about 1 m/s in a few near-calm
    cells at block corners where a capped stretch ends. The checks below ran before the clamp and the
    tall-building courtyard fix. Re-checked against the build before both fixes (CANYON_CAVITY_OPTIONS.md): on
    AIJ no gated row is harmed (largest score change 0.0008, Case D 45° and the verdicts unchanged), and
    against dtcc-sim no direction cell changes robustly (demo p90 within 0.2°).
  - AIJ (A–E at 2 m and 1 m, all 16 E directions, against the package with the gated cavity;
    CANYON_CAVITY_OPTIONS.md): no harm on any gated row, held-out A, B and C included; no speed benefit
    (Δq +0.001 at 2 m, −0.004 at 1 m, both intervals across zero). Case D at 0° improves (hits 30 → 34,
    R 0.64 → 0.69); its narrow streets slow toward the measurement (0.65 → 0.51 U_H, measured 0.32).
  - dtcc-sim direction (development cases): on the demo case the street gaps go from 56° to 26° mean direction
    error at 1.75 m, and the plane's p90 from 63/53/39° to 47/31/30° at 1.75/5/10 m; the 8 rerun cases are
    robustly better in 264 cells and worse in 1. The held-out dtcc-sim cases have not been scored for it.
  - Accepted costs: Case D at 45° loses more correlation (R 0.46 → 0.39; hits 26 → 23 at 1 m), while its narrow
    streets move toward the measurement (0.13 → 0.40 U_H, measured 0.34). Where a gap is detected as a canyon the
    canyon overwrites the gated cavity. Speeds in the demo's street gaps, already above dtcc-sim, rise by
    0.10–0.16 m/s. Run time +3–4 % on AIJ.
  - Demo city (1 m Lawson comfort, window 2025-11-01 to 2026-11-01, against the package with the gated cavity):
    4.18 % of the map changes class, 2.31 % calmer and 1.86 % windier (0.02 % by more than one class);
    unsafe cells 0.14 → 0.09 %.

- **Gated lee cavity in the default package; changes default results.** With the default `wake=2` (without
  `wake_blend`), `wind.Parameterizations()` now resolves `lee_cavity` to `"reflected_gated_v1"`; with another
  wake code or `wake_blend` it resolves to `"legacy"`, and `lee_cavity="legacy"` restores the earlier cavity.
  Behind a lee face turned more than 22.5 degrees from the wind the cavity carries the incident wind reflected in
  the face instead of the reversed wind; speed, extent and cell flags are unchanged. The native `ModelSettings`
  default stays `legacy` (the reference model), and a payload without the field reads as `legacy`.
  - Held-out dtcc-sim (five cases, two meshes each, both canyon settings; OBLIQUE_CAVITY_PLAN.md phase 3): the
    pooled cavity-point p90 direction error falls from 175 to 118 degrees and the clean-face median from 149 to
    15, robustly better in every held-out case; no case is worse overall, and the weak-obliquity and
    taller-neighbour strata are not worse.
  - AIJ (A–E at 2 m and 1 m, all 16 E directions, against the default model; phase 4): no harm on any gated row,
    held-out A, B and C included; no speed benefit, as expected of a change of direction. A, B and Case D's
    split fibre at 0 degrees are bitwise unchanged. Cost unchanged (−1 % on dtcc-sim's demo case at 1 m, within noise; AIJ wall time equal).
  - Accepted cost: AIJ Case D at 45 degrees loses correlation (R 0.57 → 0.46; hits 33 → 26 at 1 m), flagged but
    inside the margins. It is spread over four groups of probes (docs/OBLIQUE_CAVITY_D45_DIAGNOSIS.md): beside the
    100 m tower, where dtcc-sim also shows the reflection to be wrong; at the rear corners of square blocks at
    exactly 45 degrees, where the two lee faces' reflected flows meet; two clean-face probes; and the solve's
    spread beyond the cavity.
  - The gate's support on weakly oblique faces rests on the development cases: phase 3's held-out weak stratum
    (129 points) was below its declared floor and leaned toward `reflected_v1`, which stays opt-in.
  - Demo city (1 m Lawson comfort, window 2025-11-01 to 2026-11-01, against the same run with `lee_cavity="legacy"`):
    3.65 % of the map changes class by one, 2.43 % calmer and 1.22 % windier; frequent sitting 3.9 → 4.7 %; unsafe
    cells 0.15 → 0.14 %; run time unchanged. dtcc-sim demo comparison: p90 direction error 62.6 → 62.5° at 1.75 m,
    56.6 → 52.9° at 5 m, 44.3 → 39.1° at 10 m; speed MAE −0.01 m/s at each height
    (docs/OBLIQUE_CAVITY_PHASE5_RESULTS.md).

- **Tests and repository; no change to results.**
  - The embedded turbulence fixtures are regenerated and gate on the fields, not on the native identity.
  - The suite has no duplicate, vacuous or misplaced tests, and no `archive` tests; CI builds and runs the
    native tests before pytest, so the monitor parity tests run.
  - The AIJ validation campaigns (`validation/`) and the native study probes are on `develop` only.
  - The native sources include `<stdexcept>` where they throw standard exceptions, so GCC builds them again
    (Linux and the sdist build had failed since early December).
  - The demos take no command-line arguments; their settings are constants at the top of each script.
  - `dtcc-core` is resolved from its `develop` branch (locked at `797185e0`) instead of `dev/qes-updates`; the
    lock also moves Pillow from 11.3 to 13.0, which that revision requires.
- **Default model package; changes default results.** With the default `wake=2`, `wind.Parameterizations()`
  now resolves four settings to a package that selects itself from the buildings: the tall-building zone
  (`tall_buildings=1`), edge diffusion (`edge_diffusion=0.072`, `edge_diffusion_keep_far_wake=True`) and the new
  district background (`district_background=True`). With another wake code or `wake_blend` they resolve to off.
  `wind.Turbulence()` and the comfort `gust_gradient` default to `horizontal_gradient="fixed_8m"`.
  - Every prepared domain starts from the Python defaults, so `wind.run`, the `qes_wind` dataset and the
    comfort assessment use the same model. The native `ModelSettings` defaults stay the QES-Winds ones.
  - Default `wake=2` results carry wake fields (zero deficit, the zone's turbulence), so `scalar_speed()` and
    `assess_results(speed="scalar")` work on them; `to_dtcc()` exports `wake_deficit` and `wake_tke`.
  - Checked on the full AIJ campaign (92 runs, A–E at 2 m and 1 m) with the gates of `docs/validation.md`: no
    harm on any case or windy tail, held-out A, B and C included; over D and E the hit rate of the mean speed
    rises by 0.034–0.043 and of √(|U|² + 2k) by 0.076–0.079. Accepted caveats: the district background's
    roughness was chosen on Case E and no case lies inside its λf band; held-out Case A turbulence k at 2 m loses
    hit rate (0.081 → 0.043, from edge diffusion). On the demo city 19 % of the 1 m comfort map moves one class
    calmer, unsafe cells fall from 0.28 % to 0.15 %, and the wall time rises by 14–26 %.
  - `pedestrian-v1` qualifies only the earlier model, so the package makes adaptive runs
    `unqualified_model_settings` until the policy is re-qualified.
  - The tall-building zone stays out of a tower's own courtyard: its reach is measured from the outer ring
    only, and its sectors turn about the vertex mean of the outer ring instead of the building's reference
    point, which for a courtyard ring is an interior point on one side. Before, a 40 m perimeter block wrote
    the zone into its courtyard (speed change 0.5 m/s mean, k up to 0.48 m²/s²) and mirrored winds gave
    unmirrored zones. Results change only for eligible towers with a courtyard or whose vertex mean lies
    outside the footprint, which needs `Footprints()` (the dataset workflows fill courtyards). On AIJ only
    Case E changes, by less than 0.0001 on every gated score.
  - Payloads: `Parameterizations.to_dict()` writes every field, and `from_dict` reads a missing package setting
    as off (it predates the setting). `Turbulence.to_dict()` now always writes `horizontal_gradient`; a stored
    dataset request from an earlier release records the local numerics version and is refused rather than
    switched.
  - To keep the previous behaviour: `Parameterizations(tall_buildings=0, edge_diffusion=0,
    district_background=False)` and `Turbulence(horizontal_gradient="local")` (`gust_gradient="local"` for the
    comfort dataset). `validation/run_full_validation.py --reference-model` (on `develop`) runs that model.
- **Code cleanup for publication; no change to results.**
  - Python: shared validation, grid, sampling and dataset helpers replace duplicated code; result assembly
    moved from `wind.py` to `_assembly.py`; research-only solve path isolated in `_research.py`;
    `check_geometry` added to `wind.__all__`; public modules declare `__all__`.
  - Native: unreachable inherited QES-Turb paths removed (stress divergence, which was computed on every
    turbulence run and never read; log-law walls; custom sigma constants; background and non-local
    mixing), with unused declarations, impossible cell-flag checks and commented-out code. Details in
    `src/qes_core/PROVENANCE.md`.
  - Checked: `tools/compare_native_builds.py` is bitwise identical on all 509 cases (OpenMP teams 1/2/4/8
    and serial) apart from the native identity; the audited-physics fixtures are bitwise unchanged; the 24
    frozen S7 policy workers give the same fields and decisions as before the cleanup.
- **Repository layout.** `main` holds the package, its tests, the demos and the tools that build, test and
  release it. The experiments, study tools and their tests, the AIJ and OpenFOAM validation campaigns and the
  qualification evidence (`docs/data`) moved to the `develop` branch; links to them are plain text here.
- **`tall_buildings=1` with the code-2 wake.** The tall-building zone (Reiter 2010 speed ratios, mean share 0.8, the
  rest as turbulence) now also runs with `wake=2`, without the `wake=3` shelter rule. Code-2 cavity cells are left
  alone, and the result carries zero-deficit wake fields with the zone's turbulence so `scalar_speed()` works.
  `wake=2` without the option is bitwise unchanged. On AIJ Case D it closes the near-tower deficit at oblique winds
  (bias −0.15 → −0.04 at 22.5°, −0.20 → −0.08 at 45°) and lifts D's hit rate 0.24 → 0.29 and R 0.43 → 0.52; it
  overshoots at 0° and in Case E after construction, where the field is already too fast, and fails those
  predeclared criteria (`docs/tall-buildings.md`). Experimental and opt-in. The native identity changes.
- **`Parameterizations(lee_cavity="reflected_v1")`** (opt-in; the gated form is now in the default package,
  see above). The lee cavity of each face carries the incident wind reflected in that face, -(U.n) n + (U.t) t,
  instead of the reversed wind -U: the flow still returns toward the face but keeps the incident wind's
  along-face component, as in the oblique-wind cavity of Snyder (2005). Speed, extent, vertical velocity and
  cell flags are unchanged, and a face normal to the wind (within 0.01 degrees) keeps the legacy value exactly.
  It requires `wake=2` without `wake_blend` and makes an adaptive run `unqualified_model_settings`. With
  `lee_cavity="legacy"` the 509-case native comparison matrix is bitwise identical on the serial and OpenMP
  backends. Opt-in until it has been scored against dtcc-sim and AIJ (OBLIQUE_CAVITY_PLAN.md).
  `lee_cavity="reflected_gated_v1"` applies the reflection only to lee faces turned more than 22.5 degrees
  (plus 0.01) from the wind and keeps the legacy cavity on the rest: at weakly oblique faces the
  dtcc-sim development cases do not show the reflected flow. A face at exactly 22.5 degrees, as a
  grid-aligned face meets one of the 16 directions, keeps the legacy cavity. `legacy` and `reflected_v1` are
  bitwise unchanged by it.
- **Experimental street-canyon selections `canyon_search` and `along_street_profile`** (both default `"legacy"`;
  no change to default results). `canyon_search="street_axis_v1"` searches for the facing wall along each
  face's own outward normal instead of along the wind, from every face at most 90 degrees from the wind, as far
  as the wake length for wind normal to that face: streets oblique or parallel to the wind get the canyon model,
  where the legacy search found none. Faces normal to the wind keep the legacy search exactly. It implies the
  signed along-street tangent. `along_street_profile="mw_v1"` writes the along-street speed with the profile of
  Wang (2012) as parameterized by Maison et al. (2022a), with the published constants and the street's
  geometric height and width: it slows the flow in streets within 45 degrees of the wind and is the log profile
  otherwise. Same restrictions as below, plus flat ground; they make an adaptive run
  `unqualified_model_settings`. The AIJ gate failed (harm on held-out Case C; docs/SKEWED_VORTEX_PHASE5_RESULTS.md),
  so they stay opt-in. `along_street_profile="mw_cap_v1"` (requires `canyon_search="street_axis_v1"`) keeps the
  default canyon stage and then uses the street-axis search only to cap the along-street part of the existing
  field at that profile, on faces the default canyons did not write: it never raises a face's speed and writes
  no vertical velocity or cell flag. It failed the AIJ gate as declared, and also fails the 2 m benefit under
  the per-direction bias gate (docs/SKEWED_VORTEX_PHASE5B_RESULTS.md); it stays opt-in pending a held-out set.
- **Experimental street-canyon selections `canyon_vortex` and `along_street_projection`** (both default
  `"legacy"`; no change to default results). `along_street_projection="signed"` writes the along-street wind
  as f (U.t) t; QES's `abs()` made it always point against the wind's along-street component.
  `canyon_vortex="closed_loop_v1"` replaces the cross-street vortex by a closed, divergence-free circulation
  added after every other building model (stream function amplitude 0.25, profile eta(1 - eta^2), the 1x
  slope limit); `result.metadata["canyon_circulation"]` reports its loops and its local conservation check.
  Both are rejected with `canyon_end_fade`, `wake=3` and `wake_blend`, and they make an adaptive run
  `unqualified_model_settings`. The integrated build reproduces the prototype bit for bit on the idealized
  street, the demo and the phase 0 reference cases. The AIJ gate found no harm and no benefit
  (docs/SKEWED_VORTEX_PHASE3_RESULTS.md), so they stay opt-in; `closed_loop_v1` is meant to be used only
  with `signed`.
- **Experimental `Parameterizations(canyon_end_fade=True)`.** The street-canyon zone is faded towards the field it
  replaced where it ends in open air, with the canyon vortex's own profile over half the canyon width, instead of
  stepping from roof-level vortex speed straight back to the neighbouring wake. Opt-in; the default is bitwise
  unchanged and `True` is outside `pedestrian-v1`. On the demo city it removes 84–93 % of the canyon-made open-ground
  steps, and with edge diffusion (0.072, `keep_far_wake`) 85 % / 57 % of all open-ground steps at 247.5° / 270°.
  On the AIJ cases it misses the Case D development criteria by one or two observations; E is unchanged within
  0.01 (`docs/edge-diffusion.md`). The native identity changes.
- **Experimental `Parameterizations(edge_diffusion=...)`.** Spreads the edges of every empirical zone like a
  shear layer: the change the zones made to each layer is convolved with a Gaussian of width rate × the age of the
  youngest shear layer (distance from the nearest building along the wind, or across it at twice the rate, at most
  150 m), with no flux through buildings. `edge_diffusion_floor` sets a minimum width in cells. Opt-in; the default
  0 is bitwise unchanged and a non-zero value is outside `pedestrian-v1`. At the primary 0.072 it removes 63 % and
  32 % of the open-ground steps at 247.5° and 270° on the demo city and makes the far-wake edge gradient
  grid-independent (1 m / 2 m ratio 1.71 → 1.07), but raises the far-wake centreline by up to 0.037 U and costs
  +25 % on a 1 m comfort assessment. `edge_diffusion_keep_far_wake=True` leaves the
  code-2 far wake's own lateral profile alone and keeps the centreline within 0.001 U. On the AIJ cases both settings
  pass the held-out and development headline criteria with small gains and fail the strict windy-tail criterion by
  one observation in Case D. It misses its predeclared step-count and cost gates (`docs/edge-diffusion.md`). The
  native identity changes.
- **`fixed_8m` gusts no longer grow along stair-step walls.** Where a wall blocks the centred 8 m span, the
  derivative is now taken one-sided into the open air over the clear run (8 m at most, 4 m at least), instead of a
  one-cell difference. On walls at an angle to the grid, the old one-cell strain grew as the grid was refined: the
  wall-row σ_u rose from 1.17 to 2.63 m/s between 2 m and 0.5 m cells, against about 0.9 m/s beside a grid-aligned
  wall. It is now 0.7–0.8 m/s for both, at every resolution. On the demo city, walking-or-worse falls from 9.1 % to
  0.9 % at 1 m and the 1 m vs 2 m gap from 5.1 to 0.7 points. Mean wind and `horizontal_gradient="local"` results
  are bitwise unchanged. The `fixed_8m` numerics version is now `…-horizontal-span-8m-v2`, so cached results are not
  reused. Near-wall gust magnitudes remain unvalidated (`WAKE_EDGE_FIX_INVESTIGATION.md`). The native identity
  changes; `pedestrian-v1` stays unqualified.
- **Comfort screening uses parallel direction workers on large grids.** The worker memory budget was a
  fixed 1.5 GiB, so grids above ~20 M cells always ran one worker. It now scales with the machine: a quarter
  of physical memory, at most half of the memory available now (when known), never below 1.5 GiB. On the
  34 M-cell demo grid on a 48 GB Mac this picks three or four workers: 108 s → 66 s end to end, 8.2 GB peak,
  results bitwise identical to one worker. `DTCC_QES_COMFORT_WORKERS` and `DTCC_QES_COMFORT_THREADS` still
  override the plan.
- **`Solver(method="mgcg")` reports what it measured** (opt-in solver; SOR results unchanged).
  - **What was wrong.** Three outcomes claimed more than the solver had shown:
    - multiplier-rule solves could report converged with the change above `tolerance`: float32 at 2e-7
      stopped at 1.06e-5;
    - divergence-free inflow reported the requested rule's success after "1 iteration";
    - a non-finite CG inner product counted as a converged precision floor.
  - **What changes.** Every rule now stops at one measured arithmetic floor: CG residual ≤ 8·ε·‖b‖, reported as
    `precision_floor` with `floor_trigger="residual"`. Zero RHS reports `exact_solution` after 0 iterations.
    Breakdown raises.
  - **Converged.** `"multiplier_change"` and `"fixed"` count as converged only when the change is within
    `tolerance`, as with SOR, so `fixed` with 5 iterations is no longer "converged". `"fixed"` ends at the
    floor instead of adding rounding noise.
  - **Record.** `stop_estimate` is recorded for every rule, with the last face step and floor.
  - **Smoothers.** The parallel coarse smoother and the explicit-operator fine smoother no longer read a
    same-colour neighbour across a row or plane end. That load was a data race, though with a zero
    coefficient, so results did not change.
  - **Checked.**
    - 47 MGCG cases: every field is bitwise unchanged after the smoother fix, and every `velocity_estimate`
      stop is bitwise unchanged after the outcome fix. Velocity solves that end at the floor take one more
      iteration (bigA/bigB at 1e-6: 22 → 23 and 23 → 24).
    - Floor stops are closer to the float64 SOR reference: 9.8e-7 → 7.3e-7 m/s RMS.
    - New contract tests (`tests/test_mgcg.py`) and a native check (`check_mgcg`, which compares compact and
      explicit storage).
- **Dataset turbulence requests** accept `mixing_length_bound` and `inflow_tke`, so every `Turbulence` spec
  round-trips through `datasets.qes_wind`.

- **Experimental code-2 wake edges.** `Parameterizations(wake_blend=c)` applies a
  Gaussian lateral spread and smooth downstream transitions. The primary setting
  of 0.072 missed the city comfort and AIJ accuracy gates. Use the default of
  zero for comfort maps. See the validation results (`WAKE_EDGE_BLEND_RESULTS.md`).

- **Consistent turbulence energy cap.**
  - When raw TKE exceeds `20 u*²`, eddy viscosity is now scaled by the same factor as TKE before the
    stress tensor is built. The energy limiter therefore no longer creates negative covariance
    eigenvalues.
  - Raw invalid tensors stay visible and masked. The limiter is not a general covariance repair.
  - Unchanged: mean wind, solver stopping, the internal capped TKE, dissipation, the mixing length and
    the computed support.
  - The turbulence identity is now `dtcc-qes-turbulence-v4`. Dataset requests with an older identity are
    rejected.
  - The trace keeps the uncapped viscosity for its diagnostic reconstruction.
  - Production fixtures were audited independently against the previous arrays.
  - Evidence: `docs/data/covariance-cap/` and `docs/data/covariance-mixing-release/`.
- **Geometry mixing length without a wind solve:** `PreparedWindModel.mixing_length(method=...)` returns
  a `MixingLengthField`.
  - It covers every physical fluid cell, including the lateral strips and the highest layer.
  - It works without a wind or turbulence solve and supports both the `height` and `wall_distance`
    methods.
  - It is lazy and caches the most recent method. The returned arrays are owned copies.
  - Existing turbulence masks and closure values are unchanged.
  - Evidence: `docs/data/mixing-length/`.
- **Inflow-consistent turbulence** (experimental, opt-in; TRANSPORT_FIELD_PLAN.md P1b).
  - `Turbulence(mixing_length_bound=λ)` bounds QES-Turb's mixing length as κd/(1 + κd/λ) (Blackadar).
  - `Turbulence(inflow_tke=k or (heights, values))` floors k so that ½ tr(stress) is at least the inflow
    k at that height. ν_T follows the model's k–ν_T relation, and the energy cap still applies.
  - Both options are off by default. Default wind and turbulence outputs are bitwise unchanged.
  - The turbulence metadata gains `inflow_consistency`, with the options and the number of floored
    cells.
  - When the options are unset, the metadata also carries two `caveats`: default approach-flow k is too
    low near the ground and unbounded aloft.
  - Evidence and AIJ results: `docs/data/inflow-turbulence/`.
- **`comfort.LAWSON_2019`** is an alias of `comfort.CITY_OF_LONDON`. The wind comfort Dataset accepts
  `criterion="lawson_2019"`.
- **Packaging.**
  - New optional dependency group `momentum` (`pyamg`), for the research momentum prototype.
  - The sdist no longer includes `validation/specifications/`, and it excludes `experiments/`.
  - These superseded one-off tools were removed, with their tests:
    - `check_canyon_archive.py`, `check_physics_archive.py`, `qualify_canyon.py`;
    - `replay_precision_stagnation.py`, `run_canyon_integration.py`, `verify_covariance_v2.py`.

    Their evidence stays in `docs/data/`.
- **Development and validation** (not part of the installed package):
  - **New tools:**
    - `tools/experiment_tools/` holds reusable utilities for evidence, experiment supervision, paired
      scoring and field diagnostics, with tests in `tests/experiment_tools/`;
    - `tools/check_covariance_cap_parity.py`, `qualify_covariance_cap.py` and `qualify_mixing_length.py`.
  - **AIJ validation:**
    - `run_full_validation.py` now reports the score table in development (D, E) and held-out (A, B, C)
      blocks, with R, slope, bias and reference models;
    - it adds the thermistor operator H(|U|) and an upwind-fetch stratum;
    - it reports QES-Turb's approach k against the inflow table at 2–40 m;
    - `--turbulence-inflow` runs the P1b variant.
  - **OpenFOAM reference cases:** `openfoam/01`–`05` (AIJ Case A and an empty domain), with analysis in
    `openfoam/analysis/`. Findings are in `OPENFOAM_RESULTS_PLAN.md`.
  - **Plans:**
    - `TRANSPORT_FIELD_PLAN.md` is the single plan for transported turbulence and the coarse momentum
      correction.
    - `WAKE3_COMFORT_DEFAULT_PLAN.md` records E1. `wake=3`, with or without `tall_buildings`, still
      fails the C4 safety gate on this build, so `wake=2` stays the default.
  - Recorded study write-ups moved from `validation/` to the Git-ignored `experiments/validation/docs/`.

## 0.1.0b7 (2026-11-16)

Native identity `df09ee9d8b82471171868fe441bc082c3a17094ce6e03f84295909e51bba329b`
(AppleClang 17 Release, default arithmetic). Default results change only for
velocity solves that previously ran to their sweep cap, and by at most 1.3e-4
of the reference speed in the validation. `pedestrian-v1` remains unqualified,
as in 0.1.0b5 and 0.1.0b6; the difference from the last qualified build
predates this release.

- **Stop-rule stall:** float32 velocity solves could run to the 20,000-sweep cap
  when rounding kept the block change just above the floor. This happened with
  the default settings on the wind-comfort demo city at 1 m and with `wake=3` on
  AIJ Case C at 1 m. Such solves now stop after about 1,000-2,000 sweeps. Keep the
  previous behaviour with `Solver(stop="fixed")` and an explicit `max_iterations`.
- **Wind comfort Dataset:** `max_cells` defaults to 50 million cells instead of
  200 million, the limit the demo already used; larger areas need an explicit
  `max_cells`; pass `max_cells=200_000_000` for the previous limit. The
  documentation now states what the code does when a direction does not
  converge: it warns, keeps the available field and sets
  `health.solver_converged` to false.
- **The new stop condition:** velocity solves stop at the arithmetic floor
  after eight checks without a new minimum change, provided all eight changes
  remain within twice the floor.
  This avoids float32 iteration-limit stalls. Results retain the raw estimate
  and report `precision_floor` with `floor_trigger="stagnation"`. Fixed work
  and adaptive numerical decisions are unchanged. Validation and qualification
  status: precision stagnation.

## 0.1.0b6 (2026-11-16)

- **Historical wind comfort Dataset:** importing `dtcc_qes` registers
  `datasets.qes_wind_comfort`. It uses the installed Core `weather_history`
  dataset for paired wind speed/direction, defaults to twelve calendar months
  ending at the first of the previous month (exclusive), and supports NEN 8100
  and seasonal City of London GEM screening. It prepares geometry once, samples
  all 16 directions at the criterion height, and returns comfort/safety maps,
  coverage, wind rose and provenance. See [policies](docs/wind-comfort-dataset.md)
  and [example](demo/wind_comfort_dataset.py). `max_cells` defaults to 200 million
  for the full buffered domain; the demo sets 50 million. Existing wind defaults are unchanged.

Native identity `e130c2fbf47179923862c037a9a370ec17b91788a01f6719cd282506ba43471a`
(AppleClang 17 Release, default arithmetic); the build is not qualified for `pedestrian-v1`, as 0.1.0b5.

No default result changes: every default run of the validation cases is bit-identical to 0.1.0b5. Two experimental, opt-in settings of `wind.Parameterizations` are added; both are outside `pedestrian-v1`. Measurements: diagnostics (`ACCURACY_DIAGNOSTICS.md`) and results (`ACCURACY_RESULTS.md`).

- **`angle_fade` (degrees, default 0):** the sidewall zone and the upwind cavity fade with angle instead of switching on at 10° from alignment. With `2.5` the largest step of the 2 m field between wind directions one degree apart falls from 0.032 to 0.015 in K (one building, `wake=3`); the AIJ scores do not move. Cell flags keep the switch. See [the angle fade](docs/angle-fade.md).
- **`tall_buildings` (0 or 1, default 0; needs `wake=3`):** far-wake deficits combine by the root sum of squares, and a building much taller than its neighbours gets a zone of faster air near the ground, from the speed ratios of Reiter (2010); part of the rise is carried as turbulence in `result.wake.tke`. In AIJ Case E the change within 30 m of the new 60 m tower goes from +0.024 to +0.227 (measured +0.262) and the error before construction from +0.176 to +0.093; in Case D the bias goes from −0.120 to −0.033. **It is a scalar-speed model:** at the Case D points where the flow direction is measured, sign errors rise from 5 to 10 of 29. It has no independent test yet. See [tall buildings](docs/tall-buildings.md) for the eight documented limits.
- **Scoring protocol** in `experiments/accuracy/`: paired bootstrap intervals over probe and direction groups, shrinkage comparators, the tower table, the 1° direction sweep.
- **Version string:** `dtcc_qes.__version__` now follows `pyproject.toml` (it still said 0.1.0b4 in 0.1.0b5), with a test.
- **Known at release, fixed in 0.1.0b7:** with `wake=3` on AIJ Case C at 1 m the velocity stop rule did not trigger and the run went to the sweep cap; the fields were converged.

## 0.1.0b5 (2026-11-14)

Native identity `b69e655c0ca10190b72b95c2c08c3296e0267c3312b1301a83f9dd0268222761`
(AppleClang 17 Release, default arithmetic). The six corrections replace the
old behaviour without switches. See measurements and per-fix comparisons (`PHYSICS_BUG_FIX_RESULTS.md`).

- **Upwind cavity angles:** wrap face normals correctly and cover the missing
  angle sector. Rotated-building and opposite-wind tests check initial and solved fields.
- **Low obstacles in exposed wakes:** stop a wake only at an actual blocking
  solid at the reference height. A low kiosk no longer truncates a tower wake;
  tall-obstacle and touching-building controls preserve blocking.
- **Incident wind:** capture every building's roof wind before writing cavities.
  Wake, canyon, sidewall and rooftop frames use this incident direction; local
  stage strengths remain local. Order, calm-flow and turning-profile tests pass.
  Both proposed direction variants were benchmarked; the specified tie-break selected V1.
- **Split façades:** simplify parameterization rings within half the smaller
  horizontal cell size while preserving original solid masks and topology.
  Kinked façades, courtyard/slot, unequal-spacing and tolerance-sensitivity tests pass.
- **Stress bound:** scale the complete tensor when its spectral radius exceeds
  `20 u*²`, bounding variance in every direction while retaining tensor shape.
  The earlier energy cap remains. Cap flags record actual limiter activity;
  this does not repair indefinite tensors. Full-tensor and export/probe tests pass.
- **Ground gradients:** use shifted-log derivatives in the first two ground
  layers with profile roughness and a solid-aware fallback. Roofs are unchanged.
  Manufactured uniform/stretched-grid profiles pass; mixing length remains κd.

Turbulence metadata now identifies `dtcc-qes-turbulence-v3`, so dataset requests
for earlier numerics cannot silently reuse the corrected model.

The native identity is intentionally **unqualified** for the experimental
`pedestrian-v1` policy. Adaptive runs report `unqualified_build`; ordinary
`Solver()` runs remain available. Qualification evidence is unchanged.

## 0.1.0b4 (2026-11-13)

Native identity `31f6d956fecfa24654a34b7ed43941c38876f38b26d0800ca5868e7b54396f87`.

### Fixed

- **Building reference point for concave footprints.** The reference point samples the incident wind and anchors the wind-aligned frame of the wake and canyon parameterizations. For L- and U-shaped buildings and blocks with courtyards, it now stays inside the footprint. The vertex mean is kept when it lies inside, which covers every convex footprint, so results change only for buildings whose vertex mean fell outside.
  - **Checked** (FOOTPRINT_REFERENCE_POINT.md):
    - AIJ Cases A, B and D are bitwise identical.
    - In Case E, pooled scores change by at most 0.0031, and 0.35 % of probe-directions change by more than 0.05 in K.
    - The `wake=3` gates still pass.

### Added

- **`comfort.SCREENING_PEAK_FACTOR = 3.0`.** One documented peak factor for gust screening, used by the comfort example and the documentation. It is a pragmatic assumption with no QES calibration or validated averaging time. `gust_equivalent_mean` and `assess_results` still take an explicit `peak_factor`. See [docs/wind-comfort.md](docs/wind-comfort.md).

### Packaging

- **sdist size.** The sdist no longer contains the qualification evidence (`docs/data`, 1.8 GB): 21.6 MB instead of 1.4 GB. The evidence stays in the repository. `tools/check_artifacts.py` audits it on the checkout.
- **Tests without the evidence.** Tests of archived evidence skip when `docs/data` is absent, as in an unpacked sdist.

## 0.1.0b3 (2026-11-13)

Native identity `bf48ef3f660d09c3c57a8198ceeac13e4ce9511383a119ea2a17714c5de22ab7`.

### Added (experimental, opt-in)

- **Spreading far wake: `Parameterizations(wake=3)`.** A far wake with a continuous edge and a wake turbulence term. It brings `result.wake` (`WakeFields`), `result.scalar_speed()` and `metadata["wake"]`; see [docs/spreading-wake.md](docs/spreading-wake.md).
  - Adaptive `pedestrian-v1` runs with it are `unqualified_model_settings`.
  - The default stays `wake=2`.
- **Scalar speed in comfort.** `comfort.assess_results(..., speed="scalar")` assesses comfort on that scalar speed. It is not combined with GEM.

### Changed

- **Exposed-face wake cavities.** With exposed faces, the wake cavity now fits the gap (`canyon_factor`) for every wake code, including the default `wake=2`. Results change in exposed slab gaps and courtyards.
  - **Checked:** on AIJ Case E, 1.6 % of probe-directions change by more than 0.01 in K and pooled K scores by at most 0.001 (experiments/validation/docs/WAKE_UPDATE_V2_RESULTS.md).

## 0.1.0b2 (2026-11-13)

Native identity `1319a43d89ce2abf951c3eae48d8047457049e31c28a9938e10b4722fbcf4bf6`.

### Changed: the default solver

`Solver()` for legacy and bounded solves now stops when the estimated remaining face-velocity error is at most 1e-3 of the reference speed:

| Setting | New default | Former default |
|---|---|---|
| `stop` | `"velocity"` | `"multiplier_change"` |
| `velocity_tolerance` | 1e-3 | |
| `relaxation` | `"grid"` (2 − 16/N, clipped to [1.78, 1.98]) | 1.78 |
| `max_iterations` | 20,000 | 1,000 |

- **Former behaviour:** `Solver(stop="multiplier_change")` reproduces the former default exactly.
- **Stored specs:** solver specs without a `stop` key keep the multiplier rule.
- **Adaptive:** `pedestrian-v1` solves are unchanged.
- **Speed and accuracy:** on AIJ Cases D and E, 150–250 sweeps at 2 m and 325–475 at 1 m, against 1,000. Every probe is within 1.9e-4 in K of a float64 reference. At 1 m the former default left p95 errors of 0.006–0.013.
- **Scores:** AIJ pooled scores (Cases A, B, D, E at 2 m) change by at most 0.0053.
- **User-facing gain:** a 16-direction Case E comfort series takes 10.1 s instead of 19.4 s.
- **Differences to expect:**
  - The maximum divergence at the stop is higher than after 1,000 multiplier sweeps: the rule bounds the velocity error, not divergence.
  - A field with no buildings needs 125 sweeps instead of one.
  - A calm condition ends on the multiplier rule and records `result.solver["calm_stop"]`.

See SOLVER_STOP_RULE.md and [docs/solver-control.md](docs/solver-control.md).

### Added

- **`Solver(stop=...)` options:** `"velocity"`, `"multiplier_change"` and `"fixed"` (exactly `max_iterations` sweeps, with the estimate recorded), and `velocity_tolerance`.
- **`Solver(relaxation=...)`:** a number, None (1.78) or `"grid"`. The factor used is in `result.solver["relaxation"]` and the method label.
- **`result.solver["stop_estimate"]`:** the history of the velocity estimate.

## Known limitations

- **Stop rule:** validated on AIJ grids down to 1 m; 0.5 m was not studied.
- **Platforms:** verified on macOS arm64 with Python 3.14 only.
- **dtcc-core:** resolved from the git branch `dev/qes-updates` for development; the package metadata does not pin it.
- **`wake=3`:** opt-in, and outside the `pedestrian-v1` qualification. Switching the default wake or the comfort speed awaits a policy study (WAKE3_COMFORT_DEFAULT_PLAN.md).
