# Validation

What has been checked, and where the evidence is kept. None of it qualifies
pedestrian comfort or gusts for planning decisions: QES is a fast diagnostic
model, and its turbulence output is algebraic screening.

## Numerical checks shipped with the package

- **Native tests** (`tests/native`, built with `-DDTCC_QES_BUILD_TESTS=ON`):
  embedding safety, solver phases and stop rules, monitoring, turbulence,
  wake models, footprints and contacts, symmetry, and the serial and OpenMP
  solvers.
- **Python tests** (`pytest`): the public API, sampling, profiles, footprint
  cleaning, datasets and comfort. The audited-physics fixtures in
  `tests/fixtures/reference` pin the embedded solver's fields for a build with
  the recorded toolchain.
- **Bitwise comparison of native changes**: `tools/compare_native_builds.py`
  runs a fixed matrix of 509 cases against a baseline revision on both backends
  ([requalification](solver-control-requalification.md)).

## AIJ wind-tunnel benchmarks

The campaign code is in `validation/` on the `develop` branch. From the root of a `develop` checkout, run
`uv run --group validate python validation/run_full_validation.py --fast` to compare cases A–E with the
tunnel measurements at 2 m grid spacing; `validation/README.md` there describes the full matrix and report
files.

### Acceptance gates for model changes

A change to the model is compared with a control on the same probes (`validation/aij/gates.py` on `develop`):

- each change in hit rate q, correlation R and |bias|, and in the windiest 10 % of the measurements the
  underprediction and the share more than 20 % too slow, gets a 95 % interval from a paired bootstrap over
  probes;
- **harm** is a change whose interval excludes zero in the harmful direction and which exceeds a
  practical margin (q or R 0.03, |bias| 0.02, tail underprediction 0.03, slow share 0.05); a score whose
  interval is wider than its margin is reported, not gated;
- thermistor rows are judged as a thermistor reads them, √(|U|² + floor), with the mean speed reported;
- **operator check** (declared 2026-12-19): the floor is a mean over 33 points and, at sheltered probes, turns
  near-zero mean speeds into hits. Every thermistor verdict (harm per score, and the benefit) is also taken on
  √(|U|² + 2k) with the model's own k. Where the two disagree the verdict is *operator-dependent*: the floor
  verdict stays the gated one, and the decision is referred with both views (`gates.operator_check`);
- **bias per direction** (declared 2026-12-20): |bias| is the mean over directions of |mean bias| in each
  direction, so an over-prediction in one direction cannot hide an under-prediction in another. The pooled
  |mean bias| is kept as a second view; where the two disagree on a harm or on the benefit the verdict is
  *bias-view-dependent* and referred with both views (`gates.bias_view_check`). Earlier verdicts stand;
- the held-out cases A, B and C must show no harm; the development cases D and E must show no harm and,
  for a new default, a mean gain in q over D and both states of E whose interval lies above zero.

FAC2, FB and slope are reported but not gated. The margins are about the size that changes a comfort
class; the sampling noise of the AIJ rows is larger than the 0.01 per-row tolerances used before.

### Default model package

`wind.Parameterizations()` and `wind.Turbulence()` default to a package that was judged by these gates on
the full AIJ campaign (92 runs: A–E at 2 m and 1 m, all 16 Case E directions) against the model of earlier
releases:

| Part | Setting | Selects itself by |
|---|---|---|
| [Tall-building zone](tall-buildings.md) | `tall_buildings=1` | buildings much taller than their neighbours |
| [Edge diffusion](edge-diffusion.md) | `edge_diffusion=0.072`, `edge_diffusion_keep_far_wake=True` | the zone edges of every building |
| [District background](district-background.md) | `district_background=True` | frontal area index above 0.2 |
| Gated lee cavity (`OBLIQUE_CAVITY_PLAN.md`) | `lee_cavity="reflected_gated_v1"` | lee faces turned more than 22.5° from the wind |
| Signed street tangent with the along-street bound (`CANYON_CAVITY_OPTIONS.md`, option 5) | `along_street_projection="signed"`, `canyon_search="street_axis_v1"`, `along_street_profile="mw_cap_v1"` | street canyons the canyon searches find (needs `street_canyon=1`, no `canyon_end_fade`) |
| 8 m turbulence gradient | `Turbulence(horizontal_gradient="fixed_8m")` | walls within the 8 m span |

The parameterization settings resolve to the package with `wake=2` (the default) and to off with any other
wake code or with `wake_blend`: the package was validated with the code-2 wake only. Setting
`tall_buildings=0, edge_diffusion=0, district_background=False, lee_cavity="legacy",
along_street_projection="legacy", canyon_search="legacy", along_street_profile="legacy"` and
`horizontal_gradient="local"` gives the model of earlier releases.

The gated lee cavity joined the package later (2026-12-22) under a separate rule: it changes the cavity's
direction, not its speed, so it needed a robust direction benefit on held-out dtcc-sim cases and no harm on
AIJ, but no AIJ speed benefit. Against the package before it:

- **dtcc-sim, held out** (five cases, two meshes each): pooled cavity-point p90 direction error 175° → 118°,
  clean-face median 149° → 15°, robustly better in every case; no case worse overall or in the weakly oblique
  and taller-neighbour strata.
- **AIJ** (A–E at 2 m and 1 m, all 16 E directions): no harm on any gated row, held-out A, B and C included;
  no benefit. A, B and the Case D split fibre at 0° are bitwise unchanged; cost is unchanged.
- **Accepted cost: Case D at 45°.** R falls from 0.57 to 0.46 (flagged, inside the margins). The loss is
  spread over four groups of probes: beside the 100 m tower (where dtcc-sim also shows the reflection to be
  wrong), the rear corners of square blocks at exactly 45° (where the two lee faces' reflected flows meet),
  two clean-face probes, and the solve's spread beyond the cavity
  (`docs/OBLIQUE_CAVITY_D45_DIAGNOSIS.md`).
- Results: `docs/OBLIQUE_CAVITY_PHASE3_RESULTS.md`, `docs/OBLIQUE_CAVITY_PHASE4_RESULTS.md`. `run_full_validation.py` runs the package by default; `--reference-model` runs
the earlier model.

The signed street tangent with the along-street bound joined the package the same day, accepted on the same
terms as the gated cavity: no AIJ harm, no AIJ speed benefit, and a large direction gain against
dtcc-sim. Against the package with the gated cavity:

- **AIJ** (A–E at 2 m and 1 m, all 16 E directions; the combo campaign): no harm at either spacing; A and B
  unchanged. Development benefit Δq +0.001 [−0.010, +0.012] at 2 m and −0.004 [−0.015, +0.007] at 1 m, so no
  benefit. Case D at 0° improves (hits 30 → 34, R 0.64 → 0.69) and its narrow streets slow toward the
  measurement (0.65 → 0.51 U_H, measured 0.32). Held-out C-2H |bias| improves per direction (−0.030); on the
  pooled view it is +0.038, a cancellation artefact between angles, referred.
- **dtcc-sim, direction** (development cases): on the 8 rerun cases the signed tangent is robustly better in 264
  cells and worse in 1; on the demo case the southeast street gaps go from 56° to 26° mean direction error at
  1.75 m (opposing flow, more than 90°, from 50 % to 8 % of cells at 10 m), and the p90 over the plane from
  63/53/39° to 47/31/30° at 1.75/5/10 m. The held-out dtcc-sim cases have not been scored for it.
- **Accepted costs.** Case D at 45° loses more correlation: R 0.46 → 0.39 (0.57 before the gated cavity), hits
  28 → 25 at 2 m and 26 → 23 at 1 m, while its narrow streets move toward the measurement (0.13 → 0.40 U_H,
  measured 0.34). Where a gap is detected as a canyon the canyon overwrites the gated cavity, which on the
  demo case gives back the cavity's gain in one gap (10 m: 33° → 40°). Speeds in the demo's street gaps,
  already above dtcc-sim, rise by 0.10–0.16 m/s. Run time +3–4 %.
- Results: `CANYON_CAVITY_OPTIONS.md` (campaign declaration and results), `docs/SKEWED_VORTEX_PHASE5C_RESULTS.md`.
- **Re-checked after two native fixes** (the bound can no longer raise or reverse a face component on a street
  turned against the grid; the tall-building zone stays out of a tower's own courtyard; `CHANGELOG.md`,
  Unreleased). The verdicts above are unchanged: against the build before the fixes no AIJ row is harmed (largest
  gated score change 0.0008; A, B and Case D's numbers above unchanged), and against dtcc-sim no direction cell
  changes robustly (demo p90 47.0 → 47.2°, 30.8 → 30.8°, 29.9 → 29.9° at 1.75 / 5 / 10 m).

Results (thermistor rows through √(|U|² + floor); turbulence rows √(|U|² + 2k)):

- **No harm** on any row or windy tail at either spacing, held-out A, B and C included.
- **Benefit**: over D and both states of E, the mean hit rate of the mean speed rises by 0.043 at 1 m and
  0.034 at 2 m, and of √(|U|² + 2k) by 0.076 and 0.079; |bias| falls by 0.035 and 0.072.
- Case D, the starting point (too slow near the tower at oblique winds): R +0.10 to +0.13, and the windiest
  10 % are 0.13–0.15 less underpredicted. Case E before construction: hit rate +0.05 to +0.08. Held-out C:
  hit rate of √(|U|² + 2k) +0.03 to +0.07, R +0.05 to +0.25.
- Cases A–D are identical with and without the district background: it switches itself off below the band.
- Cost on the demo city (16 directions): wall time +26 % at 1 m (53.5 → 67.5 s) and +14 % at 2 m.

**Accepted caveats.**

1. **The district background is fitted on Case E only.** Its roughness (0.05 H) was chosen on Case E, which
   carries most of the package's benefit, and no validation case lies inside the λf band 0.2–0.3 where the
   weight rises (D: 0.13–0.18, E: 0.30–0.36, C below 0.05). In a city whose districts fall in that band the
   slowdown is untested; on the demo city it moves 19 % of the 1 m comfort map one class calmer
   (standing 41 % → 23 %).
2. **Case A turbulence k at 2 m.** The hit rate of k on held-out Case A falls from 0.081 to 0.043 (15 → 8 of
   186 probes; interval −0.075 to −0.005, wider than the margin, so not gated). It comes from edge diffusion.
   The model has no skill on this row with or without the package (k far too high everywhere: slope 0.04,
   FB −1.24). At 1 m the change is −0.005.

The decision record with every arm and interval is `CASE_D_PLAN.md`, sections 12–13 (on `develop`).

## Qualification and validation records

These are kept on the `develop` branch, with the study tools that produced them:

- **Solver control and the `pedestrian-v1` policy** (stages S0–S9): stop rules,
  relaxation, monitoring and adaptive acceptance on urban benchmarks. The policy
  was qualified at stage S7; the physics corrections of 0.1.0b5 left it
  unqualified for later builds (see the [changelog](../CHANGELOG.md)).
- **Grid studies**: vertical grids, precision, horizontal sensitivity, joint grid
  verification, near-wall sampling and a finest-grid reference.
- **Turbulence**: the audited QES-Turb corrections and their benchmark against
  upstream QES.
- **Wind-tunnel and CFD comparisons**: the AIJ benchmark cases A–E and OpenFOAM
  reference runs of Case A, used for the wake, tall-building and inflow-turbulence
  options. Reference data from AIJ need their own redistribution review.

The raw evidence (about 1.7 GB in `docs/data` on `develop`) is not distributed
with the package.
