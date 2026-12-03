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

From the repository root, run `uv run --group validate python validation/run_full_validation.py --fast`
to compare cases A–E with the tunnel measurements at 2 m grid spacing.
The [validation guide](../validation/README.md) describes the full matrix and report files.

## Qualification and validation records

These are kept on the `develop` branch, with the study tools that produced them
(tests of those tools carry the `archive` pytest marker):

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
