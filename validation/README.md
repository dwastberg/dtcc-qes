# AIJ validation

Run all five cases at 2 m and 1 m from the repository root:

```sh
uv run --group validate python validation/run_full_validation.py
```

The full matrix has 92 configurations: A and B have one each, C has nine
(three centre heights × three wind directions), D has three, and E has 32
(16 directions before and after construction), at each resolution.

```sh
# All cases at 2 m, with four directions per Case E state: 22 configurations.
uv run --group validate python validation/run_full_validation.py --fast
# Inspect the matrix without executing it.
uv run --group validate python validation/run_full_validation.py --list
# Preserve a checksummed snapshot of the full report and its run records.
uv run --group validate python validation/run_full_validation.py --archive baseline
# Test the core validation framework.
uv run --group validate pytest validation/tests -q
```

Runs execute sequentially in fresh processes. Records with the current source
and native fingerprint are reused. Results go to `output/runs/<case>/` as JSON
records and compressed NumPy planes; `output/full/summary.txt` and its figures
cover timings, agreement, coverage, flow features and location classes. Fast
reports go to `output/fast/`. Use `--output-root DIR` for an independent cache
and report directory.

The Flow features block includes P1a's undisturbed approach turbulence check
for D and both E states. It pools valid 2 m-plane cells over directions, at
least 25 m from every footprint and with no building on the 1000 m upwind ray.
The reported median is `(k_QES / U_ref_run²) / (k_table(2 m) / U_ref_table²)`;
table k is interpolated in log height. Both 1 m and 2 m grids are reported,
with cell counts and direction coverage. These are building runs: an empty
domain uses a different QES-Turb reference branch.

Case C reports each height separately, retaining all three directions. Its
thermistors measure mean scalar speed; simulated mean-vector magnitude and
the RMS speed proxy are scored separately. The error maps use mean-vector
speed. Invalid/missing pairs remain missing and score counts show coverage.
These baseline campaigns retain their historical fixed iteration budgets;
they do not assess the current default solver stopping rule.

How to read the summary (`TRANSPORT_FIELD_PLAN.md`, P0):

- **Two blocks.** The score table separates the development cases (D, E: model
  choices may be made on them) from the held-out cases (A, B, C: not to be used to
  choose a model or a constant).
- **Columns.** Every hit rate q stands beside R, the slope of measured on
  simulated (below 1 when the simulated spread is too large), the bias, FAC2
  and FB.
- **Reference models.** Each thermistor comparison has three rows of reference
  models: "no building" (the undisturbed inflow, a real null model), and
  "best constant*" and "probe mean*", oracles fitted to the measurements. A
  model should beat the first and approach the oracles.
- **Case D, three ways.** The thermistors are scored, and drawn in `D_1`, against
  the mean-vector speed |U|, against H(|U|) = √(|U|² + floor), and against
  √(|U|² + 2k). H is the thermistor reading fitted where the split fibre and the
  thermistor measured the same points (0°, 33 points); it is assumed at 22.5° and
  45°.
- **Upwind fetch.** Cases C, D and E are also split by upwind fetch: the
  distance along the wind, at 2 m, to the first building. The summary lists the
  mean measured and simulated K and the error per fetch class, with the
  correlation of the error with log fetch; `fetch_error.png` plots them. A model
  without a canopy momentum budget returns to the free approach flow too soon,
  so its error grows with fetch.

`AIJ_A/`–`AIJ_E/` contain the reference spreadsheets and drawings. They can also
be supplied through `DTCC_QES_AIJ_DATA`; see [REFERENCE_DATA.md](REFERENCE_DATA.md).

This directory contains the full runner, its archive helper, the shared `aij/`
implementation, reference data and core tests. Optional campaigns, tuning,
geometry exports, replay tools and historical reports live in
the local `experiments/validation/` archive. Accuracy-study utilities and
evidence live locally in `experiments/accuracy/`. The entire `experiments/`
directory is ignored by Git and excluded from release packages; neither is a
dependency of this runner or its tests.

Reusable tools for new experiments are maintained separately in
[tools/experiment_tools](../tools/experiment_tools/README.md), with their own
unit tests. They do not depend on the local experiment archive.
