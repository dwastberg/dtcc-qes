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

Case C reports each height separately, retaining all three directions. Its
thermistors measure mean scalar speed; simulated mean-vector magnitude and
the RMS speed proxy are scored separately. The error maps use mean-vector
speed. Invalid/missing pairs remain missing and score counts show coverage.
These baseline campaigns retain their historical fixed iteration budgets;
they do not assess the current default solver stopping rule.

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
