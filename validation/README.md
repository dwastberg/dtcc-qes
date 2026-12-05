# AIJ wind-tunnel validation

From the repository root, run all five benchmark cases at 2 m grid spacing.

```sh
uv run --group validate python validation/run_full_validation.py --fast
```

The fast run covers the isolated tower (A), isolated slab (B), all nine block-height
and wind-direction combinations (C), and all three high-rise wind directions (D).
For Niigata (E), it uses four diagonal wind directions both before and after
construction. That gives 22 configurations. The full run uses all 16 directions
for E and repeats every case at 1 m spacing, for 92 configurations.

```sh
uv run --group validate python validation/run_full_validation.py --list
uv run --group validate python validation/run_full_validation.py
```

Read `validation/output/fast/summary.txt` or `validation/output/full/summary.txt`
for agreement with the measurements, probe coverage and timings. Figures sit
alongside the summary. Both runs use the baseline solver settings from
`develop`, including its iteration budgets. They share per-configuration records
and sampled planes in `validation/output/runs/`. Use `--output-root DIR` to
start with a separate cache and report directory.

By default the runner uses the shipped model: the default parameterization package and the
`fixed_8m` turbulence gradient (`PRODUCT`, `PRODUCT_GRADIENT` in `run_full_validation.py`).
`--reference-model` runs the model of earlier releases. Run identities are relative to that earlier
model (`aij.runspec.REFERENCE_PARAMETERIZATIONS`), so archived runs and arm names keep their meaning when
the package defaults change; the shipped model is an explicit arm.

To compare a model change with the control, run each arm with `--reference-model`, `--output-root` and
`--parameterization NAME=VALUE`, then score the arms with
`validation/edge_diffusion_comparison.py` (`--commands` prints the runs). It applies the
acceptance gates of `aij/gates.py` (paired bootstrap, harm beyond practical margins,
thermistor rows as a thermistor reads; see `docs/validation.md`).

Run `uv run --group validate pytest validation/tests -q` to check the case
matrix, measurement pairing and report logic.

The reference workbooks and drawings are under `validation/AIJ_A/` through
`validation/AIJ_E/` in the repository checkout. To use another copy, set
`DTCC_QES_AIJ_DATA` to the directory containing those five folders.
