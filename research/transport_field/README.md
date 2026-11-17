# Prototype A: transported speed field (research, rejected as a correction)

The evidence behind `TRANSPORT_FIELD_PLAN.md` at the repository root. Nothing in `src/` uses this code. It
is not packaged: `pyproject.toml` includes only `research/unified_v2` in the sdist. `cache/` (solved
fields, about 1.1 GB) and `out/` (results) are git-ignored and are rebuilt by the commands below.

`evidence/` keeps small tracked copies of the results the plan quotes:

- `summary.md`: all 12 configurations;
- `scores_<tag>.json`: one per configuration;
- `options_scores.md`: the shipped options;
- `fetch_compare.txt`: the fetch analysis;
- `validation_summary_5f84efc.txt`: the validation report with P0, at 1 m.

Rebuilding `cache/` takes about 15 minutes, and each configuration about 6 more.

| File | What it does |
|---|---|
| `fields.py` | Solves the AIJ baseline runs at 2 m in-process (turbulence off) and caches the 3D fields in `cache/` |
| `transport.py` | The model: transported speed q and k–l turbulence on a solved field (`Params` holds the predeclared constants) |
| `run_one.py`, `batch.py` | One cached run, or every cached run of some cases, into `out/<tag>/` |
| `evaluate.py`, `summarize.py` | Scores against the AIJ measurements; one table over all configurations (`out/summary.md`) |
| `isolated.py` | Mechanism test on Cases A and B (wake profiles) |
| `check_equilibrium.py` | Empty-domain homogeneity of the approach flow (`tail` or `fit` stress) |
| `fetch.py`, `fetch_compare.py` | Error by upwind fetch; models compared |
| `options_runs.py`, `options_scores.py` | The shipped `wake=3, tall_buildings=1` options on Cases C, D and E, and their scores in the summary's columns |
| `sweep.sh`, `sweep2.sh` | The sensitivity sweeps that produced the 12 configurations |

From the repository root (the environment needs the `validate` group):

```sh
uv run --frozen --group validate python research/transport_field/fields.py A B C D E   # ~15 min
uv run --frozen --no-sync python research/transport_field/check_equilibrium.py fit
uv run --frozen --no-sync python research/transport_field/batch.py fit_local CDE stress=fit
uv run --frozen --group validate python research/transport_field/evaluate.py fit_local CDE
uv run --frozen --group validate python research/transport_field/summarize.py
```

The validation report (`validation/run_full_validation.py`) contains the fetch stratum and thermistor
operator that came out of this work. It does not depend on this folder.
