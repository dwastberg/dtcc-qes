# AIJ reference data for validation

Validation resolves reference spreadsheets and drawings under `validation/` by
default. Set `DTCC_QES_AIJ_DATA` to a directory containing the `AIJ_A`, `AIJ_B`,
`AIJ_C`, `AIJ_D` and `AIJ_E` subdirectories to use a separately maintained reference copy.
The runner still records the actual source file hashes. This setting changes
file locations, not coordinates, units, measurements or masks.

The A/B/C spreadsheet tests report a skip when those external files are absent.
An integration acceptance run requires the files and must run those tests without
skips. The data-independent paired-coverage and regression guard tests remain
runnable without A/B spreadsheets. Reference datasets require their own
redistribution review before inclusion in release artifacts.

For example, from a clean checkout with validation dependencies installed:

```sh
env DTCC_QES_AIJ_DATA=/path/to/reference/validation \
  uv run --group validate python validation/run_full_validation.py
```

Run the package and core validation tests explicitly:

```sh
env DTCC_QES_AIJ_DATA=/path/to/reference/validation PYTHONPATH=validation \
  python -m pytest tests validation/tests -q -W error
```

Use an isolated package on `PYTHONPATH` when checking an extracted checkout and
disable its editable import redirector as in `tools/compare_native_builds.py`.
Optional studies, private canyon adapters and historical archive checks are
kept locally under the ignored `experiments/` directory. The full AIJ validation
and its core tests do not depend on those files.
