# P1b inflow-consistent turbulence: evidence

Evidence for `TRANSPORT_FIELD_PLAN.md`, P1b revision, 2026-11-21:

- `Turbulence(mixing_length_bound=..., inflow_tke=...)`;
- the B1 height check.

All runs were made at 51c1bc3 plus the uncommitted P1b edits, policy identity `07b8d9df…`, on a
14-core macOS machine.

## Files

| file | what it shows |
|---|---|
| `parity.json`, `parity-review.txt`, `logs/parity.log` | `tools/compare_native_builds.py`: with default settings, the new build is bitwise equal to 51c1bc3 |
| `logs/ctest-*.log` | CTest for openmp (69), serial (66) and sanitizers (69): all pass |
| `logs/fixtures-*.log` | the audited-physics references were regenerated and checked (`make_reference.py --embedded-physics [--check]`). Only identities and hashes changed; the `.npz` arrays are byte-identical |
| `logs/pytest-*.log` | serial: 2225 passed. openmp: 2221 passed, 4 failed (see below) |
| `default-vs-before.txt` | full validation, default settings, before (archive `p1b-before-51c1bc3`) and after (`p1b-default`): velocity and every stored k are bit-identical in all 92 runs |
| `variant-vs-default.txt` | the P1b variant (`--turbulence-inflow`, archive `p1b-variant`) against the default: velocity bit-identical in all 74 paired runs, plus the per-probe k ratio |
| `summary-default.txt`, `summary-variant.txt` | the two `run_full_validation.py` summaries: scores, the P1a 2 m ratio, and the k-by-height profile lines |
| `compare_variant.py` | produces the two comparison files |

The four openmp pytest failures are `tests/test_native_preflight.py`, failing with `unqualified_thread_team`.
They fail identically with the 51c1bc3 package on this machine, so they are not caused by P1b.

## Reproduce

```bash
.venv/bin/python validation/run_full_validation.py --archive p1b-default
.venv/bin/python validation/run_full_validation.py --turbulence-inflow \
    --output-root validation/output_turbulence_inflow --archive p1b-variant
.venv/bin/python docs/data/inflow-turbulence/compare_variant.py \
    validation/output/archive/p1b-before-51c1bc3/runs validation/output/runs --identical
.venv/bin/python docs/data/inflow-turbulence/compare_variant.py \
    validation/output/runs validation/output_turbulence_inflow/runs
```

## Result

The acceptance gates pass:

- 2 m ratio within 0.8–1.25;
- 5–40 m within 0.67–1.5;
- velocity bit-identical.

The tables and the decision are in `TRANSPORT_FIELD_PLAN.md` (P1b revision, "Results"). In brief:

- The floor fixes the ratio at 2–20 m by construction.
- The Blackadar bound, with λ = 0.09 δ fixed before any run, removes the 2× over-prediction at 40 m.
- Scores improve in D and are mixed in E.
- The defaults stay unchanged.
