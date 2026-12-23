# SOR vs MGCG: wind fields and AIJ agreement

2026-12-22, develop 5703e5c (validation/ edits uncommitted), Apple M4 Pro, solver policy c33b8162.

**Conclusion.** MGCG and SOR give the same wind field to within 0.04 % of the
inflow speed. That is 2–3 orders of magnitude below the 2 m → 1 m
discretisation change, and every AIJ score is identical to three decimals.
With the default stop rule, MGCG is 4–14× *closer* to a float64 reference than
SOR (rms), and it solves a 1 m city in 1.4 s of sweeps instead of 8.7 s. On
accuracy there is no reason to prefer SOR. The open questions are memory
(+0.5 GB at 50 M cells) and qualification, not the field.

## 1. Field comparison against a reference (benchmark city)

`benchmarking/compare_fields.py`: `mixed_downtown`, 270°, 5 m/s, default model.
The arms are `Solver()` (SOR, velocity rule) and `Solver(method="mgcg")`
(velocity rule). The reference is float64 MGCG run to its arithmetic floor
(max divergence ~1e-6). Differences are relative to the inflow speed, over all
fluid cells.

| Spacing | Arm | Sweeps | Sweep time | |Δu| rms | p99 | max |
|---|---|---:|---:|---:|---:|---:|
| 2 m (6.3 M) | SOR vs reference | 500 | 0.29 s | 9.9e-5 | 2.2e-4 | 3.7e-4 |
| | MGCG vs reference | 24 | 0.13 s | 5.6e-6 | 1.7e-5 | 7.6e-5 |
| | MGCG vs SOR | | | 9.8e-5 | 2.2e-4 | 3.5e-4 |
| 1 m (50 M) | SOR vs reference | 1575 | 8.66 s | 3.1e-5 | 7.3e-5 | 2.4e-4 |
| | MGCG vs reference | 33 | 1.43 s | 6.9e-6 | 2.0e-5 | 1.5e-4 |
| | MGCG vs SOR | | | 3.1e-5 | 7.3e-5 | 2.5e-4 |

The 1.75 m pedestrian plane shows the same picture (max 3.0e-4 SOR, 8.7e-5 MGCG).
The MGCG–SOR difference is almost entirely SOR's residual error. Both arms are
far inside the velocity rule's 1e-3 target. Reported max divergence is not a
quality indicator here: MGCG at 1 m reports 1.9e-3 s⁻¹ against SOR's 1.2e-3,
yet its velocities are closer to the reference. Both sit at the float32 floor.

Raw data: `benchmarking/results/20261222T185625Z_fields_mixed_downtown.json`.

## 2. AIJ (Cases A–E, 92 configurations × 2 spacings per arm)

`validation/solver_method_comparison.py`. Both arms use the shipped model (package +
fixed_8m) with the baseline's fixed work (2000 / 6000 sweeps toward a 1.2e-7
multiplier tolerance). SOR ends at the iteration limit, MGCG at its arithmetic
floor. Full report: `validation/output/solver-method/report.md`.

| Spacing | Arm | Sweeps (median) | Sweep time (sum) | Wall (sum, 46 runs) |
|---|---|---:|---:|---:|
| 2 m | SOR | 2000 | 28 s | 190 s |
| 2 m | MGCG | 29 | 4 s | 169 s |
| 1 m | SOR | 6000 | 337 s | 587 s |
| 1 m | MGCG | 45 | 25 s | 275 s |

Per-probe agreement (4284 probes): |ΔK| max 1.5e-5 at 2 m and 7.3e-5 at 1 m
(p95 8e-6 / 4.6e-5). The SOR arm's own 2 m → 1 m change is p95 0.04–0.12 per
case, max 0.55 (Case E). No probe differs by more than 0.01.

Scores against the measurements (q, R, bias; thermistor rows through H(|U|))
are identical to three decimals in every row, for example:

| Spacing | Comparison | q | R | bias |
|---|---|---:|---:|---:|
| 1 m | A-K | 0.672 | 0.876 | +0.059 |
| 1 m | D-thermistor | 0.460 | 0.510 | +0.010 |
| 1 m | E-after-thermistor | 0.363 | 0.535 | +0.123 |
| 1 m | E-before-thermistor | 0.183 | 0.489 | +0.216 |

Revised gates (paired bootstrap), MGCG against SOR: no harm on any score at
either spacing, and nothing unresolvable. The "benefit" verdict is FAIL with
Δq = 0.000, as it should be: a solver change is not a model change, so there
is no benefit to show.

## 3. Caveats

- One benchmark city and one direction for the field comparison. The AIJ set
  covers 5 geometries and 41 directions/states, but at converged work, not with
  the default stop rule.
- MGCG needs more memory: +0.5 GB at 50 M cells (4.1 vs 3.6 GB peak, `standard`
  suite), +0.14 GB at 6.3 M cells.
- Known MGCG follow-ups (MGCG_REVIEW_FIXES.md): `datasets.py` warns whenever
  `legacy_converged` is false, which happens on every MGCG velocity run; there
  is no no-progress stop if the CG residual stalls.
- Making MGCG the default is a qualification decision (pedestrian-v1 accepts
  only SOR settings), not a benchmarking one.

## Validation changes made for this comparison

- `aij/runspec.py`: `method` field ("sor" or "mgcg"), left out of the key at
  "sor", so every existing run key is unchanged. `aij/runner.py` passes it to
  `wind.Solver`. `run_full_validation.py --method`.
- Two pre-existing bugs in `run_full_validation.py`, both since the package
  gained named (string) settings earlier on 2026-12-22. The shipped-model mode
  could not run at all:
  - the settings line formatted strings with `:g`;
  - record verification compared names numerically, and against the native
    codes stored at model level (`NAMED_CODES` maps them now).
