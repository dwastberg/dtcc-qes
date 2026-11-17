# Momentum correction: research code (P2 of `TRANSPORT_FIELD_PLAN.md`)

The plan to follow is `TRANSPORT_FIELD_PLAN.md`, §4 P2 and §9, at the repository root. This folder holds
the code it starts from. Nothing in `src/` uses it, and it is not packaged: the sdist includes only
`research/unified_v2`. Outputs go to `output/`, which is git-ignored.

| File | What it is | State |
|---|---|---|
| `mac_pressure.py` | E5a's MAC grid (`Grid`: binary fluid mask, `z_faces`, face masks, `ambient`, `divergence`) and pressure projection (`Pressure`: AMG-preconditioned CG, fixed and outlet faces). Copied unchanged from `experiments/tools/` | Needs `pyamg`, which is not in `uv.lock` yet (task M-setup) |
| `mac_momentum.py` | E5a's steady RANS step (`Momentum`): conservative advection, symmetric eddy-viscosity stress ν = 1.5e-5 + ℓ²\|S\|, log-law walls, ambient source, `residual`. Copied unchanged | Global Δt and binary mask only (the solver arms of M1b replace the stepping) |
| `cases.py` | The E5a mechanism cases, self-contained: `dense-canopy-0`, `tower60-0`, `wall-0`, `empty-check`, plus the canopy and tower matrices they come from | Checked identical to the archive's definitions on 2026-11-17 |
| `reference/native-export-attempt-007.patch` | The unmerged native exports E5a used: `_geometry_experiment` (flags, z_faces, mixing length) and the final-face export of `_solve_experiment` | Reference only; does not apply to `main` |
| `reference/MOMENTUM_PLAN_rev2.md` | `MOMENTUM_PLAN.md` revision 2 (branch `research/unified-wind-turbulence`, commit `29eacae`), verbatim | Superseded by `TRANSPORT_FIELD_PLAN.md` §4 P2 |

**Not preserved.** The E5a report (`experiments/E5A_REPORT.md`, git-ignored) mentions 19 operator tests,
but they exist nowhere on disk. Task M-setup in the plan rewrites the tests these operators need.

**What `main` provides without native changes.**

- The solid mask: `WindResult.cell_flags`, with flags 0 and 2 solid.
- `WindResult.z_faces`.
- The closure length: `WindResult.turbulence.mixing_length`, QES-Turb's ℓ = 0.4 × wall distance, when
  the run requests `wind.Turbulence()`.
- The diagnostic field at cell centres: `WindResult.velocity`.

**What it does not provide.**

- QES's face velocities and stencil coefficients. M1c's exact flux restriction needs them; see the
  reference patch.
- A "project this field with fixed-flux faces" entry point (M5).
