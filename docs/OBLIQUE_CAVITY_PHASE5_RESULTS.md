# Oblique cavity, phase 5: default, comfort demo and dtcc-sim comparison

2026-12-22. Plan: OBLIQUE_CAVITY_PLAN.md rev 3, phase 5. The user accepted the AIJ Case D 45° cost and made
`lee_cavity="reflected_gated_v1"` part of the default package. Nothing is committed.

## The default

- **Resolution.** `wind.Parameterizations()` resolves `lee_cavity` to `"reflected_gated_v1"` with `wake=2`
  without `wake_blend`, and to `"legacy"` otherwise.
- **Unchanged.** The native `ModelSettings` default and the reference model stay `"legacy"`, and a payload
  without the field reads as `"legacy"`. `reflected_v1` stays opt-in.
- **Tests and docs.**
  - `test_lee_cavity.py` has an explicit legacy baseline.
  - `test_canyon_package.py` pins `lee_cavity="legacy"` in its prototype check: the frozen prototype has only
    the legacy cavity.
  - The reference fixture lists the new package member.
  - The CHANGELOG and `docs/validation.md` describe the change.
- **Validation definitions** (`.worktrees/openfoam-slope/validation`):
  - `REFERENCE_PARAMETERIZATIONS` gets `lee_cavity="legacy"`, so the reference model doesn't change silently.
  - `PRODUCT` gets `"reflected_gated_v1"`, so it equals the shipped default.
- **Suite.** pytest: 2000 passed, 8 skipped, 1 failed. The failure is
  `test_network_demo_uses_current_dataset_request`, which also fails without these changes.

## Comfort demo (regenerated)

- **Settings.** `demo/wind_comfort_dataset.py`'s settings, with the climate window pinned to the previous
  artifacts' window: 2025-11-01 to 2026-11-01, Open-Meteo, 8760 valid hours.
  - The demo script itself is unchanged: it still rolls its window monthly.
  - The window was pinned in a driver (`scratchpad/comfort_regen.py`).
- **Outputs.** The new artifacts are in `demo/wind-comfort-results/`. The previous ones are kept in the session
  scratchpad (`comfort_before/`).
- **Control.** The same window and build with `lee_cavity="legacy"`, so the difference is the cavity alone.

Of the 40,938 assessed cells:

| Map | Cells that change class | One class calmer | Windier | More than one class |
|---|---|---|---|---|
| Comfort (Lawson 2019) | 3.65 % | 2.43 % | 1.22 % | 0.00 % |
| Comfort, local-gradient reference | 5.80 % | 3.31 % | 2.40 % | 0.12 % |
| Safety | 0.03 % | 0.02 % | 0.01 % | 0 |

Class shares, legacy → default:

| Class | Legacy | Default |
|---|---|---|
| Frequent sitting | 3.86 % | 4.67 % |
| Occasional sitting | 71.92 % | 71.53 % |
| Standing | 23.46 % | 23.05 % |
| Walking | 0.71 % | 0.71 % |
| Uncomfortable | 0.05 % | 0.05 % |
| Unsafe | 0.15 % | 0.14 % |

- **Other comparisons.** The seasonal maps change by 2.2–4.0 %.
- **Run time.** 70.6 s, against 72.0 s for legacy.
- **Inspection.** The map shows no new streaks or wedges at the cavity edges.

## dtcc-sim comparison (the original README workflow, rerun)

- **Commands.** `compare.py qes`, `compare.py report` and `figures.py`, on the demo snapshot (wind from the
  west, 5 m/s at 10 m, the 12.5 m dtcc-sim mesh).
- **Outputs.** New figures in `dtcc-sim-comparison/output/figures/` (five PNGs and `wind-comparison.pdf`), with
  `planes.*` and `summary.csv`. The 17 Dec outputs are kept in the scratchpad (`compare_before/`).
- **Control.** The legacy-cavity solve on today's build reproduces the 17 Dec QES volume bitwise, so every change
  below is the gated cavity's. It changes 194,000 of the 6.46 million fluid cells by more than 0.1 m/s.

| Height | p90 direction error | Median direction error | Speed MAE | Speed bias |
|---|---|---|---|---|
| 1.75 m | 62.6° → 62.5° | 9.2° → 9.1° | 0.719 → 0.713 m/s | +0.364 → +0.348 |
| 5 m | 56.6° → 52.9° | 6.6° → 6.5° | 0.871 → 0.859 m/s | +0.568 → +0.552 |
| 10 m | 44.3° → 39.1° | 4.0° → 3.9° | 1.013 → 1.002 m/s | +0.670 → +0.661 |

**The southeast-gap figure (05) is unchanged.** QES still runs westward in the gaps where dtcc-sim runs
southward: 132° apart at the probe, at 1.92 m/s against 1.93 m/s before.
- **Why.** Those are street-canyon cells, which overwrite the lee cavity, and the canyon zone keeps its legacy
  settings by default.
- **What would address it.** The signed tangent (D2), which is still opt-in.

The visible change is in the lee of the buildings at the top left of figure 05, where the cavity now runs with
the flow.

## Not done: re-qualifying `pedestrian-v1`

Two gates block adaptive acceptance:

- **Build identity.** `pedestrian_qualification.h` names `31f6d956…` (0.1.0b4), and the build is `786a7016…`.
  The documented procedure (`docs/solver-control-requalification.md`) requires the 24 frozen S7 workers to
  reproduce exactly. They cannot: 0.1.0b5 changed the numerics on purpose. The procedure itself says such a
  change needs a new numerical qualification, with affected cases and criteria declared before acceptance.
- **Model scope.** `pedestrian_policy.cpp:47` rejects every default-package setting (`tall_buildings`,
  `edge_diffusion`, `district_background` and now `lee_cavity`) as `unqualified_model_settings`. Admitting the
  default model is a native edit to the policy, so the identity changes again.

So re-qualification is a new qualification study, not a rerun of a tool. It waits for the user's decision on
scope.
