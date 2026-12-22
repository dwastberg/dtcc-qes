# Oblique cavity, phase 1: implementation

2026-12-21. Branch `feature/oblique-cavity` (from `feature/canyon-package` 8ce7050). Uncommitted.
Plan: OBLIQUE_CAVITY_PLAN.md, revision 2, phase 1.

## What was built

`wind.Parameterizations(lee_cavity="legacy" | "reflected_v1")`, default `"legacy"`.

- **Python.** `parameterizations.py` adds the field and validation (`reflected_v1` requires `wake=2` without
  `wake_blend`), payloads written by an older version read it as legacy, and `_assembly.py` adds it to the model
  metadata.
- **Native.** The setting is wired through `ModelSettings.lee_cavity` → `WindModelInputs::leeCavity`. The native
  validation repeats the Python rule with the same message. The adaptive pedestrian policy and the research canyon
  contract count it as an unqualified non-default setting.
- **Cavity write** (`PolygonWake.cpp`, `applyWake`):
  - Per face, from the world angle of the outward normal, α = `upwind_dir + upwind_rel_dir[id]`, it computes the
    reflection −(U·n) n + (U·t) t = [[−cos 2α, −sin 2α], [−sin 2α, cos 2α]] U once.
  - The u and v writes multiply that vector's x or y component by the legacy weights t² √(1 − |y/y_n|).
  - The legacy expression is kept literally and is the value written under `legacy`.
  - The tall-form vertical velocity reads the legacy value in both settings, so w is unchanged, as the plan
    requires.
- **Deviation from the plan text.** There is no separate helper function. The legacy expression is kept inline,
  as written, which is what makes the bitwise identity easy to check. A face that the wake pre-pass marks as
  normal to the wind (within 0.01°) keeps the legacy value: the first build turned a rounding-size tangent there
  and moved the field by 1e-5 m/s at 270°.

## Checks (plan items 3–6)

| Item | Result |
|---|---|
| Legacy bitwise identical | `tools/compare_native_builds.py --baseline HEAD --backends openmp serial --allow-added-defaults`: 509 cases, 5600 records per backend. Bitwise identical apart from `_policy_revision`. The tool now accepts the new `lee_cavity` key at its default in the model metadata, as it does for the earlier added settings. Saved demo-225/270 production planes from 8ce7050 are also identical. |
| Wind normal to the face | Identical, solved field and flags (`test_identical_with_the_wind_normal_to_the_lee_face`). |
| Mirror symmetry | 240° vs 300° on the symmetric box: the cavity is mirrored exactly before the solve. The solved field is not exactly mirrored under legacy either (max 6.7 m/s at the cavity rasterisation edge; reflected 7.2 m/s), so the test checks the cavity write. |
| Tangent sign follows U·t | Behind the east face at 240°: u unchanged, v reversed and now with the wind (+y). Legacy's v is against it. |
| Speed unchanged | On faces the cavity writes in full: same magnitudes, vertical faces untouched. See the note below for rotated faces. |
| Validation | Python and native, the same messages. Old payloads read as legacy. |
| Canyon still overwrites | Idealized street at 30°: after the canyon stage, every canyon cell is bitwise equal under both settings. |
| Mass conservation | Converges; max divergence within 2× legacy in the tests and comparable in the fuzz run. |
| Fuzz | 6 random districts (4–9 rotated boxes, 6–40 m tall) × 16 directions × both settings = 192 runs. All converged and finite, flags identical, max divergence comparable (≈ 5–9e-4 s⁻¹ in both settings). |
| Corner overlap (item 3) | Instrumented scratch build, 8 development cases at 1 m. Cavity faces written by two faces of one building: 0.1 %; by two buildings: 1.8 %. With a reflected-direction jump above 45°: 0.4 % overall, 1.0 % at most (demo-292.5). Below the declared 5 %, **so no nearest-face rule is needed**; last write wins, as before. |
| Cost (item 6) | Demo city at 1 m, 4 directions × 2 repeats: zone initialization median 0.756 s (legacy) vs 0.754 s (reflected); total 1.15 vs 1.12 s; iterations ±25 both ways. Fuzz: median 0.180 s both. No measurable change. |
| Identity (item 5) | New native identity `ca93ef4e0a4e7eb6a9c4a1bb32e2cbc6f91733fd967ca303324c68551fd84a25`, recorded in the CHANGELOG's Unreleased section. `check_policy_compatibility.py` was **not run**: it lives on `develop` and needs fresh serial, OpenMP and sanitizer trees. `pedestrian-v1` has been unqualified since 0.1.0b5, and the 509-case bitwise matrix covers the default-results claim. |
| Test suites | pytest: 1985 passed, 2 failed, then fixed and rerun. The parameterization expectation needed the new key. `test_network_demo_uses_current_dataset_request` fails at HEAD too: the committed demo (b9b45ac) no longer reads its arguments. CTest: 67/67. |

## Note for phase 2: partial vectors at the cavity edge

The u and v faces are rasterised over slightly different footprints, a half-cell apart. Along a cavity's edge,
a cell can therefore get the cavity value on its u faces and the open flow on its v faces, or the reverse.

- Under legacy this hardly shows: with the wind along x, the reversed wind has no v at all.
- Under `reflected_v1` the along-face component is large, so those edge cells carry a partial vector.
- On a box rotated 30° at 270°, 60 of 309 ground and 6 m cavity cells change their cell-centred pre-solve speed
  by more than 20 %. The median change is 1 %.

The projection smooths this out. It is an existing rasterisation property, not a new rule. If phase 2 shows
error concentrated on cavity edges, this is the first place to look.

## Phase 0d prepared

`dtcc-sim-comparison/reference_cases.py` adds the street at +15° and +45° on the 4.4 mesh. On the reference
machine:

```
python run_reference.py --only street+15/m4.4 street+45/m4.4
```

## Files

- Modified:
  - `src/dtcc_qes/parameterizations.py`
  - `src/dtcc_qes/_assembly.py`
  - `src/cpp/bindings.cpp`
  - `src/qes_core/dtcc/api/wind_config.h`
  - `src/qes_core/dtcc/api/canyon_contract.h`
  - `src/qes_core/dtcc/model_inputs.cpp`
  - `src/qes_core/dtcc/pedestrian_policy.cpp`
  - `src/qes_core/winds/WindModelInputs.h`
  - `src/qes_core/winds/PolygonWake.cpp`
  - `tests/test_parameterizations.py`
  - `tools/compare_native_builds.py`
  - `CHANGELOG.md`
- New: `tests/test_lee_cavity.py` (13 tests).
- Scratch scripts, not kept in the repository: `fuzz_lee_cavity.py`, `time_lee_cavity.py`, `rotated_speed.py`,
  and `overlap/count.py` with its instrumented tree.
