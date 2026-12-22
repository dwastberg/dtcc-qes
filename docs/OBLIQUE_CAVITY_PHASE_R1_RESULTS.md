# Oblique cavity, phase R1: `reflected_gated_v1`

2026-12-21. Plan: OBLIQUE_CAVITY_PLAN.md rev 3, phase R1. Branch `feature/oblique-cavity`, committed as 2202441
on top of 990cf24. Check script: `dtcc-sim-comparison/oblique_cavity_r1.py`. Output:
`dtcc-sim-comparison/output/oblique-cavity/r1/` (gate.csv, gate_angle.csv, boundary.csv, resolve.csv).

## Result

Every declared R1 check passes. The cost budget was first measured under heavy load. It was re-measured on a
quiet machine on 2026-12-22, before phase 3 was scored, and passes (see Cost below).

| Check (plan step) | Result |
|---|---|
| 4. Tests (`tests/test_lee_cavity.py`, `tests/test_parameterizations.py`) | 75 passed (23 lee-cavity tests, 10 new and 1 extended) |
| 4. Fuzz: 6 random districts × 16 directions × 3 settings | 288 runs, all converged and finite; flags identical across settings |
| 5. `legacy` bitwise against 990cf24 (`compare_native_builds.py`, 509 cases, OpenMP and serial) | identical; only `_policy_revision` differs |
| 5. `reflected_v1` bitwise against phase 2's cache (7 cases + control × 2 canyon settings) | 16 of 16 equal, max difference 0 |
| 6. Weak-stratum points in reflected cells (declared limit 5 %) | 6 of 6132, 0.10 % |
| 3. §4 tolerance: development points within 0.01° of 22.5° | none |
| 7. Coverage | see below |
| 8. Cost (< 2 %) | passes on a quiet machine (2026-12-22): gated −1 % against legacy, init and total |

Native identity: `786a7016011bacdb94d2cf7f6ff3e78c97735cc090b98b404edb63f28655b334`. It is recorded in the
CHANGELOG's Unreleased section.

## What was changed

- **Parameterization.** `lee_cavity` accepts `"reflected_gated_v1"`, native code 2, with the same validation as
  `reflected_v1`. These files changed:
  - `parameterizations.py`;
  - `WindModelInputs.h`, whose range check is now 0–2;
  - `wind_config.h`, a comment only.

  `_assembly.py`, `bindings.cpp`, `model_inputs.cpp`, `canyon_contract.h` and `pedestrian_policy.cpp` needed no
  change: they pass the integer through, and treat any non-zero value as an unqualified setting.
- **Native code** (`PolygonWake.cpp`). `reflect` is now
  `(lee_cavity == 1 && !is_perp) || (lee_cavity == 2 && |upwind_rel_dir[id]| > kLeeCavityGateRad)`.
  - The constants `kLeeCavityGateDeg = 22.5` and `kLeeCavityGateTolDeg = 0.01` are in an anonymous namespace and
    are not parameters.
  - Nothing else in the cavity write changed.
- **Scoring code.** `oblique_cavity_phase2.py` reads the weak stratum as `face_angle <= WEAK + WEAK_TOL` (0.01°).
- **Coverage.** `oblique_cavity_coverage.py` gains the column `cavity_oblique_gated`. Phase 0's columns are
  reproduced exactly.
- **`compare_native_builds.py` needed no change.** The baseline, 990cf24, already records `lee_cavity`, so
  plan step 5's "learn the added value" did not arise.

## Tests

These are new in `tests/test_lee_cavity.py`. Pre-solve checks use the read-only construction trace, as in
phase 1.

- **Invalid option values.** The message now lists all three values. `reflected_gated_v1` with `wake=3` is rejected, and the native code rejects it with the same message as Python.
- **Round trip and metadata.** The payload round-trips. The metadata reads `lee_cavity == 2` and `"reflected_gated_v1"`.
- **270°.** The gated field equals legacy, bitwise, after the solve.
- **240° (30°/60° faces) and 225° (45°/45°).** The gated field equals `reflected_v1`, bitwise, after the solve.
- **250° (20°/70° faces) and 247.5° (22.5°/67.5°, on the boundary).** In the initial field:
  - every cavity cell behind the east face equals legacy exactly;
  - every one behind the north face equals `reflected_v1` exactly.

  Only cells where the two settings differ are counted. The north face's short cavity writes few cells in full, so phase 1's "fully written" selection found none there. A map of the traced box confirmed the split, with a mixed band only where the two faces' cavities meet.
- **Mirrored winds.** 250° and 290° give mirrored cavities.
- **Solve.** A converged solve with unchanged flags.
- **Canyon.** The canyon zone still overwrites the cavity.

`tests/test_parameterizations.py` adds `lee_cavity_gated` to the opt-ins. That covers the round trip, an old
payload read as off, and exclusion from `pedestrian-v1`.

## Gate against the strata (step 6)

The check covers every phase 2 stratum point on the production setting, before the dtcc-sim mask, at the end
of the wake stage. Each point is classed by which setting the gated cell equals:

| Stratum | Points | Gated = legacy | Gated = reflected | Mixed | Legacy = reflected |
|---|---|---|---|---|---|
| clean | 21396 | 0.1 % | **98.9 %** | 0.0 % | 1.0 % |
| weak | 6132 | **99.4 %** | 0.1 % | 0.2 % | 0.3 % |
| taller neighbour | 2389 | 32.1 % | 62.1 % | 0.1 % | 5.7 % |

- **The native gate and the stratum boundary pick the same faces.** By nearest-face angle (gate_angle.csv):
  - at ≤ 22.5°, 6725 of 6793 points are legacy;
  - at > 22.5°, 22629 of 23124 are reflected.

  The remainder are cells whose writing face is not the nearest face, at corners and between buildings.
- **The taller-neighbour stratum is not gated.** It follows its face angle:
  - at demo 225°, 601 of its 845 points are behind weak faces and now keep legacy. That is where `reflected_v1`
    was robustly worse in this stratum (−22°, phase 2);
  - at demo 270° and 292.5°, where `reflected_v1` was better, 606 of 799 and 651 of 745 points stay reflected.

  This follows from the declared gate. It was not chosen.
- **Control (street 0°).** It has no stratum points.

## Coverage (step 7)

AIJ D and E probes in a cavity behind an oblique face (grid estimate of the face; exact for grid-aligned walls),
default model at 2 m:

| | `reflected_v1` (phase 0) | `reflected_gated_v1` |
|---|---|---|
| D, 22.5° | 23 probe-directions | 1 |
| D, 45° | 18 | 18 |
| D, total of the 156 oblique probe-directions | 41 | 19 |
| E before construction | 4.6 % of probes | 2.0 % |
| E after construction | 6.0 % | 3.0 % |

D's 22.5° faces sit on the boundary and keep legacy by the tolerance, as the plan expected. Phase 4's AIJ
campaign can therefore move D only at 45°.

## Cost (step 8)

- **The measurement.** The demo at 225° was run at 1 m over 4 directions × 2 repetitions per setting:

  | Setting | Initialization (median) | Total (median) |
  |---|---|---|
  | legacy | 4.64 s | 8.29 s |
  | `reflected_v1` | 4.73 s | 8.66 s |
  | `reflected_gated_v1` | 4.79 s | 8.44 s |

- **Why it doesn't settle the budget.**
  - The machine's load average was 12–14 from other programs.
  - Phase 1 measured initialization at 0.75 s on a quiet machine, with `reflected_v1` equal to legacy.
  - `reflected_v1`'s own code is unchanged, yet this run shows it +1.8 % and +4.5 %. That is noise of the same
    size as the gated figures.
- **Why no measurable cost is expected.** The gate adds one comparison per lee face, not per cell.
- **Quiet-machine re-measurement (2026-12-22, before phase 3 was scored).** The same script, with the load average
  at 1.9–3.7:

  | Setting | Initialization (median) | Total (median) |
  |---|---|---|
  | legacy | 0.734 s | 1.08 s |
  | `reflected_v1` | 0.725 s | 1.07 s |
  | `reflected_gated_v1` | 0.726 s | 1.07 s |

  Gated is 1 % *below* legacy on both, which is noise. The budget (< 2 %) passes. Iteration counts are
  identical for `reflected_v1` and gated in all 8 runs (600/550/525/650), and differ by at most 25 from legacy.

## Full suites

- **pytest.** 2000 passed, 8 skipped, 1 failed. The failure is
  `test_user_documentation.py::test_network_demo_uses_current_dataset_request`, which fails at 990cf24 too:
  b9b45ac dropped the demo's argv handling. It is unrelated to this change.
- **CTest** (`build/canyon-tests`). 67 of 67 passed.
