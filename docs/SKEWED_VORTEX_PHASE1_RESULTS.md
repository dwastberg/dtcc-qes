# Street canyon package: phase 1 integration results

2026-12-18. Plan: [SKEWED_VORTEX_PLAN.md](SKEWED_VORTEX_PLAN.md) revision 3, phase 1. Branch `feature/canyon-package` (from main `b9b45ac`), uncommitted.

## Summary

Both selections are integrated as typed settings:

- `Parameterizations(canyon_vortex="legacy"|"closed_loop_v1")`;
- `Parameterizations(along_street_projection="legacy"|"signed")`.

Both default to `legacy`, including for payloads written before they existed.

The integrated build reproduces the pinned prototype **bit for bit**, for all four combinations, on:

- the idealized street fixtures;
- all 8 phase 0 reference cases (52 planes and profiles);
- 208 AIJ records.

So every phase 0 verdict carries over unchanged, and so does every prototype measurement (refinement, solved-minus-Off, vertical-speed audits).

Default results do not change. The native identity changes (`457d79f0…`), so adaptive `pedestrian-v1` runs report `unqualified_build`, as for every native change since 0.1.0b5.

## What changed

| Layer | Change |
|---|---|
| Python | [parameterizations.py](../src/dtcc_qes/parameterizations.py): the two fields, validation, docstring, `_apply`/`_from_model`, `_ABSENT` (old payloads read as `legacy`). [_assembly.py](../src/dtcc_qes/_assembly.py): native codes in `metadata["model"]`; `metadata["canyon_circulation"]` |
| Bindings and settings | `ModelSettings.canyon_vortex` and `along_street_projection` (0/1) in [wind_config.h](../src/qes_core/dtcc/api/wind_config.h), [bindings.cpp](../src/cpp/bindings.cpp) and [model_inputs.cpp](../src/qes_core/dtcc/model_inputs.cpp); `WindData::canyon_circulation` |
| Validation | [WindModelInputs.h](../src/qes_core/winds/WindModelInputs.h), with the same messages as Python. Requires `street_canyon=1`; rejected with `canyon_end_fade`, `wake=3` and `wake_blend`. Research canyon models reject both ([canyon_contract.h](../src/qes_core/dtcc/api/canyon_contract.h)). Both make `pedestrian-v1` report `unqualified_model_settings` ([pedestrian_policy.cpp](../src/qes_core/dtcc/pedestrian_policy.cpp)). The circulation throws on any non-flat ground |
| Canyon search | [StreetCanyon.cpp](../src/qes_core/winds/StreetCanyon.cpp): `signed` applies `copysign(·, cos(canyon_dir − along_dir))` to the along-street magnitude. `closed_loop_v1` zeroes the legacy cross speed (the horizontal and vertical writes keep their faces) and collects ψ per horizontal face. The `qualified` trace event records the reference cross speed |
| Circulation | New [CanyonCirculation.h](../src/qes_core/winds/CanyonCirculation.h) and [.cpp](../src/qes_core/winds/CanyonCirculation.cpp): collection, filter, 1× limiter, discrete curl, local conservation check (≤ 1e-5), statistics and timings |
| Runner | [wind_runner.cpp](../src/qes_core/dtcc/wind_runner.cpp): clears the edges before the building models and applies the circulation right after `applyParametrizations`, before layer extraction and projection. Adds the trace frame `canyon_circulation`. The solve scope clears the edges on every exit |
| Changelog | Unreleased entry and the new native identity |

The prototype's environment variables, temporary headers and audit file exist only in the comparison build.

## Pinned comparison build

`canyon_components.build_experiment` now exports `CMakeLists.txt` and `src/` from `PROTOTYPE_REVISION = "b9b45ac"` with `git archive`. It never copies the working tree.

`use_pinned_package` imports the Python package of the same revision through a meta-path finder. The editable install's redirecting finder ignores `sys.path`, and the current package sets native settings the pinned build lacks. `sign_check.load_extension` uses it, so `reference_check`, `vortex_check`, `sign_check` and `canyon_fixtures` all run the prototype as it was.

## Checks (plan section "Verify integration")

| Check | Result |
|---|---|
| Compatibility | Old payloads and omitted fields give `legacy` (`test_defaults_and_old_payloads_are_legacy`). Legacy fields are bit-identical to the production prototype run on the street, the phase 0 cases and AIJ. A and B are unchanged in every combination (no canyon there). Python and native code reject invalid combinations with the same messages (`test_invalid`, `test_native_rejects_with_the_same_message`). Terrain: main has no terrain input; the circulation throws if the ground is not flat |
| Tangent | At 0° the two tangents agree within 1.2e-5 m/s. At 30° the signed tangent turns the gap's along-street flow with the wind and the legacy one against it. Mirrored winds (±30°): the legacy canyon search is not exactly mirror-symmetric (0.46 m/s at the north street end below the roof, from its rounding). The package is no worse (0.29 m/s), with p99 0.0033 m/s |
| Local conservation | Every run passes the native check (max ≤ 1e-5). For the four loop geometries see the prototype's mass-vortex tests, which are reproduced bit for bit |
| Ideal street | Fixtures at 2 m (±30° and 0°, four combinations) match bit for bit. 1 m: phase 0 street cases, identical. Refinement and solved-minus-Off: carried over from the prototype study, since the fields are identical |
| Phase 0 parity | `reference_check.py integrated`: **52/52 fields identical**, loop counts equal (street 0/15/30/45/−30, demo 225/270/292.5). The median directions and robust verdicts are therefore those of [phase 0](SKEWED_VORTEX_PHASE0_RESULTS.md) |
| AIJ parity | `integrated_aij.py`, velocity-2m (A–E) and velocity-d (D at 2 m and 1 m): **208/208 records identical**, all converged, loop counts equal |
| Linearity in U | Doubling the inflow doubles the solved field (`test_linear_in_inflow_speed`) |
| Real geometry | Demo planes identical (phase 0 demo cases) |
| Comfort product | **No new rims or streaks.** Open-ground speed steps fall in all 16 directions, and steps at canyon edges halve. 6.7 % of map cells change class, mostly to calmer, 73 % of them within 3 m of a canyon. See [Comfort product check](#comfort-product-check) |
| Solver lifecycle | Repeated directions with a different order in between; plane output on the runner and on a cloned worker; failure then retry; float64 and MGCG; turbulence on. No carry-over (`test_solver_lifecycle`, `test_flags_are_unchanged_and_runs_do_not_carry_over`). Serial against OpenMP (14 threads): **bit-identical** velocity, stress and circulation statistics on the demo, D at 1 m and dense E, in both arms, with the same iteration counts. A 4-worker comfort screen is bit-identical to the default plan. See [Cost and threading](#cost-and-threading) |
| Cost | The circulation module (filter + limit + accumulate) takes at most 0.009 s on E, 0.05 s on D at 2 m and 0.59 s on D at 1 m (1.05 M loops over 6 directions, about 175 k per run). Collection inside the canyon search is not timed separately. On the demo the module takes 0.22–1.24 s per direction (0.81 M loops at 247.5°). Peak memory per worker: +240 MiB on the demo, +336 MiB on D at 1 m and nothing measurable on dense E. The demo screen at 4 × 3 workers rises from 8.34 to 8.76 GB peak footprint (+5 %). The legacy path allocates nothing new. See [Cost and threading](#cost-and-threading) |

## Comfort product check

2026-12-18. Script: [`comfort_check.py`](../dtcc-sim-comparison/comfort_check.py). Outputs are in `dtcc-sim-comparison/output/comfort-check/`: `summary.json`, `comfort_maps.png` and `direction_fields.png`.

**Setup.**
- The demo comfort screen uses the constants of `demo/wind_comfort_dataset.py`: 1 m grid, Lawson 2019, `fixed_8m`, Open-Meteo.
- The weather is pinned to 2025-11-01 → 2026-11-01, the default window today.
- Two arms run in separate processes on the same build:
  - legacy;
  - the package (`closed_loop_v1` + `signed`), applied to the prepared domain.
- Per direction, the script keeps the speed and GEM planes of the `fixed_8m` assessment and the pedestrian-layer flags. Canyon cells are flag 6.

**Inputs match.** The climate, assessment points, cell flags and assessed cells are identical in the two arms. All 32 solves converged.

**Coverage and cost.**
- The buffered city has canyons in every direction: 1.1–8.8 k canyon cells at 1.5 m in the assessment area, and 0.10–0.81 M loops per direction.
- The circulation takes 0.15–1.58 s per direction (most at 247.5°).
- The whole screen took 72 s, against 69 s for legacy.

**Steps.** A step is a pair of neighbouring cells that differ by more than 1 m/s. These are sums over 16 directions at the 5 m/s reference, binned by the pair's distance to the nearest wall.

| Wall distance | ≤ 1.5 m | 1.5–3 m | 3–5 m | 5–10 m | > 10 m | Canyon edge |
|---|---|---|---|---|---|---|
| Speed steps, legacy → package | 14,595 → 14,593 | 4,099 → 3,670 | 3,243 → 2,510 | 2,779 → 1,813 | 608 → 308 | 3,014 → 1,467 |
| GEM steps, legacy → package | 15,856 → 15,020 | 4,578 → 3,822 | 3,641 → 2,907 | 1,835 → 1,329 | 229 → 158 | 2,511 → 1,473 |

A canyon edge is a pair with exactly one canyon cell, so it covers street ends and the edges of the canyon zone.

- **Open ground.** Steps more than 5 m from walls fall in every one of the 16 directions, for both speed and gust. The largest falls are at 247.5° (speed 495 → 181) and 270° (459 → 184), the two directions the [coverage measurement](CANYON_COVERAGE_RESULTS.md) found fully engage the southeast gaps.
- **Canyon edges.** Speed steps at canyon edges halve (3,014 → 1,467). The legacy gust lines along the southeast canyon edges at 247.5° are gone.
- **Wall rim.** The wall-adjacent row is unchanged for speed and 5 % lower for gust.
- **No new rims.** The closed loop is conservative per cell and the signed tangent agrees with the surrounding flow. Neither creates a new step at street ends.

**Field changes.**
- **Inside canyons.** The package changes speeds locally: |ΔU| reaches 3–5 m/s, with p99 0.5–1.9 m/s per direction. The pooled canyon mean falls from 1.70 to 1.36 m/s, slower in 12 directions.
- **Faster at 22.5°, 112.5° and 292.5°.** The canyon mean rises by 0.3–0.7 m/s. The along-street flow now follows the wind, as dtcc-sim shows, instead of opposing it, so the projection no longer cancels it. The same effect raises speed and gust along the northwest building at 90° and 270°.
- **Canyon mouths.** Small positive ΔU patches (≤ 1 m/s) appear where slower canyon flow is diverted. They are smooth, because the step counts above fall.
- **Gust increases outside canyons.** GEM rises by more than 1 m/s outside canyon cells (±2 cells) in at most 99 cells per direction. GEM falls by more than 1 m/s in up to 1,948 cells per direction.

**Comfort map.**

| | Legacy | Package |
|---|---|---|
| Frequent sitting | 3.86 % | 4.08 % |
| Occasional sitting | 71.92 % | 73.39 % |
| Standing | 23.46 % | 21.86 % |
| Walking+ | 0.76 % | 0.67 % |
| Unsafe | 0.15 % | 0.08 % |
| Class-boundary pairs | 9.40 % | 8.59 % |

- **Changed cells.** 2,741 cells (6.7 %) change class, of which 2,002 lie within 3 m and 2,403 within 10 m of a canyon cell in some direction.
- **Transitions.** Standing → occasional sitting (1,426) outnumbers the reverse (751). Walking → standing (58) outnumbers standing → walking (31).
- **Safety.** 39 cells change safety class.
- **Where.** The southeast gaps become calmer. The west street and the northwest corner become windier, from the signed tangent.

**Reading.** The package passes the product check: it adds no rims or streaks and removes about half of the canyon-made steps. This is a smoothness result. The class changes come from speed. Phase 0 trusts dtcc-sim for flow direction, not for speed, so whether the calmer canyons are more correct is for phase 2 (AIJ D and E speeds). For scale, `canyon_end_fade` was held to at most 10 % mean-only class change (its gate S3). The 6.7 % here counts gust-based classes, so it is not the same metric, and no gate was declared for this check.

## Cost and threading

2026-12-18. Script: [`cost_check.py`](../dtcc-sim-comparison/cost_check.py). Outputs: `dtcc-sim-comparison/output/cost-check/{case}-{arm}.json` and `report.txt`.

**Setup.**
- Each (case, arm) runs in its own process on the same build (identity `457d79f0…`), on an M4 Pro with 14 cores and 48 GB.
- Cases:
  - the demo comfort model (34.1 M cells, 1 m), solved as a comfort worker does (one plane) at 247.5°, 67.5°, 270° and 0°;
  - AIJ D at 1 m (18.8 M cells, 3 angles);
  - dense E (the `after` state, 2 m, 1.8 M cells, 16 directions), as volume runs.
- **Phase 1:** every direction runs once at the default 14 threads. The reported peak is the process high-water mark (`ru_maxrss`) above the resident memory of the prepared model, which is one runner's working set.
- **Phase 2:** each direction runs again at 14 threads and with one OpenMP thread, using `omp_set_num_threads` on the extension's own libomp. The full fields are then compared.

**Memory per worker:**

| Case | Prepared model | Working set legacy → package | Per worker | Most loops in one run |
|---|---|---|---|---|
| Demo, 1 m | 5.45 GiB | 1.225 → 1.460 GiB | **+240 MiB** | 0.81 M (247.5°) |
| D, 1 m | 1.70 GiB | 2.314 → 2.643 GiB | **+336 MiB** | 0.53 M (0°) |
| Dense E, 2 m | 0.50 GiB | 0.433 → 0.432 GiB | none measurable | 8.8 k |

- **Where it goes.** The overhead is transient, inside `canyon_circulation::apply`. It comes from the node-based containers (`std::map` edges, `std::set` cells, `std::map` increments), about 300–650 B per loop. It does not change the prepared model, which is identical in both arms.
- **Full screen.** The demo comfort screen with 4 workers × 3 threads (`DTCC_QES_COMFORT_WORKERS=4`, `DTCC_QES_COMFORT_THREADS=3`) has:
  - peak footprint 8.34 → 8.76 GB (+0.42 GB, +5 %);
  - maximum RSS 10.48 → 11.21 GB;
  - time 68.5 → 69.7 s.

  The workers do not reach their largest direction at the same moment, so the screen pays less than 4 × 240 MiB.
- **Worker budget.** `_WORKER_BYTES_PER_CELL = 48` gives 1.52 GiB per worker on the demo. The working sets above (legacy 1.23 GiB, package 1.46 GiB) are measured on the main runner, so they are not exactly a clone's cost, but the package's comes within 4 % of the budget. The 4-worker screen used 8.8 GB of 48 GB, so nothing is at risk on this machine. On a smaller machine the budget may allow one worker too many. If the budget is revisited, raise it to about 55 B/cell for the package, or shrink the containers.

**Time:**
- On the demo, the module takes 1.24, 0.52, 0.45 and 0.22 s per direction (0.15–1.58 s over all 16, from the comfort check). That is up to 19 % of a 6.6 s run at 247.5° and about 2 % over the screen.
- On D at 1 m it takes 0.38–0.54 s, and on dense E at most 0.009 s.
- The module is serial, so its share grows with the thread count.

**Serial against OpenMP.**
- The velocity, the turbulence stress, the circulation statistics and the iteration counts are **bit-identical** between 14 threads and 1 thread, in every direction of all three cases and in both arms.
- Rerunning after other directions also reproduces the first run bit for bit.
- The 4-worker screens reproduce the comfort check's speed, gust, comfort and safety planes exactly.
- Serial solves are 3–5× slower, which confirms the one-thread setting took effect.
- The `actual_threads` value in the solver record is not exported, so the thread count was read from the OpenMP runtime instead.

**Legacy path.**
- `collect` returns at once unless `closed_loop`, and the runner calls `apply` only when `canyonVortex == 1`. The legacy path therefore keeps one empty `std::map` per `WINDSGeneralData`.
- The prepared resident memory is the same in both arms: 5.45 vs 5.45 GiB on the demo, 1.71 vs 1.70 GiB on D.

## Tests

- `tests/test_canyon_package.py`: 24 tests. Fixtures in `tests/fixtures/reference/canyon_package/street_2m.{npz,json}`, generated by `dtcc-sim-comparison/canyon_fixtures.py` from the pinned prototype.
- `tests/test_parameterizations.py`: the reference payload, and the two opt-ins in `OPT_INS`.
- Full pytest: 1946 passed and 2 failed before the parameterization test update. That test is now fixed. The other failure, `test_network_demo_uses_current_dataset_request`, comes from the uncommitted edit to `demo/wind_dataset.py` (grid exceeds 10000 cells) and is unrelated.
- Native CTest: 67/67.

## Open items before phase 2

1. ~~Comfort product check~~: done, see below. No rims or streaks; the map changes are a speed question for phase 2.
2. ~~Memory per worker~~: done, see below. +240–340 MiB per worker on the 1 m grids, inside the current budget. Sorted vectors instead of the `std::map` containers would roughly halve it; this is optional.
3. The cancellation check inside long traversals is not wired. The module runs in at most 1.24 s per direction (demo, 247.5°). **Deferred (2026-12-18, your decision)** until a case shows it is needed. The fix would be deadline checks around `canyon_circulation::apply` in `wind_runner.cpp`.
4. ~~Serial against OpenMP~~: done, bit-identical.

## Reproduce

```sh
.venv/bin/python dtcc-sim-comparison/canyon_fixtures.py          # fixtures from the pinned prototype
.venv/bin/python -m pytest tests/test_canyon_package.py
cd dtcc-sim-comparison
../.venv/bin/python reference_check.py integrated                # phase 0 parity -> output/reference/integrated-parity.csv
../.venv/bin/python integrated_aij.py --validation-dir ../.worktrees/openfoam-slope/validation   # -> output/integrated-aij.csv
cd ..
.venv/bin/python dtcc-sim-comparison/comfort_check.py run legacy    # demo comfort, pinned weather
.venv/bin/python dtcc-sim-comparison/comfort_check.py run package
.venv/bin/python dtcc-sim-comparison/comfort_check.py analyse      # -> output/comfort-check/
for c in E-after D1 demo; do for a in legacy package; do
  .venv/bin/python dtcc-sim-comparison/cost_check.py run $c $a; done; done
.venv/bin/python dtcc-sim-comparison/cost_check.py report       # -> output/cost-check/report.txt
DTCC_QES_COMFORT_WORKERS=4 DTCC_QES_COMFORT_THREADS=3 /usr/bin/time -l \
  .venv/bin/python dtcc-sim-comparison/comfort_check.py run package --tag screen4
```
