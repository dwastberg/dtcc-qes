# Phase 5c: the signed tangent with the bound, results

2026-12-20. This is the campaign declared in the [plan](SKEWED_VORTEX_PLAN.md#phase-5c-the-signed-tangent-with-the-bound), on native identity `b788f119`. There is no new code.

**Runs:**

- **AIJ:** production, signed + bound, and signed alone, at 2 m and 1 m. All 276 runs converged.
- **dtcc-sim:** the 8 rerun cases with the same arms, added to [DTCC_SIM_RERUN_RESULTS.md](DTCC_SIM_RERUN_RESULTS.md)'s runs.

**Output:**

- `dtcc-sim-comparison/output/phase5c-gate/`;
- `dtcc-sim-comparison/output/rerun-current/`: `gap-direction.png`, `reference/`, and `demo/signed`, `demo/phase5c_signed_bound`.

## Mechanism checks

Both pass, bit-identical (`tests/test_canyon_package.py::test_signed_bound_reduces_to_one_part`):

- idealized street at 270°: equal to signed alone;
- at 180°: equal to the bound alone.

## Decision rule

| Item | Result |
|---|---|
| 1. AIJ: no harm on A–E (current gate) | **Pass**: no harm at either spacing. A and B are bitwise identical. C-2H |bias| per direction improves by 0.030; the pooled view's +0.038 is referred, as in phase 5b. |
| 2. Development benefit at both spacings | **Fail**: Δq −0.002 [−0.012, +0.009] at 2 m and −0.006 [−0.016, +0.005] at 1 m. Δ|bias| −0.004 at both. The operator check is consistent. |
| 3. dtcc-sim, 8 cases: robust direction loss in ≤ 5 % of resolved cells | **Pass**: 264 better, 2 worse (0.8 %), 604 unresolved |
| 4. dtcc-sim held-out cases | Open: not run |
| 5. Michelstadt | Open: no data |

**Signed + bound is not a default candidate.** It fails item 2. It stays an opt-in combination, and production stays the default.

## What each part does

**Direction against dtcc-sim** comes from the signed tangent. Signed alone gives 264 better and 1 worse. The bound adds no direction change.

| Street gaps, 1.75 m: sign agreement / median error | Production | Signed + bound | Phase 3 package |
|---|---|---|---|
| demo-270 | 26 % / 59° | 97 % / 13° | 96 % / 10° |
| street ±30 | 35 % / 113° | 99 % / 7° | 99 % / 5° |
| street +15 | 32 % / 75° | 99 % / 9° | 99 % / 9° |
| demo-225, demo-292.5, street +45 | as production | as production | as production |

At 10 m in demo-270, signed + bound has a 40° median error, against 10° for the phase 3 package. There the closed loop, not the tangent, removes the cross-street error. Over the whole demo plane, the p90 direction error at 1.75 / 5 / 10 m falls from 63° / 57° / 44° to 46° / 32° / 31°.

**Speed on AIJ** comes from the bound:

- D 0°: 30 → 34 hits.
- D 0° narrow streets: 0.654 → 0.508 U_H.
- C: q and R improve at every height; for example, R at 2H 0.199 → 0.268.

The signed tangent alone changes little:

- E loses 4–11 hits per state.
- D 45° floor-view hits fall from 29 to 26. In the 8 narrow-street probes, the mean speed rises from 0.126 to 0.380 U_H, against 0.341 measured, so mean-speed hits go from 1 to 6. This is the thermistor-floor effect described in [CASE_D45_EXCESS_DIAGNOSIS.md](CASE_D45_EXCESS_DIAGNOSIS.md).

**Cost:** time within 1 %; peak memory +0.3–0.4 GiB.

## What this leaves

The combination is the best-balanced arm so far:

- it has the direction fix in the canyons production treats;
- it has the speed cap in the streets it does not treat;
- it causes no AIJ harm under the current gate, and almost no robust direction loss against dtcc-sim.

It does not improve the AIJ hit rate. The decision rule requires that for a default, so it stays opt-in.

The remaining evidence that could change this is:

- the 10 held-out dtcc-sim runs (direction);
- Michelstadt (speed and direction).

Both need you: the runs, and the data access.

## Reproduce

```
PACKAGE_GATE_PHASE=5c .venv/bin/python dtcc-sim-comparison/package_gate.py campaign
PACKAGE_GATE_PHASE=5c .venv/bin/python dtcc-sim-comparison/package_gate.py report
.venv/bin/python dtcc-sim-comparison/rerun_current.py reference
.venv/bin/python dtcc-sim-comparison/rerun_current.py analyse
.venv/bin/python dtcc-sim-comparison/rerun_figure.py
```
