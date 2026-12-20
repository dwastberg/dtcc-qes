# Phase 5b AIJ campaign: results

2026-12-20. This is the campaign declared in the [plan](SKEWED_VORTEX_PLAN.md#phase-5b-the-along-street-profile-as-an-upper-bound), run on the [implemented build](SKEWED_VORTEX_PHASE5B_IMPLEMENTATION.md) (native identity `b788f119`):

- production and bound (`street_axis_v1` + `mw_cap_v1`) × 2 m and 1 m × 46 runs = 184 runs, all converged;
- converged settings and the revised gates plus the operator check.

Script: `PACKAGE_GATE_PHASE=5b package_gate.py`. Output: `dtcc-sim-comparison/output/phase5b-gate/`.

## Verdict under the declared rules: FAIL

- **Harm:** |bias| on held-out C-2H at both spacings, in the mean-speed and √(|U|² + 2k) rows: +0.038 to +0.041, against a margin of 0.02. No other harm. A and B are bitwise identical.
- **Benefit:**
  - 2 m fails: Δq +0.007 [−0.001, +0.016].
  - 1 m passes on the floor view (Δq +0.006 [+0.001, +0.012], Δ|bias| −0.004) but fails on √(|U|² + 2k) (Δq +0.002 [−0.003, +0.008]). That is **operator-dependent**, which by the rule is referred.

The bound is therefore not a default candidate. Production stays the default, and no constant is revised.

## What the bound did

The phase 5 failure mode is gone:

- **E is unchanged:** hits 251 → 253 before and 474 → 472 after at 2 m; bias +0.208 → +0.207.
- **No probe is faster.**
- **Cost:** +1 % (2 m) and +3 % (1 m) total time; peak memory +0.1–0.2 GiB.

Where the wind runs along streets, it removes much of the over-speed:

| | Production | Bound |
|---|---|---|
| D 0°, 2 m: hits / R / bias | 30 / 0.640 / +0.094 | 34 / 0.694 / +0.073 |
| D 0°, 8 narrow-street probes, mean speed (measured 0.323) | 0.654 | 0.508 |
| D 22.5° and 45° | 32, 29 hits | 31, 30 hits (unchanged within ±1) |
| C 0°, bias at 0H / 1H / 2H (2 m) | +0.156 / +0.226 / +0.148 | +0.108 / +0.106 / +0.041 |
| C 22.5°, bias | −0.016 / −0.054 / −0.183 | −0.028 / −0.066 / −0.194 |
| C 45°, bias | −0.132 / −0.295 / −0.360 | −0.132 / −0.295 / −0.362 |
| C, q and R (2 m), 0H / 1H / 2H | q 0.358 / 0.306 / 0.300; R 0.528 / 0.401 / 0.199 | q 0.389 / 0.367 / 0.317; R 0.526 / 0.435 / 0.271 |

C's q and R improve at every height. The improvements are significant on R at 2H (+0.076 [+0.062, +0.091]) and on q at 2H at 1 m.

## Why |bias| is flagged

`gates._abs_bias` is |mean(simulated − measured)| over every point **and every angle together**. In C-2H, production's 0° over-speed (+0.148) partly cancels its 22.5° and 45° under-speed (−0.183, −0.360), giving a pooled −0.132. The bound removes most of the 0° error (+0.148 → +0.041) and leaves 45° as it was, so the cancellation goes and the pooled bias becomes −0.172. Taking the mean of |bias| per angle (not gated, for information), every C height improves: 0.101 → 0.089 (0H), 0.192 → 0.156 (1H), 0.230 → 0.199 (2H).

Of the points the bound changes by more than 0.01 at C-2H (2 m), 101 were too fast and were slowed, 66 were already too slow and were slowed (by 0.041 on average), and 18 were sped up. So part of the 22.5° change is a real, small loss in streets where QES was already slow.

This has the same structure as the D 45° thermistor-floor artifact (CASE_D45_EXCESS_DIAGNOSIS.md): a gate statistic that rewards errors cancelling each other. It is a defect in the gate, not in the model. Under the physics-first rules, though, the gate is not changed after a result to rescue a candidate. Whether to judge bias per angle in future gates is your decision. If you adopt that, it applies forward only, like the operator check.

## What this leaves

- **Production stays the default.** `mw_cap_v1` stays an opt-in experimental setting.
- **If the gate is revised for future campaigns**, bias per angle with the pooled view kept as a referred second view, the bound would need a fresh declaration and a fresh held-out judgement. That cannot come from C, which has now been seen twice. It would have to come from Michelstadt ([harness plan](MICHELSTADT_HARNESS_PLAN.md)) and the dtcc-sim held-out runs.
- **If the gate stays**, the bound is closed.

## Decision 2026-12-20: bias per direction in future gates

You decided that future gates judge |bias| per direction: the mean over directions of |mean bias| in each direction. The pooled |bias| is kept as a second view, and a disagreement between the two views is referred to you (`gates.bias_view_check`). This is implemented in `aij/gates.py` and reported by `package_gate.py`; tests are in `tests/test_gates.py` and the rule is described in docs/validation.md. It applies forward only: the declared verdict above stands, and the phase 3 and phase 5 verdicts stand as recorded.

For information, these same runs under the new gate give the following. This is not a verdict, and the report under the declared gate is kept in `output/phase5b-gate/declared-gate/`.

- **Harm:** none. C-2H |bias| per direction changes by −0.030 [−0.033, −0.026] (improves) at both spacings. The pooled view's +0.038 is now a referred, bias-view-dependent difference.
- **Benefit:**
  - 2 m fails: Δq +0.007 [−0.001, +0.016].
  - 1 m passes on the floor view (Δq +0.006 [+0.001, +0.012], Δ|bias| −0.003 [−0.005, −0.002]) but remains operator-dependent.

So even under the new gate, the bound would not meet the AIJ part of the phase 5b decision, which requires the benefit at both spacings. A default would need a fresh declaration. It would be judged on Michelstadt and the dtcc-sim held-out runs, and AIJ C, seen twice now, would be harm-only.

## Reproduce

```
PACKAGE_GATE_PHASE=5b .venv/bin/python dtcc-sim-comparison/package_gate.py campaign
PACKAGE_GATE_PHASE=5b .venv/bin/python dtcc-sim-comparison/package_gate.py report
```
