# Wind comfort: 67.5° non-convergence investigation

Reproduced on 2026-11-16 using the demo bounds
`(319845, 6397785, 320095, 6398035)`, LM geometry, 1 m resolution,
City of London pedestrian layers and turbulence, and the default 5 m/s log
profile. The prepared domain has 570 × 570 × 105 cells and 116 buildings.
Both precisions used the same prepared geometry and direction; weather is
irrelevant to the directional solve and was not fetched.

## Result

The float32 reproduction exactly matches the reported maximum divergence
`0.000972636046110649 s^-1` and remaining-velocity estimate
`0.013490188277800713` at 20,000 iterations. This happens even when 67.5° is
solved first, excluding dependence on the earlier three directions for this failure.

| Arithmetic | Iterations | Termination | Final relative estimate |
|---|---:|---|---:|
| float32 | 20,000 | iteration_limit | 0.0134902 |
| float64 | 575 | velocity_estimate | 0.0007764 |

The maximum absolute speed difference on the entire sampled 1.5 m plane
between those fields is **0.000859546 m/s**, or **0.000171909 of reference
speed**. This is below the requested 0.001 relative tolerance. This comparison
uses a float64 solve at the normal tolerance, not a tightly converged exact
reference, and does not establish full-volume error or physical model accuracy.

## Cause

The SOR relaxation is 1.972. In float32 the velocity-change history reaches a
rounding plateau. Over iterations 5,000–20,000, change/floor ranges from 0.993
 to 1.545, with median 1.155. It does not decay with continued iteration.

The rule in `src/qes_core/solver/solver.cpp` uses the larger of two recent
block-change ratios, clips it to 0.99, then estimates remaining error as
`2 * change * r / (1-r)`. At the final check the measured ratio is 1.04348,
so the clipped ratio amplifies the tiny block change by 198:

- relative block change: 0.0000681323 (0.000340661 m/s);
- estimated rounding floor: 0.0000614579;
- extrapolated remaining change: 0.0134902.

Neither stopping route gets its required two consecutive passes: the estimate
passes only at 600, 700 and 3,925 iterations; the floor passes only at 1,200,
2,875 and 14,825. The extrapolation treats rounding noise as slow contraction.
Float64 avoids this plateau and stops normally.

This is strong evidence of a **stopping-rule robustness defect**, not a
67.5° indexing error or evidence that the computed wind is diverging. Different
directions change the right-hand side, parameterized wind and multiplier
magnitudes, so their rounding behavior and proximity to the floor differ.
The maximum divergence printed in the log is not the stopping criterion and
cannot be compared directly with the dimensionless velocity estimate.

## Changes and follow-up

The comfort dataset had explicitly selected `Solver(raise_on_failure=True)`.
It now uses the normal warning behavior, keeps every direction's available
field, records a direction-specific context warning and leaves
`health.solver_converged=False`. Genuine solve exceptions still abort and
release the model. Explicit strict failure handling remains available in the
lower-level wind API.

No numerical thresholds were changed. The stagnation candidate from
`STOP_RULE_STALL_INVESTIGATION.md` (eight checks without a new minimum and
change within twice the floor) would stop this recorded history at iteration
1,050. That is a candidate, not a validated fix: compare that earlier field
with a tight float64 reference, include other directions and grids, and rerun
the existing stop-rule qualification before changing native behavior.

The two-criterion regression test forces the fourth native solve to hit its
iteration limit, then checks that all 16 directions finish, warnings and
non-convergence survive serialization, and the model closes. The focused
comfort-dataset and solver-stop-rule suites passed: **113 tests**.

Evidence: [float32 history](../tests/fixtures/reference/stop-rule/wind-comfort-demo-float32.json),
[float64 history](data/wind-comfort-convergence/float64.json), and
[reproduction script](data/wind-comfort-convergence/reproduce.py).
The script fetches live geometry, runs only the diagnostic direction in both
precisions and overwrites those two evidence files when rerun.
