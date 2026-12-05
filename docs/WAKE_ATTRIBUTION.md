# Near cavity and far wake attribution

The private research bridge now separates the velocity writes made by the
downwind near-cavity and far-wake branches of `PolygonWake.cpp`. The existing
eight stage names and calculation order are preserved. The stage named
`cavity` still means the separate **upwind** cavity model; the stage named
`wake` still follows the complete interleaved downwind operation.

This is observational instrumentation. It does not change physical defaults,
introduce a composition model or establish reference-field accuracy.

## Capture actual writes

Request `wake_attribution=True` through the existing private experiment packet,
with sampled physical cells. The usual `Session` and `StageSampler` supply the
exact contributors needed by canonical AIJ interpolation and nearest-fluid
fallback:

```python
from experiments.tools.session import Session
from experiments.tools.stage_sampling import StageSampler
from experiments.tools.wake_attribution import analyze_wake

sampler = StageSampler(args["probes"].xyz)
session = Session()
try:
    result = session.run(
        args, stages=True, stage_cells_factory=sampler,
        research={"wake_attribution": True, "wake_event_limit": 100_000},
    )
    stages = sampler.sample(result)
    attribution = analyze_wake(result, args["probes"].xyz)
finally:
    session.close()
```

Run from the repository root with `validation/` on `PYTHONPATH` when importing
these research helpers directly. No new dependencies are required.

Far-wake horizontal proposals are queued and committed after the immediate
near-cavity writes for each building. Far-wake branches also immediately reset
vertical velocity. The observer records those operations where they actually
occur; separating the original loop into two model passes would change the
calculation.

The packet `result.metadata["experiment"]["wake_attribution"]` contains:

| Field | Meaning |
| --- | --- |
| `initial_faces`, `final_faces` | Float32 face pairs, shape `(sampled_cells, 3, 2)`, immediately before and after all building wakes. |
| `indices` | Int64 event rows: family, operation, native building ID, polygon face ID, velocity component and native staggered face index. |
| `values` | Float32 event rows: proposal input, actual value before write, written value, downstream distance, local cavity length, canyon factor, incident roof u and v. |
| `families`, `operations` | Ordered labels for the integer codes; exported column names describe both arrays. |

Events follow the execution order of sampled velocity writes, including
repeated writes with no value change. Building IDs refer to the prepared native
buildings. Face indices use native ghost-inclusive dimensions; for the current
physical result, native nx/ny are `len(result.x)+1`/`len(result.y)+1` and physical
layer k maps to native k+1. Downstream distance and cavity length describe the
branch that generated the write, including vertical resets performed by a
horizontal branch. The recorded support is local to that write, not a complete
influence-volume snapshot.

For a deferred horizontal commit, `proposal_input` is the velocity read when
the proposal was calculated; `before` is the velocity present when the queued
proposal is committed. Their difference exposes intervening overwrites.
The packet covers accepted velocity writes at the requested faces. It does
not record rejected proposals or every cell-flag assignment.

## Reconstruct contributions

`analyze_wake` replays the face ledger and requires every event's preceding
value to match exactly. It recomputes the native float32 centered velocity
after each write and assigns that change to the appropriate family. This
includes centering-roundoff effects and immediate vertical resets.

The returned `cell_delta_velocity` has shape `(2, sampled_cells, 3)`.
Its family sum reproduces the existing wake-stage vector change. With probe
coordinates supplied, `probe_delta_velocity` has shape `(2, probes, 3)` and
uses the canonical interpolation/fallback sampler. The helper checks matching
methods and telescoping within 1e-12 m/s. It also reports counts of vertical
resets, deferred commits and deferred commits with changed inputs.

These are contributions along the actual sequential calculation. They are not
independent causal effects. In particular, vector contributions do not supply
additive scalar-speed contributions: taking their separate norms and adding
them is invalid. The ordered face ledger remains available for later scalar
trajectory analysis. No two synthetic near/far stage fields are introduced.

`experiments.tools.wake_trajectory.analyze_trajectory` now performs that
ordered scalar analysis at canonical receptors. It records each change in
the speed norm after an actual vector write, with building/family/category
partitions and explicit overlapping diagnostic subsets. These scalar
increments telescope along the executed calculation; they are not independent
causal effects. See the [paired Case E findings](../experiments/E2_NEAR_FAR_REPORT.md)
and `experiments/analyze_e2_composition.py` for the frozen before/after analysis.

## Bounds and state cleanup

The observer is disabled by default and allocates no event buffers in ordinary
runs. Enabled storage is restricted to sampled faces, with an explicit event
ceiling and conservative memory check against `export_limit_bytes`, including
the binding transfer. Empty sample lists, zero event limits, memory-limit
breaches and exhausted event capacity fail explicitly. Partial ledgers are
never returned as complete attribution. Solve-scope cleanup removes the
observer on success or exception, allowing subsequent solves to use the runner.

The common research writer stores ledger arrays in its compressed NPZ output,
with schema, column names and counts in JSON. This avoids expanding event
arrays into the metadata record.

## Run the bounded checks

Rebuild after C++ changes, then run the default four mechanism checks:

```sh
uv sync --frozen --all-groups --reinstall-package dtcc-qes
uv run --no-sync python experiments/run_wake_attribution.py \
  --output-name my-wake-observations
```

Add `--localized-city` for E-after WSW, including the previously identified
world point (201, 59, 0.5) m. Use `--case E-after-WSW` to run that check alone.
`--pre-change DIRECTORY` compares the four small fixtures with separately saved
pre-change fields, faces and stages. `--city-parent-field FILE.npy` optionally
checks the city field against its frozen original-parent field. Output names
must be fresh; existing evidence is preserved.

The completed implementation checks establish:

- All physical-cell wake writes replay exactly on blocked, stretched-grid,
  overlapping-building and high-rise fixtures. On/off final fields and exported
  initial/final face fields agree bitwise.
- All four small fixtures reproduce separately saved pre-change native fields,
  flags, initial/final faces and stage samples bitwise.
- Canonical non-centered and near-wall fallback contributions telescope; a
  corrupted preceding event value is rejected.
- Wind and turbulence fields agree bitwise with observation enabled/disabled;
  event/memory failures leave subsequent runner results unchanged.
- The E-after WSW sampled ledger has 15,595 writes: 10,426 near-cavity and 5,169
  far-wake. It includes 2,393 deferred commits, of which 1,704 have a different
  value at commit time than at proposal evaluation. All 81 probes, including
  the added diagnostic point, have reconstructable vector attribution.

Evidence is in `experiments/wake_attribution/output/`. The initial
`observational-v1` completed all four mechanism pairs and then stopped before
the city solve because the AIJ probe fixture is immutable. That attempt remains
archived; the corrected city adapter creates an augmented probe object.
`localized-v2` additionally verifies city wind/turbulence on/off parity;
`localized-parent-v3` uses the no-turbulence E2 parent settings for historical
full-field comparison. These fixed-work parity checks do not claim iterative
convergence or improved physical accuracy.

Repository verification passed 1,830 tests with 50 skips. The additional probe
adapter regression and all 106 validation tests passed separately. The native
no-I/O/no-console/no-termination symbol audit passed on all 11 inputs.
