# Street-canyon package: end-to-end review

2026-12-21. Scope: `main...feature/canyon-package` (ffba185, 96feca1). That covers the experimental selections
`canyon_vortex`, `along_street_projection`, `canyon_search` and `along_street_profile`, end to end: Python
validation and payloads (`parameterizations.py`), metadata (`_assembly.py`), bindings, `ModelSettings` → `ModelInputs`,
native validation (`WindModelInputs.h`), policy and contract exclusions, `StreetCanyon.cpp`, `PolygonWake.cpp`
(`normalWakeLength`), `AlongStreetProfile.h`, `CanyonCirculation.*`, `WINDSGeneralData.*` and `wind_runner.cpp`.

## Verdict

The design is sound and the plumbing is complete: every setting is validated identically in Python and natively,
excluded from `pedestrian-v1` and the research canyon contract, carried through payloads (old payloads read as
`legacy`) and reported in metadata. The review found one real bug, in `mw_cap_v1`'s failure path, and fixed it. It also
fixed three smaller design issues. All of the fixes change no result of a successful solve.

## Fixed

1. **Bug: `mw_cap_v1` state leaked into the next condition after a failed solve.** The two-pass capped stage keeps
   scratch state on `WINDSGeneralData`: `canyonPass`, `canyonWrittenU/V`, the snapshot and the candidate maps
   `canyonBoundU/V`. It released that state only on the success path. A pass that throws leaves partial candidates
   behind, and the next solve on the same runner then writes them into `u0/v0`: `emplace` keeps a stale entry unless
   the new one is smaller, and stale faces the new search never visits are applied as they are. A throw can come from
   the canyon decision trace reaching its limit, for one. Reproduced: a trace stopped mid-pass-2 at 180°, followed by a
   normal solve at 270° (or 200° → 160°), differed from a fresh runner by up to **5.0 m/s**. Fix: a scope guard in
   `applyParametrizations` now releases the state on every exit, and the stage clears the maps on entry. Regression
   test: `test_bound_failure_does_not_leak_into_the_next_condition`.
2. **Redundant full-field copies in `mw_cap_v1`.** `canyonSnapshotU/V` copied `u0/v0` between the passes. Pass 2 writes
   neither field (its writes go only to the candidate maps; w and flags are skipped), so it now reads `u0/v0`
   directly. This saves two float fields of transient memory that the worker memory budget does not count. The
   result is bit-identical: the bound tests compare with `array_equal`.
3. **Flat-ground check for `closed_loop_v1`.** The check ran in `canyon_circulation::apply`, after every building
   model, and only when a canyon was found. So a run on terrain without canyons passed, and one with canyons failed
   late. Its message also named `along_street_projection`, which never needs flat ground. The check now runs up front
   in `applyParametrizations`, as the one for `canyon_search`/`along_street_profile` does, and the message is
   `canyon_vortex=closed_loop_v1 requires flat ground`. On main all ground is flat, so this matters only once terrain
   lands.
4. **Trace accuracy.** The `search_begin` canyon-decision event logged the legacy `Lr` as the search reach. With
   `street_axis_v1` the search uses `normalWakeLength`, so the event now logs `reach`. Nothing changes for legacy.

Native identity: `b788f119…` → `1a918c644337a1b28ffb05673e1392ca1ddda5b5d520d36f444e71961abb5f66` (CHANGELOG
updated). The phase 5/5b/5c campaign results recorded on `b788f119` stay valid, because no successful solve changes.

## Verified, no change needed

- **Circulation index arithmetic** (`CanyonCirculation.cpp`). The face and cell strides (`nx` against `nx-1`), the
  curl signs, the lower-partner and stencil filter, the limiter's vertical distances (`dz[k-1]` below, `dz[k]` above),
  and the conservation check's scaling all agree with `solver/mass_diagnostics.h`.
- **Robustness fuzz**: 9 random districts (rotated boxes, L- and U-shapes, 6–40 m tall) × 16 directions × 10 option
  combinations at 2 m, on uniform and stretched vertical grids, gave **0 failures** and no non-finite values. The
  stored-increment divergence was at most 6.2e-7 s⁻¹ against the 1e-5 check. On the fixed build, a 1 m pass
  (2 districts, 300 × 300 × 100 cells, same directions and combinations) also gave 0 failures, with divergence at
  most 1.0e-6 s⁻¹.
- **Tests on the fixed build**: `test_canyon_package.py` 41/41 (including the new regression test and the bit-exact
  prototype and bound fixtures), the full pytest suite 1973 passed / 1 failed, and CTest 67/67. The one failure,
  `test_network_demo_uses_current_dataset_request`, also fails without this change. It comes from the demo on main
  (b9b45ac), whose grid exceeds the 10000-cell limit.
- **The Wang / Maison profile** (`AlongStreetProfile.h`). Against SciPy the I0/K0 approximations are within 4.6e-7
  relative, the factor within 2e-8. The boundary values u(z0)=0 and u(H)=1 are exact, and the profile tends
  continuously to the log profile as φ → 45°.
- **Lifecycle**: circulation edges are cleared before each condition and in `SolveScope`, so clones, retries, plane
  output, both precisions and MGCG are covered by `test_solver_lifecycle`.

## Notes, not changed

- **Conservation threshold.** The 1e-5 s⁻¹ check is absolute. Float rounding of the stored field contributes about
  ulp(|u|)/dx. That stays under 1e-5 for dx ≥ 0.25 m and |u| ≤ 30 m/s (`max_velmag` rejects faster reference
  speeds), so a spurious throw is not reachable on realistic grids. If sub-0.25 m grids are ever used, make the
  threshold relative to |u|/dx.
- **Bessel overflow.** `factor()` would overflow (I0 = inf, giving 0·inf) for aspect ratios H/W above about 450.
  W is clamped to at least one grid spacing, so this needs a gap under a metre between two towers over 200 m tall.
  It is unreachable in practice.
- **"Faces normal to the wind keep the legacy search exactly"** holds for the default `rooftop=1`. With `rooftop=2`,
  `prepareWake` raises the legacy wake height for the rooftop shell, while `normalWakeLength` uses `height_eff`, so
  the reach differs.
- **Scale.** `closed_loop_v1` keeps per-face `std::map`/`std::set` state, about 100 bytes per canyon face. That is
  fine for districts, but it would reach hundreds of MB on a city-wide 2 m grid. A flat vector keyed by face would
  be needed before any default use.
- In `mw_cap_v1`, each canyon-decision trace records pass-2 events after pass-1 events for the same buildings;
  consumers should split them on the first `bound` event.
