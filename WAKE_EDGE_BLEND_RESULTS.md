# Code-2 wake-edge blend validation

The primary treatment is `wake=2, wake_blend=0.072`. The control is the default code-2 wake at
`wake_blend=0`. Criteria and sensitivity coefficients were registered in the
[implementation plan](WAKE_EDGE_BLEND_PLAN.md). Results below use the AppleClang 17 Release
candidate, native identity `e1b8a2aa8d0b5fcade522b647dade219b77d22a7ec4d2e32f55f082340c92ead`.

## Native and solved-field controls

| Gate | Result at 1 m and 0.5 m | Outcome |
|---|---|---|
| Peak far-wake lateral gradient before projection | Default 0.79905 → 1.41029 s⁻¹. Blended 0.19266 → 0.19354 s⁻¹. Fine/coarse ratios 1.765 and 1.005. | Pass |
| Peak far-wake lateral gradient after convergence | Default 0.77487 → 1.36698 s⁻¹. Blended 0.19768 → 0.20041 s⁻¹. Fine/coarse ratios 1.764 and 1.014, against limits ≥1.6 and ≤1.25. | Pass |
| Lateral deficit integral at 30 m | Blended vs tiny positive spread differs by 0.13% at each spacing (limit 3%). At 1 m the integrals are 27.418, 27.213 and 27.249 m for default, tiny and primary. At 0.5 m they are 27.285, 27.203 and 27.239 m. | Pass |
| Centreline speed from 1.2 to 2.4 local cavity lengths | Maximum blended vs tiny-spread deviation is 0.08835 and 0.08833 times inflow. Limit 0.01. Tiny-spread vs legacy deviations are below 0.0001. | **Fail** |
| Downstream recovery | Maximum adjacent horizontal step is 0.00660 and 0.00336 times inflow, against a 0.03 limit. The taper also restores a nonzero incoming vertical wind. | Pass |
| Geometry, rotation and component handling | Courtyard/notch, protected faces, outflow, low/tall obstacle controls including rotated probes, 22.5°/45° profiles and high-rise vertical velocity checks. | Pass |
| Parallel reproducibility | Identical face arrays and flags for one and four threads on the obstacle pair, including repeated four-thread runs. | Pass |
| Disabled option and default identity | 509 cases per backend/team and 5,508 records per comparison. Serial and OpenMP with 1, 2, 4 and 8 threads match the parent. Cross-backend and team comparisons also pass. | Pass |
| Default pedestrian-v1 requalification | 21 of 24 frozen S7 workers match. The same three `val_mixed_195` workers differ on the parent and candidate. All 24 match the current parent on fields, diagnostics and assessed control history. Production eligibility remains unqualified. | **Fail** |

The highest far-wake gradients use the predeclared 40–60 m transect behind the lee wall at
1.5 m height. In the wider 10–60 m diagnostic window the solved peaks are 2.54756 → 3.13074 s⁻¹
for the control and 0.62866 → 0.64761 s⁻¹ for the primary.

The centreline failure follows from the specified blur. At global x = 205 m on the 30 m wide fixture,
σ is 8.28 m and 7.0% of the Gaussian lies outside the building silhouette. The strips near the sides
also have a shorter cavity length and a weaker far-wake deficit. Direct numerical integration yields
a centreline speed of 0.83524 times inflow. The implementation gives 0.83552 and 0.83531 at the two
resolutions, compared with 0.74712 and 0.74697 for legacy code 2. The solver thus receives a
shallower centreline deficit even as the lateral integral stays close to the control.
[Centreline profiles](docs/data/wake-edge-blend/centreline.csv)

The default identity comparison permits the declared implementation hash and the added zero-valued
model metadata. Numerical arrays, work and decisions compare bitwise. For the frozen policy comparison,
only isolated copies were qualified with their own hash. All discrepancies are recorded per worker.
[Default identity](docs/data/wake-edge-blend/default-identity.json) · [Policy results](docs/data/wake-edge-blend/policy.json)
