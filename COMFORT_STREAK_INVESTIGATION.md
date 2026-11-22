# Comfort map streaks — investigation

2026-11-22. Case: `demo/wind_comfort_dataset.py` at 1 m, Lawson 2019 (City of London),
bounds (319845, 6397785, 320095, 6398035), Open-Meteo ERA5 2025-10 to 2026-10, 16 directions,
build 0.1.0b7 (`main` 82fa233), default `Parameterizations()` (wake=2), default `Turbulence()`.

## Symptom

Thin (1–2 cell) straight lines of a worse comfort class cross large areas of a better
class, at many angles. Conventional CFD comfort maps do not show this pattern.

## Conclusion

The streaks come from the **GEM**, not the mean speed. They are **σ_u ridges** that the
algebraic mixing-length turbulence model produces wherever the mean field has a
**step discontinuity**. The steps come from the empirical (Röckle-type) building zones in
the initial field, which the mass-consistent projection keeps.

The chain:

1. `PolygonWake.cpp` (wake code 2) writes the far wake and cavity into `u0`/`v0` as
   piecewise zones. The lateral edges of each face's wake strip run straight downwind for up
   to `3·Lr`, and the ends of the far-wake and cavity ellipses are sharp. Across those edges
   the speed jumps by up to a few m/s within one cell.
2. The SOR projection adds only an irrotational correction (the gradient of a smooth λ), so
   these tangential steps survive into the final field.
3. `TURBGeneralData.cpp` takes the strain from 2-cell central differences, then
   ν_T = Lm²·√(2 SᵢⱼSᵢⱼ) and k = (ν_T / (c_Pope·Lm))². So σ_u ∝ Lm·ΔU/(2Δx) along a
   2-cell-wide line. The ridges reach the TKE cap (`turbUpperBound` = 20 u*², σ_u = 3.54 m/s
   at U_ref = 5 m/s), against a median of 0.5–0.9 m/s.
4. GEM = (U + 3σ_u)/1.85, so a ridge cell gains up to about +4.5 m/s of GEM. Exceedance sums
   over all 16 directions. Each direction draws its own set of straight lines along its wind
   direction, and together they form the network of streaks at multiples of 22.5°.

## Evidence

All numbers are from per-direction planes captured by re-running the demo and intercepting
`comfort.assess`. Scripts and figures are in the session scratchpad (`streaks/`).

| Check | Result |
|---|---|
| Comfort from the mean only (no GEM) | Smooth map, **no streaks**; class counts [4290, 33470, 3162, 16, 0] |
| Comfort from GEM only | Streaks fully present; same pattern as mean+GEM |
| σ_u against the horizontal \|∇U\| of the 1.5 m plane | Corr 0.67–0.78 (directions 180, 247.5, 270). The ridges sit on the straight lateral wake edges and the ellipse ends |
| Ridge cells per direction (σ_u − its 5×5 median > 0.5 m/s) | 5.5–7.5 % per direction; **31.8 % of the area lies on a ridge in at least one direction** |
| σ_u at the cap | 0.3–1.0 % of cells per direction; 6.6 % of cells in at least one direction |
| σ_u median-filtered 5×5 (diagnostic only), then GEM | Streaks disappear; classes ≥ "strolling" drop from 3373 to 244 cells |
| Grid dependence, 2 m against 1 m (same case) | σ_u p95 1.83 → 2.36 m/s. Share of cells with σ_u > 2 m/s in some direction 17.6 → 23.8 %. Published share ≥ "strolling" 5.7 → 13.3 %. **Refinement makes it worse**, the signature of a gradient taken across a discontinuity |
| `wake=3` (spreading erf far wake), 1 m | The long straight streaks disappear. Ridges remain only on the cavity ellipse boundaries near buildings |

Caveats on the `wake=3` row:

- Mean speeds are much lower (most of the map becomes "sitting"); see the earlier E1/C4 safety
  findings.
- The comfort pipeline samples `sample.streamwise_std` only. The wake turbulence
  `result.wake.tke` (k_w = 0.08 U_H² G) is **not** included, so the `wake=3` GEM here is
  incomplete. This row only shows that smoothing the far-wake edges removes the streaks. It
  is not a candidate comfort map.

Side note: my recomputed class counts differ from the published ones because the published
comfort uses the worst season (it needs `times`). I recomputed over all hours. This does not
affect the comparisons above, which all use the same recomputation.

## Where the steps come from

Speed steps between neighbouring fluid cells at 1.5 m (|ΔU| > 1 m/s at U_ref = 5 m/s) are
classified by the cell-flag pair on either side. Flags: 4 cavity, 5 far wake, 6 canyon,
9 sidewall, 1 plain fluid. "Initial" is after one fixed SOR iteration; "final" is the solved
field. Directions 247.5° and 270° are the most frequent.

| Flag pair | 247.5 initial | 247.5 final | 270 initial | 270 final |
|---|---|---|---|---|
| far wake \| far wake | 9.2 % | 8.8 % | 11.0 % | 11.5 % |
| far wake \| fluid | 7.4 % | 8.8 % | 9.8 % | 14.9 % |
| cavity \| far wake | < 4.8 % | 6.1 % | 5.9 % | 10.0 % |
| cavity \| cavity | 15.8 % | 6.3 % | 21.2 % | 7.7 % |
| cavity \| fluid | 4.8 % | < 5.4 % | 6.5 % | 9.0 % |
| canyon \| canyon, canyon \| cavity | 18.2 % | 19.1 % | 16.5 % | 16.6 % |
| sidewall \| sidewall | 11.6 % | 14.5 % | < 5.9 % | < 6.6 % |
| fluid \| fluid | 6.1 % | 5.4 % | 15.1 % | 10.7 % |
| total pairs with a step | 13796 | 9996 | 12613 | 7380 |

Cells marked "<" fell outside the top eight pairs; the value is that row's upper bound.

In the final field, the cavity and far-wake zones of `PolygonWake.cpp` own
the steps (about 30–35 % at 247.5°, 53 % at 270°). They also own the long straight streaks
across open ground. Street canyon and
sidewall own most of the rest; their edges sit close to buildings.

The code-2 constructs that make the far-wake and cavity steps:

- one downwind ray per face per half cell, each stopping on its own when it meets an obstacle
  (`break` on a solid cell, or no far wake at all when `canyon_factor < 1`);
- the downstream distance measured from each face's own wall, so a jagged lee facade gives
  seams between strips;
- the hard end of the far wake at x = 3·dn, where the deficit is still (1/3.1)^1.5 ≈ 0.18;
- the cavity–far-wake junction at x = dn, a jump of about 0.14·u;
- the last write winning where the cavities of neighbouring faces overlap.

## Secondary observation

The orange/red rims along building walls in the 1 m map are probably the same mechanism
(cell-scale strain next to walls plus the wall boundary condition), and they also sharpen with
refinement. Not investigated here.

## Fix directions (not implemented)

Ordered by how directly they address the cause. Any change in `src/qes_core` breaks policy
identity and needs re-qualification (`check_policy_compatibility.py`).

1. **Give the zone edges a physical shear-layer thickness in the initial field.** A real
   separated shear layer spreads at δ ≈ 0.1–0.2·x. Blend the lateral strip edges, the far-wake
   end and the cavity boundary over δ(x) (an erf, as `wake=3` already does for the far wake)
   instead of switching between zones in one cell. This fixes both the mean field and σ, and
   converges with the grid.
2. **Compute the strain for the mixing-length model on a scale that does not depend on the
   grid.** For example, filter the velocity over max(Lm, a fixed few metres) before
   differencing, or limit |S| by ΔU/δ. This touches turbulence (and GEM) only, so it is
   smaller, but it leaves the mean-field steps in place.
3. Capping σ_u/U at pedestrian height would only treat the symptom. Not recommended on its own.

Suggested acceptance test for any fix: on this case, the class distribution at 1 m and 2 m
should agree (refinement should not raise the share of cells rated "strolling" or worse).
Also keep the per-direction ridge share (σ_u above its 5×5 median by > 0.5 m/s) as a
regression metric. It is currently 5.5–7.5 %.
