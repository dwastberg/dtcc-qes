# Wake-edge fix — second investigation

2026-12-03. Follow-up to `COMFORT_STREAK_INVESTIGATION.md` and `WAKE_EDGE_BLEND_RESULTS.md`
(both on `develop`). Case: `demo/wind_comfort_dataset.py`, Lawson 2019, `fixed_8m` gusts,
weather window pinned to 2025-11-01 – 2026-11-01, 16 directions, `main` c7ea696.
Prototype: `WAKE_EDGE_FIX_PROTOTYPE.patch` (applies to c7ea696; opt-in through the
environment variables `QES_PROTO_SLD`, `QES_PROTO_SLD_FLOOR` and `QES_PROTO_ONESIDED`;
nothing on `main` changed).

## Conclusion

**The comfort-map defects have three separate causes. `wake_blend` addressed one of them,
and only for one parameterization, and its gate set measured mostly another.**

1. **Hard zone edges across open ground (the wedges and streaks).** A wake-edge fix belongs
   here. A field-level *shear-layer diffusion* of the composed parameterization perturbation
   (below) removes 55–85 % of the speed jumps more than 5 m from walls. It keeps the
   isolated-building centreline within 0.013 U and makes the far-wake edge gradient
   grid-converged (1 m/2 m ratio 1.08, control 1.72). It does better than `wake_blend` on
   the centreline, which was `wake_blend`'s failed native gate. It covers every zone type
   and the overlaps between buildings, not only the code-2 far wake and cavity.
2. **The wall rim of high gust speed.** This dominates the walking-or-worse share and the
   1 m vs 2 m grid dependence: 6.8 of 9.1 % walking-or-worse cells at 1 m lie within 1.5 m
   of a wall. Away from walls σ_u is identical at 1 m and 2 m (median 0.87, p95 1.02 m/s).
   In the wall-adjacent row it is 1.95 m/s at 1 m and 1.14 m/s at 2 m, 1.7 times the local
   mean speed. No wake-edge fix can remove this. The S2 grid-dependence gate that
   `wake_blend` failed was mostly measuring this rim. **Mechanism found and fixed in the
   prototype** (section "Fix 2"): stair-step walls of buildings rotated to the grid give a
   cell-scale strain, and `fixed_8m` falls back to that local strain at every wall. A
   one-sided 8 m span at walls makes the wall row grid-converged and the same for aligned
   and rotated walls. Walking+ falls from 9.06 to 0.94 % at 1 m and the 1 m/2 m gap from
   5.12 to 0.67 pp. Mean wind is bitwise unchanged.
3. ~~Directional discretization.~~ **Out of scope (user decision, 2026-12-03).** 16 directions
   work in other wind tools and must work here. A 48-direction test changed 15.5 % of
   classes, which shows how sharp the per-direction fields still are. It is a symptom of
   causes 1 and 2, not a separate fix.

Recommendation: implement fix 2 first. It is small, changes turbulence only, and removes
most of the map defects. Then build fix 1 as a field-level shear-layer diffusion that
replaces `wake_blend`. More directions are not pursued. AIJ validation has not been run for
fix 1; it is the main open risk (section "Gates"). Fix 2 cannot change the AIJ mean-speed
scores (mean wind is unchanged); its gust magnitudes remain unvalidated, as before.

## Fix 1 implemented: `edge_diffusion` (2026-12-03, uncommitted on main)

Fix 2 is on main (091e7c1). Fix 1 is implemented as `Parameterizations(edge_diffusion=c,
edge_diffusion_floor=f)` in `src/qes_core/winds/EdgeDiffusion.{h,cpp}`; the full method and tables
are in `docs/edge-diffusion.md`. Tests: `tests/test_edge_diffusion.py`.

**Two design changes from the prototype**, made after an isolated-building mechanism check and
before any city score:

1. *Age by first arrival.* Beside a wall parallel to the wind the prototype's narrow cone never
   saw the building, so s hit the 150 m cap and σ = 10.8 m. The age is now the first arrival of a
   layer that spreads across the wind at tan α = 2c: max(ξ, |η| / tan α), the smallest over all
   solids. Beside a wall this gives σ = d / 2. Same constant, no new one.
2. *Mirror instead of truncation at solids.* Truncating and renormalizing the kernel at a wall
   biased wall-near faces towards the far side and left a fast ridge in the row next to the slow
   sidewall zone (initial u 2.84 m/s between 0.75 and 2.28). Samples past a solid are now taken at
   their mirror image (no flux). The profile beside the wall is monotone (test).

Production matches the prototype on the far wake (1 m centreline row identical to 0.001).

**Gates (predeclared above), primary c = 0.072:**

| Gate | Result | |
|---|---|---|
| G1 centreline within 0.02 U, 1.2–2.4 cavity lengths | 0.036 (2 m), 0.037 (1 m), at 2.4 L_r | **fail** |
| G2 edge gradient 1 m / 2 m ≤ 1.25 | 1.07 (control 1.71) | pass |
| G3 open-ground jumps −50 % at 247.5° and 270° | −63 % and −32 % | **fail** (270°) |
| G4 mean-only class change ≤ 10 % | 6.3 % | pass |
| G5 AIJ | not run | — |
| G6 1 m assessment cost ≤ +15 % | +25 % (64.3 → 80.5 s, three pairs) | **fail** |

Other arms: 0.036 passes G1 (0.007) and G2 but removes only 25 % / 18 %; 0.144 passes G3 (−86 % /
−67 %) and G4 (9.9 %) but moves the centreline 0.080; the floor adds −70 % / −38 % and lowers
walking+ to 0.62 % at 1 m. The earlier claim that SLD keeps the centreline within 0.013 U held
only up to lee + 45 m; at lee + 90 m the prototype was +0.030 too.

**Why G1 fails.** The across-wind pass alone makes the change (along-wind alone < 0.006). The code-2
far wake ends at 3·dn(y), with dn shrinking elliptically across the wind (`PolygonWake.cpp`), so its
envelope narrows and its deficit is peaked. Once σ = c·s is a sizeable fraction of the remaining
half-width, lateral spreading lowers the centreline deficit that the empirical decay already
describes: the same double counting as `wake_blend`. **Why G3 fails at 270°.** The steps left are
across the wind a few metres behind corners, where the layer is young (σ < 1 cell for s < 14 m);
their median fell from 1.66 to 1.30 m/s, under the 1 m/s threshold they would need. **G6.** The
kernel adds 1.6–2.4 s of initialization per direction; iterations rise at 67.5° (1,050 → 1,450) and
fall slightly elsewhere.

**Decision needed.** No arm passes every gate, and the G1/G3 conflict is structural for a
field-level operator: enough spread to remove open-ground steps changes the far-wake centreline.
Options: (a) keep it opt-in and experimental as is, like `wake_blend`, and run G5 on develop to
learn whether the centreline change is wrong or right against AIJ; (b) exclude the code-2 far-wake
interior from the spread (zone-aware, needs the zone labels); (c) stop here. Cost (G6) can be
reduced by a faster kernel regardless.

### Option 2: protect the far-wake interior (declared 2026-12-03 before any run)

The user accepts the cost (G6 ignored) if quality clearly improves, and asked whether excluding the
far-wake interior helps G1 and G3. Zone pairs of the open-ground jumps (control, 1 m): at 270°
canyon|far wake 194, far wake|far wake 96, far wake|open 94 of 555; at 247.5° canyon|canyon 262,
canyon|cavity 228, canyon|far wake 215 of 1,159. The far wake (flag 5) is 45 % of the open area at
1.5 m. Prediction: protecting the far wake fixes G1 but costs G3, because far-wake edges carry many
of the jumps.

Variants, flag-5 cells only, everything else as `edge_diffusion`:

- **V2a** no across-wind spread on faces between two far-wake cells (they remain donors); the
  along-wind pass everywhere.
- **V2b** inside the far wake σ ≤ d / 2, d = distance to the nearest non-far-wake fluid cell: the
  wall rule applied to the zone edge.

Primary c = 0.072; c = 0.144 reported as sensitivity. Gates G1–G4 as declared; G6 ignored.

**Results** (diagnostic switch, `WAKE_EDGE_FIX_ZONE_VARIANTS.patch` on top of the uncommitted
`edge_diffusion`; main is back to the plain option):

| Arm | G1 (1 m) | G2 ratio | G3 247.5° | G3 270° | G4 | Walking+ 1 m / 2 m |
|---|---|---|---|---|---|---|
| 0.072, no protection | 0.037 fail | 1.07 | −63 % | −32 % | 6.3 % | 0.87 / 0.26 % |
| V2a 0.072 | **0.001** | 1.26 | −58 % | **−10 %** | 6.0 % | 0.88 / 0.26 % |
| V2a 0.072 + floor | 0.001 | 1.26 | −64 % | −13 % | 7.5 % | 0.63 / 0.20 % |
| V2a 0.144 | 0.005 | 1.26 | −82 % | −30 % | 9.7 % | 0.82 / 0.24 % |
| V2b 0.072 | 0.022 fail | 1.39 | −60 % | −29 % | 6.0 % | 0.88 / 0.26 % |

The prediction held. V2a fixes G1 (the centreline is then the empirical one to 0.001 U) and G3 at
270° gets worse. No variant passes both G1 and G3.

**Why G3 fails at 270°, by zone pair** (1 m, open-ground jumps left):

| Arm | canyon \| far wake | far wake \| far wake | canyon \| cavity | canyon \| canyon | with open | total |
|---|---|---|---|---|---|---|
| control | 194 | 96 | 58 | — | 146 | 555 |
| 0.072 | 110 | 66 | 56 | 50 | 57 | 375 |
| V2a 0.072 | 183 | 95 | 56 | 52 | 73 | 497 |

Half of the steps left at 270° are seams *between two zone models*: a street-canyon zone, written
after the wake and overwriting it, meets the far wake or cavity of a neighbour. Another third are
seams *inside* one zone type, where the far wakes or canyons of two buildings meet. Edges against
open air, the shear layers that edge diffusion models, are 15 % of what is left. The seams lie
between buildings, where every shear layer is young and σ is under a cell, so the age-based
width cannot reach them; and protecting the far wake removes the only side that was being
smoothed.

**Conclusion.** Option 2 solves G1 but not G3. The two gates measure two different defects:
shear-layer edges (G1/G2, fixed by V2a) and zone-overwrite seams (G3 at 270°), which have no
obstacle-based age. A seam treatment would need its own width, and no literature constant sets it.

## Fix 2: near-wall gusts

### Mechanism (isolated 20 × 30 × 20 m building, z = 1.5 m, `fixed_8m`)

Building and wind are rotated together, so the flow relative to the building is the same
and only the grid alignment differs. Wall-adjacent row, σ_u median / p95 (m/s); open-ground
σ_u is 1.05–1.06 in every run.

| Wall | Arm | 2 m | 1 m | 0.5 m |
|---|---|---|---|---|
| aligned | current | 0.90 / 2.72 | 0.93 / 3.27 | 0.98 / 2.20 |
| rotated 25° | current | 1.17 / 2.66 | 1.45 / 3.24 | 2.63 / 3.76 |
| aligned | `mixing_length="wall_distance"` | 0.60 / 1.82 | 0.31 / 1.23 | 0.16 / 0.37 |
| rotated 25° | `mixing_length="wall_distance"` | 0.78 / 1.78 | 0.48 / 1.31 | 0.45 / 1.32 |
| aligned | one-sided span (candidate) | 0.69 / 1.32 | 0.79 / 1.24 | 0.82 / 1.32 |
| rotated 25° | one-sided span (candidate) | 0.72 / 1.02 | 0.73 / 1.48 | 0.77 / 1.57 |

- The mixing length at 1.5 m is 0.60 m everywhere (κ times height above ground). Walls do
  not limit it with the default height method. So the growth is in the strain: a
  stair-step wall alternates notch and tip cells, and their velocity difference is
  differenced over one cell (∝ 1/dx).
- `local` and `fixed_8m` give the same wall row. The centred ±4 m span is blocked at every
  wall, so it falls back to the local derivative, and the `TURBWall` one-sided one-cell
  difference then overwrites the cross-derivatives.
- The existing wall-distance mixing length removes the stair-step growth. But σ_u at
  aligned walls falls ∝ dx, because QES's free-slip mean flow has no wall shear to balance
  a mixing length κd → 0. Rejected.
- Candidate: where the centred 8 m span is blocked, difference one-sided into the fluid
  over the longest clear run, capped at 8 m and never shorter than 4 m (the radius the
  centred stencil uses); average both sides when both qualify. Otherwise the existing
  fallback applies. No new physical constant: the gradient keeps the 8 m scale `fixed_8m`
  already defines.

### City comfort case

| Arm | Walking+ 1 m / 2 m (gap) | Gust-ridge cells 1 m | Lawson unsafe 1 m / 2 m | Class-boundary pairs |
|---|---|---|---|---|
| control | 9.06 / 3.94 % (5.12 pp) | 6.68 % | 3.58 / 1.15 % | 16.6 % |
| one-sided span | 0.94 / 0.26 % (0.67 pp) | 1.19 % | 0.28 / 0.10 % | 13.1 % |
| SLD 0.072 + floor | 6.32 / 2.46 % (3.86 pp) | 5.75 % | — | 12.8 % |
| one-sided span + SLD 0.072 + floor | 0.60 / 0.20 % (0.40 pp) | 0.68 % | 0.04 / 0.03 % | 9.2 % |

In the control, the unsafe cells are the wall rim: every wall of this low-rise area is
flagged unsafe at 1 m. The candidate's wall-row σ_u (≈ 0.75 m/s, 0.15 U_ref) is about 75 %
of the open-ground value. That is plausible but **not validated**. No pedestrian-gust
reference exists in the validation set, so a safety review against measured or
independently validated gust data is the open question for fix 2.


## Why `wake_blend` fell short

- **Scope.** It replaced only the code-2 per-face far wake and cavity. After it, the
  remaining jumps carried sidewall and canyon labels, and seams between buildings were
  untouched (`WAKE_EDGE_BLEND_RESULTS.md`, 247.5°).
- **Centreline.** σ = c·(x − x1) is measured from the *upwind* face, so a long building
  starts its blur large. Blurring a top-hat whose centreline value already decays
  empirically double-counts the spreading: centreline +0.088 U against a 0.01 limit.
- **Gate target.** S2 (1 m vs 2 m walking-or-worse share) is set by the wall rim (cause 2),
  not by wake edges. Every wake-edge variant moves it only by about 10–25 %.

## Prototype: shear-layer diffusion (SLD)

After all zones are written and the solid mask applied, and before projection, for each
layer with a nonzero perturbation D = u0 − u_background (horizontal components):

1. **Shear-layer age.** s is the distance along the wind from the nearest solid inside the
   cone |η| ≤ tan α·ξ + h/2, upstream *or* downstream, capped at 150 m. tan α = 2c, so the
   cone is the ±2σ reach of a layer that started at that solid. It is computed by a row
   sweep on a wind-aligned lattice whose row spacing makes the cone exactly one lateral node
   per row: O(N) per layer.
2. **Spread.** A Gaussian with σ = c·s is applied across the wind and then along it, on the
   staggered faces. It stops at solids, with the kernel renormalized over reachable fluid
   donors (no-flux). Where σ < 0.3 dx the face is unchanged.
3. Optional grid-scale floor σ ≥ 0.5 dx: the ±dx/2 representation error of a stair-step
   wall. It vanishes under refinement.

Constants: c = 0.072 (Brown & Roshko 1974 plane mixing layer, the same value as
`wake_blend`'s primary, so the two are directly comparable). Sensitivity values 0.036 and
0.144 are reported, not gated. Two design changes were made during the work, both before
any city score was computed:

- A bug fix: an obstacle sentinel ignored the upstream half of the domain.
- The downstream half-cone, after the σ diagnostic showed σ = 10.8 m in front of windward
  faces.

The floor variant was added *after* the city scores. Its value comes from geometry and was
not tuned; treat it as a second candidate.

### Isolated building (20 × 30 × 20 m, 270°, K at 2 m height)

| Arm | Grid | Centreline K at lee + 10 / 20 / 30 / 45 / 60 / 90 m | Max lateral dK/dy at lee + 41 m (1/m) | Deficit integral at lee + 30 m (m) |
|---|---|---|---|---|
| control | 2 m | 0.318 0.257 0.113 0.095 0.258 0.431 | 0.098 | 12.6 |
| control | 1 m | 0.323 0.253 0.110 0.090 0.272 0.448 | 0.169 | 13.5 |
| `wake_blend` 0.072 | 2 m | 0.287 0.228 0.094 0.125 0.293 0.479 | 0.040 | 13.6 |
| `wake_blend` 0.072 | 1 m | 0.295 0.224 0.088 0.122 0.309 0.498 | 0.043 | 14.1 |
| SLD 0.072 | 2 m | 0.308 0.244 0.106 0.104 0.270 0.460 | 0.050 | 14.5 |
| SLD 0.072 | 1 m | 0.310 0.238 0.102 0.098 0.285 0.478 | 0.054 | 15.4 |
| SLD 0.036 | 1 m | 0.315 0.246 0.108 0.090 0.274 0.452 | 0.075 | 14.3 |
| SLD 0.144 | 1 m | 0.300 0.222 0.085 0.141 0.333 0.524 | 0.038 | 17.5 |

Before projection the cavity is untouched (u/U at lee + 5 m: −0.851 both arms). The edge
gradient falls 3× and becomes grid-converged. The deficit integral grows 15 %. Diffusion
alone would conserve it, so the growth comes from the projection's response to the widened
deficit. This needs a check against the AIJ split-fibre profiles.

### City comfort case (16 directions)

| Arm | Speed jumps > 1 m/s at 1 m: all / 247.5° / 270° | Walking+ 1 m / 2 m (gap) | Gust-ridge cells | Mean-only classes changed | Class-boundary pairs |
|---|---|---|---|---|---|
| control | 33,632 / 2,721 / 1,574 | 9.06 / 3.94 % (5.12 pp) | 6.68 % | — | 16.6 % |
| `wake_blend` 0.072 | 25,104 / 2,851 / 1,140 | 7.72 / 3.79 % (3.94 pp) | 5.86 % | 10.5 % | 14.2 % |
| SLD 0.036 | 29,979 / 2,120 / 1,431 | 8.50 / 3.85 % (4.65 pp) | 6.53 % | 4.2 % | 14.8 % |
| SLD 0.072 | 26,835 / 1,588 / 1,343 | 8.38 / 3.79 % (4.59 pp) | 6.45 % | 7.4 % | 13.8 % |
| SLD 0.144 | 23,028 / 1,097 / 1,068 | 7.80 / 3.61 % (4.19 pp) | 6.29 % | 11.5 % | 12.2 % |
| SLD 0.072 + floor 0.5 dx | 21,448 / 995 / 1,143 | 6.32 / 2.46 % (3.86 pp) | 5.75 % | 9.0 % | 12.8 % |

Speed jumps at 1 m by distance to the nearest wall (sum over 16 directions):

| Arm | ≤ 1.5 m | 1.5–3 m | 3–5 m | 5–10 m | > 10 m |
|---|---|---|---|---|---|
| control | 9,359 | 3,237 | 2,320 | 2,348 | 836 |
| SLD 0.072 | 9,217 | 2,829 | 1,661 | 1,055 | 129 |
| SLD 0.072 + floor | 8,091 | 2,154 | 1,220 | 920 | 129 |

The aggregate count (the old S1 metric) is dominated by wall-adjacent pairs, which SLD
leaves sharp by design (σ → 0 at walls). Across open ground, where the wedges are, it
removes 55–85 %.

### Near-wall rim (control arm)

| Grid | Row | Median U | Median σ_u | p95 σ_u | σ_u at the TKE cap |
|---|---|---|---|---|---|
| 1 m | wall-adjacent | 1.14 | 1.95 | 3.46 | 2.8 % |
| 1 m | second | 1.56 | 1.10 | 3.17 | 1.0 % |
| 2 m | wall-adjacent | 1.07 | 1.14 | 3.01 | 0.3 % |
| 1 m and 2 m | > 5 m from walls | 2.39 / 2.33 | 0.87 / 0.87 | 1.02 / 1.02 | 0 |

Mean-only walking-or-worse is 0.17 % at 1 m and 0.15 % at 2 m. The grid dependence is
entirely in the near-wall gust term. At vertical walls `TURBWall` takes a one-sided interior
difference over one cell, and `fixed_8m` falls back to local differences where there is no
room. A likely contributor is the stair-step outline of rotated buildings, where every step
is a small corner. That remains to be tested.

### Directions (out of scope; record only)

| Grid | Directions | Walking+ | Class-boundary pairs |
|---|---|---|---|
| 1 m | 16 | 9.06 % | 16.6 % |
| 1 m | 48 | 8.84 % | 15.4 % |
| 2 m | 16 | 3.94 % | 20.0 % |
| 2 m | 48 | 3.83 % | 17.9 % |

15.5 % of cells change class at 1 m going from 16 to 48 directions.

### Cost (1 m, one worker, prototype unoptimized)

Initialization rises from 1.5–5.9 s to 4.1–8.5 s per direction (+2.6 s). The fetch is
recomputed for every layer, and the lattice row sweep runs serially across rows. Iterations
also rise: 525 → 550, 1,050 → 1,250, 875 → 1,000 and 525 → 1,100 at 0°, 67.5°, 247.5° and
270°. A production kernel should compute the fetch once per height band (geometry changes
only at roof heights) and fuse the two passes. The extra iterations are a real cost to
measure in the gate.

## Proposed plan

1. **SLD as `Parameterizations(edge_diffusion=c)`**, opt-in, replacing `wake_blend` (keep
   it until SLD qualifies). c = 0.072 predeclared. Floor as a separate predeclared
   candidate, not tuned. Default bitwise unchanged at 0. Native batch: any `src/qes_core`
   edit breaks policy identity; re-qualify with `tools/check_policy_compatibility.py`.
2. **Gates, predeclared before the final runs:**
   - **G1** isolated centreline within 0.02 U from 1.2 to 2.4 cavity lengths (the 0.01
     `wake_blend` limit failed at 0.088; SLD measures ≤ 0.013 up to lee + 45 m).
   - **G2** far-wake edge gradient 1 m/2 m ratio ≤ 1.25.
   - **G3** open-ground jumps (> 5 m from walls) at 247.5° and 270° reduced by ≥ 50 %.
   - **G4** mean-only class change ≤ 10 %.
   - **G5** AIJ V1–V3 as in the `wake_blend` plan: held-out A and B q drop ≤ 0.01, and no
     tail-bias worsening in D/E after.
   - **G6** complete 1 m comfort assessment cost ≤ +15 %.
   - Report all three c values and the floor.
   - S2 (grid dependence of walking+) is **not** a gate for SLD; it moves to fix 2.
3. **Fix 2, near-wall gusts (do first).** Implement the one-sided span inside
   `fixed_8m`, in both the 3D and the single-layer turbulence paths. Bump the `fixed_8m`
   numerics version and update `docs/wind-comfort-dataset.md` (it describes the wall
   fallback). `local` is unchanged. Gates:
   - **R1** wall-row σ_u median ratio 1 m/0.5 m ≤ 1.2 for aligned and 25°-rotated walls.
   - **R2** aligned vs rotated wall-row medians within 20 %.
   - **R3** mean wind bitwise identical.
   - **R4** walking+ 1 m/2 m gap ≤ 1.5 pp on this case.
   - **R5** open-ground σ_u unchanged.

   The prototype passes R1–R5. A safety review of near-corner gusts is still required
   before any default change.
4. ~~Fix 3, directions~~: dropped. 16 directions stay fixed.

## Reproduction

The scripts are in the session scratchpad and will not survive cleanup; the key ones are
summarized here.

- `capture.py N res out [wake_blend=c]` runs the demo with N directions and saves the
  `comfort.assess` inputs.
- `metrics.py`, `walls.py` and `rim.py` compute the tables.
- `iso.py` runs the isolated-building table.
- The prototype is built from `WAKE_EDGE_FIX_PROTOTYPE.patch` on c7ea696 and switched by
  `QES_PROTO_SLD=c` (plus `QES_PROTO_SLD_FLOOR=0.5`).

## G5: AIJ campaign for edge diffusion (declared 2026-12-03 before any run)

The AIJ code is now on main (`validation/`). V2a is a recorded setting,
`edge_diffusion_keep_far_wake=True`, so every run record identifies its arm; the runner takes
`--parameterization NAME=VALUE`, and `validation/edge_diffusion_comparison.py` scores the arms on
matched probes, as the `wake_blend` campaign did.

- **Primary arms (gated):** `0.072` (plain) and `0.072-keep` (V2a). **Sensitivities (reported, never
  gated):** 0.036, 0.144, 0.144-keep, 0.072 with floor 0.5. **Control:** wake=2, all defaults.
- **V1** held-out A and B, K: q and R may each fall by at most 0.01, at 2 m and 1 m.
- **V2** development D and E, fast screen at 2 m: every headline row, at most 0.01 loss in q, R or FAC2
  and at most 0.01 growth in |bias|, |FB| or |slope − 1|.
- **V3** development tail, D (3 directions) and E (16 directions, both states) at 2 m: on the windiest
  10 % of measured K, neither the mean relative underprediction nor the share more than 20 % too
  slow may grow.
- Case C is held out and reported only. **Choosing between the two primaries uses D and E and the
  mechanism gates (G1–G4) only, never A, B or C.** If neither primary passes V2, the 92-run full
  campaign is skipped, as for `wake_blend`.
- Same build for every arm (one execution fingerprint); G6 cost is waived by the user.

### G5 results (2026-12-03)

One build and one execution fingerprint for every arm. 7 arms × 22 fast runs, A and B at 1 m, and the
all-direction tail: 2 m D (3 directions) and E (16 directions × 2 states). Full tables:
`validation/output/edge-diffusion/compare-{fast,grid,tail}.md`; reproduce with
`validation/edge_diffusion_comparison.py --commands`, then `--stage fast|grid|tail [--solve]`.

| Gate | `0.072` | `0.072-keep` |
|---|---|---|
| V1 held-out A, B (q, R ≥ −0.01) at 2 m and 1 m | pass | pass |
| V2 development D, E (fast screen, every row) | pass | pass |
| V3 windy tail, D and E | **fail** (D) | **fail** (D, E after) |

Headline scores, K (q / R):

| Comparison | control | `0.072` | `0.072-keep` | `0.072-floor` (sensitivity) |
|---|---|---|---|---|
| A 2 m (held out) | 0.683 / 0.887 | 0.715 / 0.897 | 0.694 / 0.896 | 0.726 / 0.896 |
| A 1 m (held out) | 0.661 / 0.864 | 0.688 / 0.877 | 0.672 / 0.876 | 0.683 / 0.878 |
| B 2 m (held out) | 0.504 / 0.744 | 0.518 / 0.747 | 0.518 / 0.749 | 0.513 / 0.746 |
| B 1 m (held out) | 0.513 / 0.733 | 0.504 / 0.741 | 0.509 / 0.742 | 0.504 / 0.740 |
| D split fibre | 0.273 / 0.546 | 0.273 / 0.584 | 0.273 / 0.583 | 0.273 / 0.584 |
| D thermistor | 0.237 / 0.426 | 0.242 / 0.441 | 0.247 / 0.441 | 0.242 / 0.444 |
| E before | 0.175 / 0.583 | 0.188 / 0.582 | 0.188 / 0.582 | 0.191 / 0.589 |
| E after | 0.347 / 0.524 | 0.347 / 0.526 | 0.350 / 0.526 | 0.353 / 0.533 |
| E before √(U²+2k) | 0.084 / 0.430 | 0.078 / 0.432 | 0.078 / 0.431 | **0.122 / 0.512** |
| E after √(U²+2k) | 0.275 / 0.429 | 0.278 / 0.435 | 0.281 / 0.434 | **0.306 / 0.489** |

**V3 in detail.** In D's windiest 20 observations two moved across the 0.8 line (0.804 → 0.785 and
0.829 → 0.788); the mean relative bias moved −0.41605 → −0.41662. For `0.072-keep` in E after, the
mean moved −0.11849 → −0.11967 with the same slow share. Both are strict-criterion failures of a
size within one observation; the D tail is 42 % too slow in every arm (a pre-existing deficit that
edge diffusion neither causes nor fixes). Recorded as fail, as declared.

**What the AIJ data say.** Edge diffusion is neutral to slightly positive on every headline row and
does not move any systematic error. The far-wake centreline change that fails G1 is not penalized
by the AIJ probes: `0.072` and `0.072-keep` are indistinguishable on the development cases D and E
(differences ≤ 0.01). A improves more with `0.072` than with `0.072-keep`, but A is held out and
cannot choose between them. By the declared rule (D, E and G1–G4), `0.072-keep` is preferred: it
passes G1, ties on D/E, and keeps the calibrated empirical far wake.

**The floor sensitivity changes the turbulence, not the wake edges.** It improves E's
turbulence-inclusive speed √(U²+2k) clearly (E before q 0.084 → 0.122, R 0.430 → 0.512; bias
+0.306 → +0.263), while the mean speed K moves little (bias +0.168 → +0.158). AIJ runs use the default
`Turbulence()`, the local gradient, where every wall cell differences over one cell; a ½-cell
smoothing near walls lowers that stair-step strain. This is fix 2's mechanism seen through the
`local` gradient, and it says near-wall k is a larger lever on AIJ than wake edges.

## Next steps (plan, 2026-12-03)

Evidence so far: edge diffusion is safe on AIJ (V1, V2 pass; V3 fails by one observation) but its
validated gain is small; on the comfort map it removes 55–63 % of the open-ground steps at 247.5°
and 10–32 % at 270°, and walking+ moves 0.94 → 0.87–0.88 % at 1 m. The largest remaining defects are
not shear-layer edges.

1. **Keep edge diffusion experimental and opt-in; commit it with `keep_far_wake`.** Recommend
   `edge_diffusion=0.072, edge_diffusion_keep_far_wake=True` as the experimental setting; default
   stays 0. It is not yet a "clear quality improvement", so no default change and no comfort-demo
   change.
2. **Zone seams (largest open-ground defect left).** At 270°, half the remaining steps are
   canyon | far wake / cavity seams where the street-canyon zone overwrites a neighbour's wake, and a
   third are seams between two wakes or two canyons. Investigate at the source: how
   `StreetCanyon.cpp` and the wake overlap rules write their boundaries, and whether a blend across
   the seam can take its width from the geometry already in the model (canyon width, the upstream
   building's cavity length) rather than a new constant. Gates: G3 per zone pair on the demo city,
   G1/G2 unchanged, AIJ V1–V3 with C (canyons, held out) reported.
3. **Near-wall turbulence in the AIJ runs.** The floor result points at the local-gradient stair-step
   strain. (a) Run the AIJ fast and tail stages with `Turbulence(horizontal_gradient="fixed_8m")`,
   the comfort gust setting that fix 2 changed, which has never been scored against AIJ k
   (A/B k/U_H², E √(U²+2k)); this needs a turbulence option in `RunSpec`. (b) If fixed_8m helps E,
   consider the same one-sided span for walls in the `local` gradient. Predeclare gates before
   runs; E is development, A/B/C held out.
4. **Full 92-run campaign** (both resolutions, all E directions) for control and
   `0.072-keep`, as the protocol's next stage after a V2 pass, before any recommendation leaves
   "experimental". Several hours; run unattended.
5. **Gate hygiene for future campaigns:** V3's no-worsening rule on a 20-observation tail flips on
   one observation. Propose, for the next campaign only (declared before it runs), a tolerance of one
   observation or 0.01 in mean relative bias. This result stays a fail.

## Step 3: `fixed_8m` turbulence on AIJ (declared 2026-12-03 before any run)

Edge diffusion committed (aca9a76). The comfort gust setting `Turbulence(horizontal_gradient="fixed_8m")`,
including fix 2's one-sided wall span, has never been scored on the AIJ turbulence data; AIJ runs use
`local`. `RunSpec.horizontal_gradient` (default `local`, keys of existing runs unchanged) and
`--horizontal-gradient` add it; records carry the turbulence numerics version, which is checked.
`validation/gradient_comparison.py` scores it.

- Arms: `local` (control) and `fixed_8m`, default parameterizations, fast screen at 2 m plus the
  all-direction tail at 2 m.
- **M** every mean-speed comparison bitwise identical between arms (fixed_8m changes only k).
- **T1** held-out A, B k/U_H²: q and R may each fall by at most 0.01.
- **T2** development D thermistor and E before/after √(|U|²+2k): at most 0.01 loss in q, R, FAC2, and at
  most 0.01 growth in |bias|, |FB|, |slope − 1|.
- **T3** the same rows' windiest 10 % with all directions: mean relative underprediction and share
  >20 % slow may worsen by at most max(1/n, 0.01) (the tolerance proposed in "Next steps", 5, declared
  here before this campaign).
- C's √(|U|²+2k) is held out and reported only. If fixed_8m passes and improves E, step 3b (the
  one-sided wall span in the `local` gradient) gets its own declaration.

## Step 2: zone seams (declared 2026-12-03 before any implementation run)

**Attribution** (demo city, 1 m, control; the stage that adds the most to each remaining open-ground
step's initial-field speed difference; 968 of 1,159 and 526 of 555 steps exceed 1 m/s before projection):

| Direction | canyon | wake | sidewall | upwind cavity |
|---|---|---|---|---|
| 247.5° | 719 | 247 | 140 | 53 |
| 270° | 265 | 290 | — | — |

Canyon-made steps are canyon | far wake (218 / 191), canyon | cavity (215 / 56) and canyon | canyon
(222 / 8) at 247.5° / 270°, median size 1.9 / 2.8 m/s. The canyon zone (`StreetCanyon.cpp`) works
ray by ray: where a lee-face ray meets another building within L_r it overwrites every face with
along-canyon flow plus a cross vortex u = U_c·4(x/s)(1 − x/s) of width s, at the roof-level speed at all
heights; where the neighbouring ray does not qualify, the field drops back to the wake. Wake-made steps
are mostly far wake | open (77 / 98, lateral far-wake edges, which edge diffusion targets) and
far wake | far wake (69 / 96, overlapping wakes).

**Candidate `canyon_end_fade` (opt-in bool, needs street_canyon=1).** After the canyon stage, the
canyon's change to the field is faded towards the field it replaced where the canyon region has an
open end: weight w = t(2 − t) for t = 2d/s < 1, else 1, where d is the in-layer distance from the face
to the nearest fluid cell the canyon did not take, and s the canyon width of that write. This is the
canyon model's own cross-vortex profile 4(x/s)(1 − x/s), reaching full strength at s/2: the vortex is
assumed not to end in less than its own radius. No new constant. Walls do not count as ends.
canyon | canyon seams inside the canyon are not addressed.

Gates (same build for every arm; arms control, `fade`, `0.072-keep`, `fade + 0.072-keep`):
- **S0** a building without canyons (the isolated building) is bitwise unchanged.
- **S1** canyon-made open-ground steps at 247.5° and 270° (1 m) at least 50 % fewer with `fade`.
- **S2** total open-ground steps (G3) at least 50 % fewer at both directions with `fade + 0.072-keep`.
- **S3** mean-only class change ≤ 10 % (G4) for `fade + 0.072-keep`.
- **S4** AIJ V1, V2, and V3 with the max(1/n, 0.01) tolerance, for `fade` and `fade + 0.072-keep`;
  C (street canyons, held out) reported. Choosing uses D, E and S0–S3 only.

### Step 3 results (2026-12-03)

Tables: `validation/output/gradient/compare-{fast,tail}.md` (`validation/gradient_comparison.py`).

| Gate | Result |
|---|---|
| M mean speeds unchanged | pass (0 of all mean-speed comparisons changed) |
| T1 held-out A, B k | pass (A q 0.081 → 0.091, R 0.330 → 0.347; B q 0.027 → 0.022, R 0.171 → 0.168) |
| T2 development √(U²+2k) | **fail**, D only: FB 0.292 → 0.311 (+0.020); D q 0.253 → 0.288, R 0.398 → 0.431 improve |
| T3 windiest 10 % | **fail**, E after: relative bias −0.051 → −0.069, share >20 % slow 0.193 → 0.207 (allowance 0.01); D and E before pass |

Headline turbulence-inclusive rows improve clearly: E before q 0.084 → 0.103, R 0.430 → 0.519,
bias +0.306 → +0.261; E after q 0.275 → 0.313, R 0.429 → 0.484, bias +0.189 → +0.141; C (held out,
reported) R 0.458 → 0.536, 0.237 → 0.367, 0.146 → 0.192 for 0H/1H/2H. `fixed_8m` gives less k: closer
on average where the model was too fast, slower at the windiest points and in D, which was already
too slow. By the declared rule it fails T2 and T3; step 3b (the one-sided span in `local`) was
conditional on a pass and is not started.

### Step 2 results: city (2026-12-03)

Implemented in a separate worktree (`canyon_end_fade`, `src/qes_core/winds/CanyonEndFade.{h,cpp}`,
width bookkeeping at the two canyon write sites); not on main. One build for all four arms.

| Arm | G3 247.5° | G3 270° | G4 | Walking+ 1 m / 2 m (gap) | Gust-ridge | Class-boundary pairs |
|---|---|---|---|---|---|---|
| control | 1,159 | 555 | — | 0.94 / 0.26 % (0.67 pp) | 1.19 % | 13.1 % |
| fade | −54 % | −40 % | 5.7 % | 0.80 / 0.21 % (0.58 pp) | 1.04 % | 12.5 % |
| 0.072-keep | −58 % | −10 % | 6.0 % | 0.88 / 0.26 % (0.61 pp) | 0.99 % | 10.4 % |
| **fade + 0.072-keep** | **−85 %** | **−57 %** | **9.7 %** | 0.77 / 0.21 % (0.55 pp) | 0.88 % | 9.8 % |

Canyon-made steps (S1, attribution from each arm's own stage capture): 719 → 114 (−84 %) at 247.5°,
265 → 19 (−93 %) at 270°.

| Gate | Result |
|---|---|
| S0 isolated building bitwise unchanged | pass |
| S1 canyon-made steps −50 % | pass (−84 %, −93 %) |
| S2 total open-ground steps −50 % with fade + keep | pass (−85 %, −57 %) |
| S3 mean-only class change ≤ 10 % | pass (9.7 %) |

What remains at 270° with fade + keep: far wake | far wake 86, far wake | open 35, cavity | open 31,
canyon | far wake 28 (of 238).

### Step 2 results: AIJ (S4, 2026-12-03)

Worktree build; tables in the worktree's `validation/output/seams/compare-{fast,grid,tail}.md`
(`validation/seams_comparison.py`). V3 uses the declared max(1/n, 0.01) tolerance.

| Gate | `fade` | `fade + 0.072-keep` |
|---|---|---|
| V1 held-out A, B at 2 m and 1 m | pass (bitwise: no canyons) | pass |
| V2 development D, E | **fail**: D split-fibre FAC2 0.606 → 0.576 (1 of 33 points) | **fail**: D √(U²+2k) FB 0.292 → 0.305 (q 0.253 → 0.268, R 0.398 → 0.434 improve) |
| V3 windiest 10 % | pass | **fail**: D slow share 0.80 → 0.90 (the same 2 of 20 observations as `keep` alone) |

Case C (street canyons, held out, reported), K q / R:

| State | control | fade | fade + keep |
|---|---|---|---|
| 0H | 0.333 / 0.521 | 0.350 / 0.512 | 0.378 / 0.519 |
| 1H | 0.294 / 0.391 | 0.303 / 0.352 | 0.311 / 0.361 |
| 2H | 0.253 / 0.193 | 0.269 / 0.199 | 0.267 / 0.202 |

E is unchanged within 0.01 on every row.

## Where the three steps leave us (2026-12-03)

| | City comfort map | AIJ |
|---|---|---|
| Edge diffusion, keep far wake (committed, opt-in) | open-ground steps −58 % / −10 %; walking+ 0.94 → 0.88 % | V1, V2 pass; V3 fails on 2 of 20 D points |
| Canyon end fade (worktree) | −54 % / −40 %; walking+ 0.80 % | V2 fails on 1 of 33 D points |
| Both | **−85 % / −57 %**; walking+ 0.77 %; G1, S0–S3 pass | V2 fails D FB by 0.004 over the allowance; V3 fails on the same 2 D points |
| `fixed_8m` turbulence on AIJ | (comfort default already) | E √(U²+2k) R +0.05 to +0.09; fails D FB and the E-after windy tail |

Every failure is in Case D, the only development case that is too slow (thermistor bias −0.16, windy
tail −42 %): any change that smooths or lowers speed nudges its bias the wrong way by about one
observation, while q and R mostly improve. None of these changes touches D's systematic deficit.

**Recommended next steps:**

1. **Decide on the D-sized failures.** The gates were declared and are recorded as failed. Their
   size (1–2 observations, FB 0.004 over the allowance) is within what the 20- and 33-point D samples
   can resolve. Options: (a) keep both options experimental and opt-in, as now, and commit
   `canyon_end_fade` alongside `edge_diffusion` on that basis; or (b) treat them as real and stop.
   I recommend (a), with the comfort demo unchanged until (2) is done.
2. **Full 92-run campaign** for control and `fade + 0.072-keep` (both resolutions, all E directions)
   to see whether the D effect persists at 1 m and with 16 E directions.
3. **Case D's systematic deficit** (too slow near the high-rise) is the largest validated error and
   is untouched by every change so far: investigate it as its own problem (development case,
   mechanism first).
4. Remaining city seams at 270° (far wake | far wake, 86 of 238) are overlapping code-2 far wakes
   multiplying their deficits; a later candidate.

## Full 92-run AIJ campaign (declared 2026-12-04 before any run)

`canyon_end_fade` committed (a04ffa3); both options stay experimental and opt-in (user decision,
2026-12-04). Question: do the 2 m fast-screen effects of `fade + 0.072-keep` hold at 1 m and with all 16
Case E directions, especially the Case D failures?

- Arms: `control` and `fade-keep` (canyon_end_fade, edge_diffusion 0.072, keep_far_wake). One build.
  `run_full_validation.py` without `--fast` (A, B, C, D and all 16 E directions per state, at 2 m and
  1 m), output under `validation/output/full-campaign/`.
- V1 held-out A and B (q, R ≥ −0.01) at 2 m and 1 m; V2 every D and E row at 2 m and 1 m (as before);
  V3 windiest 10 % of D and E thermistor K and √(U²+2k) at 2 m and 1 m, tolerance max(1/n, 0.01).
  C reported. Same rules: recorded as pass or fail.
- **Persistence criterion for the D effect:** it "holds" if D's V2/V3 failures recur at 1 m with the
  same sign; it is "noise" if the 1 m results pass or move the other way.
- For the Case D plan (no gates): D bias and hit rate by direction, upwind fetch, distance to the
  high-rise and measured speed, at both spacings, for the control.

### Full 92-run campaign results (2026-12-04)

`fade + 0.072-keep` against control, A–E at 2 m and 1 m, all 16 E directions
(`validation/output/full-campaign/compare-{full,full-tail}.md`):

| Gate | 2 m | 1 m |
|---|---|---|
| V1 held-out A, B | pass | pass |
| V2 D, E | fail: D √(U²+2k) FB 0.292 → 0.305 | fail: D √(U²+2k) FB 0.279 → 0.295 |
| V3 windiest 10 % | fail: D K and √(U²+2k) slow share +2 of 20 | fail: D K slow share +2 of 20 |

Every E row improves slightly at both spacings; C 1H at 1 m is worse (R 0.374 → 0.324). **The D
effect holds** (same sign and size at 1 m), so it is real, if small. Both options stay experimental
and opt-in. Case D's own deficit is grid-independent and comes from the code-2 cavity and far wake;
its plan is `CASE_D_PLAN.md`.

### Post-merge check: perf p2.1–p2.3 (merged 2026-12-04 at 273a845)

The merges parallelize the zone writes (layers inside a building; non-overlapping buildings in
order-preserving waves for the upwind cavity and rooftop), the solver setup and finalize, change the
build flags (LTO, -fno-math-errno) and lower the comfort worker estimate to 48 B/cell. Building order
of the wake and canyon passes and the multiplicative code-2 far wake are unchanged (H1 of
`CASE_D_PLAN.md` still applies); `pow(r, 1.5)` became `r·sqrt(r)` in double. Re-run on the merged
build against the pre-merge records: AIJ A, B, D (2 m, control and fade-keep) max |ΔK| 1e-6; E (NE,
SW, both states) 4e-5; demo city 2 m speeds 3.5e-4 m/s, gusts 0.007 m/s (mean 1e-4). Every gate
margin in this document is at least 0.004, so **no conclusion changes**. Notes: `canyon_end_fade`
holds ~16 B/cell extra during the canyon stage, not in the new 48 B/cell worker estimate (matters only
if the comfort dataset enables it); `EdgeDiffusion` and `CanyonEndFade` do not use the new
parallel paths, so their relative cost has grown.

**Note (2026-12-04).** The acceptance gates were revised (CASE_D_PLAN.md section 11): paired bootstrap,
harm only beyond practical margins, thermistor rows judged as a thermistor reads. The verdicts above
were made under the gates declared for each campaign and stand as recorded.
