# Edge diffusion of the empirical zones

Part of the default model package: with `wake=2`, `wind.Parameterizations()` resolves to
`edge_diffusion=0.072` with `edge_diffusion_keep_far_wake=True` (see "Default model package" in
[validation](validation.md)). `edge_diffusion=0` gives the earlier zones bit for bit. A non-zero value is
outside `pedestrian-v1`. It cannot be combined with `wake=3` (which has its own spreading far wake) or
with `wake_blend` (which it replaces); with either, the default resolves to 0.

On held-out AIJ Case A it lowers the hit rate of turbulence k at 2 m from 0.081 to 0.043, a row on which
the model has no skill with or without it; this caveat was accepted with the package.

## What it changes

The Röckle-type zones (upwind cavity, cavity, far wake, sidewall, street canyon, rooftop) write
the initial field with hard edges. The mass-consistent projection removes divergence but keeps
tangential steps, so the edges survive into the solved field. They sharpen as the grid is
refined, and across open ground they show as wedges and streaks in comfort maps.

A real zone edge is a shear layer, and a shear layer has a width that grows with its distance
from the obstacle that started it. Edge diffusion gives every edge that width. After every zone
is written and the solid cells are zeroed, and before the projection, for each horizontal layer
that the zones changed:

1. **The perturbation.** D = (u0, v0) − inflow, the horizontal change the zones made.
2. **The age of the shear layer.** A layer leaving a solid spreads across the wind at
   tan α = 2c, its ±2σ edge. It reaches a point ξ along and η across the wind from the solid at
   the age max(ξ, |η| / tan α). The age s of a point is the smallest over every solid cell of
   the layer, looking upstream and, for the upwind cavity, downstream, and at most 150 m. Next to
   a wall parallel to the wind, s = d / tan α at distance d, so σ = d / 2.
3. **The spread.** D is convolved with a Gaussian of width σ = c·s, first across the wind and
   then along it, on the staggered faces. Nothing diffuses through solids or the domain edge:
   kernel samples past them are taken at their mirror image (no flux). Faces on a wall and
   faces with σ below 0.3 cells are left unchanged.
4. `edge_diffusion_floor` (cells, at most 1) raises σ to at least that many cells everywhere:
   the ±½-cell position error of a stair-step wall. It vanishes under refinement.
5. `edge_diffusion_keep_far_wake=True` skips the across-wind pass on faces between two code-2
   far-wake cells (flag 5). The far wake's lateral profile and its centreline decay are
   empirical already; spreading them again lowers the centreline deficit where the far wake
   narrows towards its end. Those faces still feed their neighbours, and the along-wind pass
   applies everywhere.

The constant c = 0.072 is the growth of a plane mixing layer measured by Brown and Roshko (1974),
the same primary value as `wake_blend`. Nothing in the method was fitted to a score. Cell flags
are unchanged, so later zones, QES-Turb and the sampling masks see the same cells.

Costs: the age and the free runs depend only on the solid mask of a layer and the wind
direction, so they are computed once per band of layers between roof heights. The spread is
O(σ / dx) per face.

## Canyon end fade

`wind.Parameterizations(canyon_end_fade=True)`, experimental and opt-in, needs `street_canyon=1`. It is not
part of the default package: on the full AIJ campaign it harms held-out Case C (1H, R −0.05 at 1 m).

The street-canyon zone works ray by ray from each lee face. Where a ray meets another building
within the cavity length it overwrites every face with along-canyon flow plus a cross vortex
U_c·4(x/s)(1 − x/s) of width s, at the roof-level speed at every height; where the neighbouring ray
does not qualify, the field steps straight back to the wake it replaced. On the demo city these
canyon ends make 62 % (247.5°) and 48 % (270°) of the open-ground steps left by the zones, with a
median step of 1.9 and 2.8 m/s; their shear-layer age is too young for edge diffusion to reach them.

After the canyon stage the canyon's change to the field is weighted by w = t(2 − t), t = 2d/s < 1
(else 1), where d is the in-layer distance from the face to the nearest fluid cell outside the
canyon and s the canyon width of that write. This is the vortex's own cross-canyon profile: the
vortex is taken not to end in less than its own radius. Walls are not ends; there is no new
constant.

Demo city (1 m, 16 directions): with `fade` alone the open-ground steps fall 54 % / 40 % at
247.5° / 270° (canyon-made steps 84 % / 93 %); with edge diffusion 0.072 and `keep_far_wake` they
fall 85 % / 57 %, walking-or-worse 0.94 → 0.77 %, mean-only class change 9.7 %. A building without a
canyon is bitwise unchanged. AIJ (2 m fast screen and windy tail): held-out A and B pass (bitwise
for `fade`); Case E is within 0.01; Case D fails the development criteria by one or two
observations (split-fibre FAC2 for `fade`; √(U²+2k) FB +0.014 and the windy-tail share for the
combination); held-out Case C (street canyons) improves in q in every state, with R lower in 1H.

## What it does

Gates were declared before these runs in `WAKE_EDGE_FIX_INVESTIGATION.md` (G1–G6). All arms are
reported. Main at 091e7c1 plus this option; demo city with Lawson 2019, `fixed_8m` gusts, 16
directions and the weather pinned to 2025-11-01 – 2026-11-01.

**Isolated 20 × 30 × 20 m building, 270°, K = speed / 5 m/s at 2 m.** The modified-Röckle cavity
length is 39.7 m. G1 is the largest centreline change against the control from 1.2 to 2.4 cavity
lengths behind the lee face (limit 0.02). G2 is the 1 m / 2 m ratio of the largest lateral gradient
at lee + 41 m (limit 1.25).

| Rate | Floor | G1 (2 m / 1 m) | Centreline change at lee + 10 / 30 / 45 / 60 / 90 m (1 m) | Edge gradient 2 m / 1 m (1/m) | G2 ratio |
|---:|---:|---|---|---|---:|
| 0 | 0 | — | — | 0.098 / 0.169 | 1.71 |
| 0.036 | 0 | 0.007 / 0.006 | +0.000 +0.000 +0.001 +0.003 +0.005 | 0.063 / 0.075 | 1.19 |
| **0.072** | 0 | **0.036 / 0.037** | −0.006 −0.005 +0.009 +0.015 +0.032 | 0.050 / 0.054 | **1.07** |
| 0.144 | 0 | 0.077 / 0.080 | −0.018 −0.023 +0.051 +0.063 +0.078 | 0.035 / 0.038 | 1.09 |
| 0.072 | 0.5 | 0.036 / 0.037 | −0.006 −0.006 +0.009 +0.015 +0.032 | 0.050 / 0.054 | 1.07 |

The across-wind pass makes the centreline change; the along-wind pass alone moves it by less than
0.006. The Röckle far-wake envelope narrows towards its end at three cavity lengths, so once σ is a
sizeable fraction of its half-width, lateral spreading lowers the centreline deficit that the
empirical model already decays. This is the same double counting that failed `wake_blend`.

**Demo city.** G3: neighbouring cells more than 5 m from walls whose speeds differ by more than
1 m/s, at 1 m (limit ≥ 50 % fewer at each direction). G4: cells whose mean-only Lawson class
changes at 1 m (limit 10 %). G6: the complete 1 m comfort assessment, three alternating pairs
(limit +15 %).

| Arm | G3 247.5° | G3 270° | G4 | Walking+ 1 m / 2 m (gap) | Gust-ridge cells | Class-boundary pairs | Jumps by wall distance ≤1.5 / 1.5–3 / 3–5 / 5–10 / >10 m |
|---|---|---|---|---|---|---|---|
| control | 1,159 | 555 | — | 0.94 / 0.26 % (0.67 pp) | 1.19 % | 13.1 % | 15,935 / 5,737 / 4,733 / 5,063 / 2,164 |
| 0.036 | −25 % | −18 % | 3.6 % | 0.90 / 0.26 % (0.64 pp) | 1.07 % | 11.3 % | 15,766 / 5,266 / 4,088 / 4,025 / 1,050 |
| **0.072** | **−63 %** | **−32 %** | **6.3 %** | 0.87 / 0.26 % (0.61 pp) | 0.98 % | 10.2 % | 15,701 / 4,984 / 3,395 / 2,431 / 556 |
| 0.072 + floor 0.5 | −70 % | −38 % | 7.9 % | 0.62 / 0.20 % (0.43 pp) | 0.69 % | 9.2 % | 13,351 / 3,410 / 2,361 / 2,130 / 554 |
| 0.144 | −86 % | −67 % | 9.9 % | 0.82 / 0.24 % (0.57 pp) | 0.89 % | 8.8 % | 15,508 / 4,257 / 2,123 / 1,051 / 236 |

The jumps left at 270° are all across the wind, a few metres behind building corners, where the
shear layer is young (σ under one cell for the first 14 m) and so is still sharp at a 1 m/s
threshold. Their median size fell from 1.66 to 1.30 m/s.

**Cost (G6).** Complete 1 m assessment 64.3 s → 80.5 s (+25 %; three pairs, each within 0.6 s).
Per direction, initialization grows by 1.6–2.4 s (the kernel). Iterations change from 525 / 1,050 /
875 / 525 to 525 / 1,450 / 500 / 500 at 0° / 67.5° / 247.5° / 270°.

**Gate summary for the primary 0.072:** G1 fail (0.037), G2 pass, G3 fail at 270° (pass at
247.5°), G4 pass, G5 (AIJ) not run, G6 fail. No arm passes every gate: the rates that pass G1
(0.036) remove too few jumps for G3, and the rate that passes G3 (0.144) moves the centreline most.

## Limits

- **AIJ (G5).** Both `0.072` and `0.072` with `edge_diffusion_keep_far_wake=True` pass the held-out
  (A, B at 2 m and 1 m) and development (D, E) headline criteria; both fail the strict windy-tail
  criterion by one observation in D. Gains are small (D split-fibre R 0.546 → 0.584; A q +0.01 to
  +0.03). The two settings tie on D and E; `keep_far_wake` passes the centreline gate G1 (0.001 U),
  so it is the experimental recommendation. Tables in `WAKE_EDGE_FIX_INVESTIGATION.md`.
- The age measures the youngest layer from any solid of the layer. It does not know which zone
  wrote an edge, so a far wake whose empirical envelope already narrows is spread as well.
- Mean wind only; turbulence is computed from the solved field as before.
- Horizontal spreading per layer; vertical edges (rooftop zones) are not spread.
- `edge_diffusion_floor` was added after the prototype's city scores; its value comes from the
  stair-step geometry and was not tuned, but treat it as a second candidate, not a predeclared one.
