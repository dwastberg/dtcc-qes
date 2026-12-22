# Wind quality investigation: where the remaining direction and speed error comes from, and what to try next

2026-12-21. Build: `feature/canyon-package` at 8ce7050 (native identity `1a918c64…`), default model package.

**Question.** Which new approaches could improve the results, for direction and for speed?

**Method.**
1. Attribute the remaining error to its source before proposing anything:
   - direction against dtcc-sim, which is trusted for direction ([[dtcc-sim-direction-trust]]);
   - speed against the AIJ measurements.
2. Run four cheap screening experiments.
3. Run a literature scan for approaches not already covered by the existing plans: momentum (TRANSPORT_FIELD_PLAN), spreading wakes, edge diffusion, district background, the canyon package, residual ML.

Scripts, the patch and the raw results are in `dtcc-sim-comparison/quality_investigation/` and `dtcc-sim-comparison/error_attribution.py`. Nothing in `src/` changed.

## 1. Summary

| Finding | Evidence | Consequence |
|---|---|---|
| Direction error is concentrated in a minority of points. Overall, 17.6 % of moving points are more than 30° off dtcc-sim. Wake cavities hold 6–10 % of points but 19–42 % of the error. | §2.1 | Target the cavity and flow-turning regions, not the open field. Open air is already good: median about 4°, p90 about 20°. |
| QES under-turns. Where dtcc-sim turns the flow 45–135° away from the inflow, QES turns the right way in open air 84–93 % of the time, but only 0.5–0.6× as far. Changing α (the projection's weighting) cannot fix this: the turn ratio moves only from about 0.60 to 0.67. | §2.2, §3.1 | Turning upstream of and around buildings is a momentum effect. Only a momentum-like step can supply it, and it need not be the coarse 4 m plan: see the native-grid "Quasi-CFD" proposal D3. |
| The cavity's height structure is wrong. At 1.75 m dtcc-sim also has flow toward the wall in the lee (41–46 %). Higher up it turns along the wall (49–67 % at 5 m), while QES keeps pushing toward the wall (21–43 % at 5–10 m against dtcc-sim's 7–34 %). | §2.3 | An oblique-incidence cavity, reversed near the ground and lateral at mid-height (D1). It also addresses AIJ Case D's "block cavities about 2× too strong". |
| Rooftop, upwind-cavity and sidewall zones have no measurable effect on direction at 1.75–10 m. With no zones at all, direction is worse and cavities are 1.6–2.2× too fast. | §3.2 | Leave those zones alone. The wake cavity and the canyon are where direction is decided. |
| The phase 3 canyon package (signed tangent with the closed loop) remains the largest direction gain measured: pooled p90 59.8 → 47.6°. | §3.2 | It is the strongest direction candidate already built. Its AIJ gate found no harm and no benefit. |
| `wake=3` helps direction only modestly once scored fairly: p90 59.8 → 52.6°. The first, much larger number was a calm-filter artefact. Spreading the code-2 far-wake edges does nothing. | §3.3 | Not a direction reason to revisit `wake=3`. |
| The AIJ speed error is organised by **fetch**: QES is too slow just behind buildings (fetch < 20 m: 0.38–0.67× measured) and too fast with long open fetch (> 80 m: 1.34–1.61×), in Cases C, D and E alike. Wall distance does not stratify it. | §4 | The contrast is too strong at both ends, so the speed work is shelter strength and the open-fetch approach flow (S1–S3), not near-wall corrections. |

## 2. Direction: attribution against dtcc-sim

**Data.** dtcc-sim cases demo-225, demo-270 and demo-292.5 on dtcc-sim's finest mesh. Heights 1.75, 5 and 10 m on the reference grid. QES at 1 m. A point is used where both speeds are ≥ 0.5 m/s, except in §3.2–3.3, which also report the fair criterion (dtcc-sim moving, QES ≥ 0.05 m/s).

Source: `output/error-attribution/{zones,regime,distance}.csv`.

### 2.1 By QES zone (production)

| | Share of points | Share of direction error | Median | p90 | QES/sim speed |
|---|---|---|---|---|---|
| Open (flag 1) | 67–73 % | 29–38 % | 3–4° | 18–21° | 1.05–1.08 |
| Wake cavity (4) | 6–11 % | 19–40 % | 45–62° | 131–167° | 0.55–0.84 |
| Far wake (5) | 15–20 % | 17–28 % | 7–14° | 41–61° | 0.93–1.13 |
| Canyon (6), production | 0.5–7 % | 3–33 % | 83–140° | 146–166° | 1.39–1.74 |
| Canyon (6), phase 3 package | same | 1–11 % | 12–27° | 48–99° | 1.03–1.45 |

**By wall distance.** About 60 % of the error lies 4–16 m from a wall. Points beyond 32 m are nearly perfect: p90 5–8°.

**By dtcc-sim regime.** Points where dtcc-sim's flow crosses the inflow (45–135°) are 16–17 % of all points but 46–59 % of the error.

### 2.2 The turning deficit

Measured where dtcc-sim's flow crosses the inflow:

| | Open air | Far wake | Wake cavity |
|---|---|---|---|
| Same turning sense | 84–93 % | 67–84 % | 52–82 % |
| Median QES turn / dtcc-sim turn | 0.48–0.62 | 0.33–0.71 | 1.2–1.6 (over-turned) |

QES points the right way but does not turn far enough outside the cavities, and turns too far inside them.

### 2.3 Cavity flow relative to the nearest wall

Cavity points within 12 m of a wall (`cavity_wall.py`):

| Height | Along the wall: dtcc-sim | Along the wall: QES | Toward the wall: dtcc-sim | Toward the wall: QES |
|---|---|---|---|---|
| 1.75 m | 40–53 % | 37–46 % | 41–46 % | 37–46 % |
| 5 m | 49–67 % | 37–47 % | 25–34 % | 32–43 % |
| 10 m | 33–72 % | 38–51 % | 7–15 % | 21–37 % |

Near the ground QES's reversed lee flow agrees with dtcc-sim. Above it, dtcc-sim's lee flow turns along the wall and stops pushing toward it; QES's does not.

## 3. Screening experiments

### 3.1 The Gaussian precision moduli (α1/α2)

**Why it was tested.** α1 = α2 = 1 is hard-coded (`solver.h:279`) and had never been studied. η = (α1/α2)² weighs vertical against horizontal adjustment: η < 1 sends flow around buildings, η > 1 over them.

**How it was built.** In an isolated scratch build:
- the operator's vertical coefficients are scaled by η;
- the RHS divergence and the divergence diagnostics are unscaled;
- the velocity correction follows from the scaled stencil.

The patch is `quality_investigation/alpha_ratio_experiment.patch`. At η = 1 it reproduces production exactly.

**Results** (`alpha_score.py`):

| η | 0.1 | 0.25 | 0.5 | 1 | 2 | 4 |
|---|---|---|---|---|---|---|
| p90 direction error, production (225 / 270 / 292.5) | 41 / 61 / 48 | 40 / 59 / 46 | 40 / 59 / 45 | 42 / 60 / 46 | 45 / 61 / 47 | 49 / 63 / 49 |
| p90 direction error, phase 3 package | 40 / 39 / 48 | 38 / 35 / 45 | 38 / 33 / 44 | 40 / 32 / 44 | 43 / 33 / 45 | 47 / 35 / 47 |
| Open-air turn ratio | 0.48–0.68 | 0.49–0.70 | 0.49–0.67 | 0.48–0.62 | 0.43–0.54 | 0.36–0.45 |

**Verdict.** η = 0.5 gives at most 2–3° of p90, and nothing for the phase 3 package at 270°. It costs 40–120 % more SOR iterations; the cost grows as η falls (iteration counts were logged for η = 0.5 only). Global α is not a worthwhile lever.

The literature has no urban calibration of α. QES, URock and QUIC all keep α = 1, and the only fitted α (Wind3D, Montero et al.) is for terrain. A spatially varying α (canopy only, or a "trust map") remains untested, but this sweep bounds its likely effect: a global change that reaches the whole canopy moved the turn ratio by only 0.07.

### 3.2 Zone ablation (`ablation.py`)

Fair criterion: points where dtcc-sim is moving, QES ≥ 0.05 m/s, all three cases pooled (`common_score2.py`).

| Arm | Median | p90 | > 30° |
|---|---|---|---|
| Production | 6.1° | 59.8° | 17.6 % |
| Phase 3 canyon package | 6.0° | **47.6°** | **15.4 %** |
| No street canyon (`street_canyon=0`) | 6.1° | 52.6° | 16.7 % |
| `wake=3` | 5.7° | 52.6° | 16.1 % |
| `wake=3`, `tall_buildings=1` | 6.1° | 53.4° | 16.3 % |
| η = 0.5 | 5.8° | 57.8° | 17.4 % |
| No zones at all | 7.0° | 55.1° | 18.4 % |

Removing rooftop, upwind cavity or sidewall changes p90 by ≤ 0.3°. The legacy canyon is worse than no canyon at all (its reversed sign), and the signed package is better than both.

### 3.3 Far-wake variants (`ablation2.py`)

- **No effect from smoother edges.** Spreading the code-2 far-wake edges (`edge_diffusion_keep_far_wake=False`, or `wake_blend=0.072`) changes nothing (p90 ±3°). The code-2 far wake scales the local components (`PolygonWake.cpp:630`), so it already keeps the local direction.
- **`wake=3`'s apparent gain was mostly the calm filter.** At first `wake=3` (+ tall) looked like a large gain: p90 42/60/45 → 26/27/33. On the both-speeds ≥ 0.5 criterion it slows the hardest cavity and wake points below 0.5 m/s, so they leave its own score. On a common point set the difference is about 1°, and on the fair criterion it is the modest gain in the table above.
- **Lesson for future direction scoring.** Never compare arms on per-arm calm masks. Use dtcc-sim's mask, or a common one.

## 4. Speed: AIJ error by stratum

Production, 2 m, mean-vector K against measured. Source: `aij_rows.py`, on the stored phase 5c gate runs.

| Fetch (upwind distance to the nearest obstacle) | C (0H / 1H / 2H) | D thermistor | E before | E after |
|---|---|---|---|---|
| < 10 m | 0.67 / 0.55 / 0.38 | 0.46 | 0.78 | 0.63 |
| 10–20 m | 0.44 / 0.66 / 0.42 | 0.60 | 1.40 | 1.06 |
| 20–40 m | 0.81 / 0.78 / 0.76 | 0.72 | 1.68 | 1.25 |
| 40–80 m | 1.23 / 1.20 / 0.90 | 0.83 | 1.52 | 1.36 |
| > 80 m | 1.34 / 1.38 / 1.61 | 1.40 | 1.61 | 1.50 |

The values are median simulated/measured ratios, in the thermistor rows' own convention (before the H(|U|) operator). Read them as a gradient, not as absolute bias.

**The gradient is monotonic and in the same direction in every case.** The modelled speed rises with fetch faster than the measured speed does. Too much shelter immediately behind buildings and too little at long fetch is the signature of missing lateral momentum exchange: real wakes recover faster near the building, and the open flow is slowed by the surrounding canopy.

The "wall" stratum, by contrast, shows no consistent pattern: E-before 1.07–1.46, E-after 0.76–1.09, D one bin. dtcc-sim's near-wall over-speed (QES 1.3–1.5× dtcc-sim within 4 m of walls) is not confirmed by the measurements, and dtcc-sim speed is not trusted. It is not a target.

## 5. New approaches, ranked

Each comes with its evidence and the test that would decide it. As before, constants are declared from the literature before the first score, every arm run is reported, and A/B/C are held out ([[physics-first-no-overfit]]).

### Direction

**D1. Oblique-incidence, height-structured lee cavity.** Highest value.
- *Evidence:* §2.1 and §2.3. The cavity is the largest error per point. QES's reversed flow is right near the ground and wrong at mid-height, where dtcc-sim's lee flow runs along the wall. AIJ Case D independently found block cavities about 2× too strong at every direction, and the tower cavity showing no shelter. LANL (Nelson et al.) reports that QUIC cavities are far too large for wide buildings in oblique wind.
- *Design:*
  - keep the reversed flow in a near-ground layer whose depth shrinks with incidence;
  - above it, rotate the cavity velocity into the leeward face's tangent, the sense set by the along-face wind component, as the canyon's signed tangent does;
  - scale cavity strength by incidence.
- *Sources to read before declaring constants:* Castro & Robins (1977, JFM 79:307), the cube at 45°; Hoxey (2002); Snyder (2005); Hertwig et al. (2019, BLM 172:239), cavities inside a canopy; the URock/Nelson effective-footprint rules.
- *Test:* dtcc-sim direction on the cavity points of all 8 reference cases (robust-change rule). AIJ D and E for the sheltered too-slow bin (§4), held-out C for no harm. It should improve direction and the short-fetch speed bias together.

**D2. Adopt the signed tangent (phase 3 package) as the direction default candidate.**
- It is the largest measured gain (p90 −12° pooled; demo-270 −26°) and has no AIJ harm.
- It failed only the "benefit" clause, which was written for speed.
- Decision for the user: should a direction gain with no speed harm be enough for a default, given that speed and direction are now judged by different references?

**D3. A native-grid "Quasi-CFD" step: a few momentum sweeps on u0 before projection.**
- *Evidence:* §2.2 and §3.1. The under-turning is untouched by every zone, by α and by `wake=3`. The projection alone cannot produce it.
- *Source:* Gowardhan & Pardyjak (AMS ~2006) replaced Röckle's canyon field by one SIMPLE-type step with constant ν_T and a single pressure-Jacobi iteration. They report advection mattering at oblique angles, errors against EPA arrays dropping substantially, and cost only slightly increased.
- *Difference from the existing coarse 4 m momentum plan:* it acts only on canopy cells, on the native grid, for a fixed small number of sweeps, and the existing projection then enforces mass. It is a cheaper first step that can be screened in Python on the exported u0.
- *Test:* the open-air and far-wake turn ratio (§2.2) and p90 on the dtcc-sim cases. Budget ≤ 20 % runtime.

**D4. Street intersections and canyon ends.**
- QES's intersection model is not implemented here.
- *Sources:* Kastner-Klein & Clark (AMS ~2004) add lateral vortex zones at canyon ends (d = min(H, S, L/2)/2). DAPPLE (Balogun et al. 2010) measured along-street flow reversed relative to the above-roof component within 2–3 H of an intersection, so the junction, not cos θ, can set the sign there.
- *Test:* the street-end regions already defined in `reference_check.layout` (south_end, north_end), plus the demo gaps. Smaller than D1 by share of points, but a direct source of residual sign errors after D2.

**Measured and not worth pursuing:**
- global α;
- smoother far-wake edges;
- `wake=3` as a direction fix;
- removing the rooftop, upwind or sidewall zones.

### Speed

**S1. Shielding-aware zone strength.**
- *Evidence:* the short-fetch bins are 0.4–0.67× measured in C, D and E (§4).
- *Source:* Huang, Coceal, Placidi, Xie & van Reeuwijk (arXiv 2606.07625, 2026): LES of 110 Bristol buildings at 24 directions. Building drag is controlled by shielding, through the upstream fetch ratio L_s/H_s and the relative height H_s/H; about 20 % of buildings carry about 80 % of the drag.
- *Design:* scale each building's cavity and far-wake deficit by its own shielding along the incident ray. This differs from the district background, which is a neighbourhood λ_f band that only slows the approach. Cost O(buildings).
- *Caveat:* the source is an abstract only; read the full text and take its fitted shielding function as the declared constant.

**S2. D1 also counts for speed.** A weaker, shallower oblique cavity raises the speeds that are too slow just behind blocks.

**S3. Open-fetch over-speed: diagnose the approach flow at pedestrian height before modelling it.**
- QES is 1.3–1.6× measured in the > 80 m fetch bin in every case (C, D and E).
- *Quick check, no new model:* in each case compare the inflow profile's K at the probe height with the measured K at the longest-fetch probes.
  - If measured is consistently below the inflow, the near-ground approach-flow profile is the issue: a z₀ or profile-shape mismatch with the tunnel approach flow, which is an input question.
  - Otherwise it is canopy momentum exchange, and the momentum plan owns it.
- Earlier canopy-inflow variants failed because they were tuned on E; this check decides the mechanism first.

**S4. Street trees and vegetation (real districts only).**
- The AIJ cases have none, but real districts do, and pedestrian over-speed in the product is likely biased high there.
- URock reports its tree scheme reduces speed too little against wind tunnel data.
- QES's tree-wake model (Urban Climate 2022) could be ported once an independent test exists.

**Momentum** (TRANSPORT_FIELD_PLAN) remains the structural fix for both the turning deficit and the fetch contrast. D3 is a cheaper first step toward it, not a replacement.

### Lower priority or speculative

- **Two-pass parameterization with a local incident direction per building.** No literature found; cost ×2. QES's zones use the inflow direction; at roof height the deflection is small.
- **A learned correction to u0, projected by QES** (divergence-free by construction). No published direction gains. The Diff-KNN result on AIJ E (Nowak et al. 2025) is spatially leaky. UrbanTALES (538 LES configurations) could be training data if it publishes velocity components.
- **Soulhac et al. (2008) along-street attenuation**, for the parallel-street over-speed. It is close to the mw_v1/mw_cap_v1 profiles that failed the AIJ gates, so it is low priority unless D45 is revisited.

## 6. Caveats

- **dtcc-sim is itself a coarse RANS.** Neophytou, Gowardhan & Brown (2011, JWEIA 99:357) found near-surface direction within 30° of measurements 58 % of the time for RANS, 50 % for LES and 43 % for a diagnostic model. Part of the p90 error is reference noise.
  - The attribution used dtcc-sim's finest mesh only. Robust verdicts should use the mesh-pair rule of `reference_check.py`.
- **Three demo directions are a small sample.** The 10 held-out dtcc-sim cases have not been run.
- **Every D/S item is a proposal.** None has been implemented or scored beyond §3.

## 7. Reproduction

```sh
.venv/bin/python dtcc-sim-comparison/error_attribution.py              # §2.1 tables
Q=dtcc-sim-comparison/quality_investigation
.venv/bin/python $Q/deflection.py                                       # §2.2
.venv/bin/python $Q/cavity_wall.py                                      # §2.3
.venv/bin/python $Q/ablation.py && .venv/bin/python $Q/ablation2.py     # §3.2–3.3 (writes results/*.npz)
.venv/bin/python $Q/common_score2.py                                    # fair-criterion table
.venv/bin/python $Q/aij_rows.py                                         # §4 (reads the phase 5c gate runs)
# α sweep: apply alpha_ratio_experiment.patch in a scratch worktree, build it, set <alpha-build> in
# alpha_screen.py, then per η:  QES_ALPHA_ETA=0.5 .venv/bin/python $Q/alpha_screen.py eta0.5 production phase3_package
.venv/bin/python $Q/alpha_score.py
```
