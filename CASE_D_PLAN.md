# Case D under-prediction: findings and plan

2026-12-04. AIJ Case D: a 25 × 25 × 100 m tower in a regular array of 82 blocks of 40 × 40 × 10 m,
streets 20 and 30 m, probes at 2 m. A development case (model choices may be made on it). Main at
a04ffa3, `wake=2`, default turbulence (`local`), 2 m unless stated.
Scripts: `validation/case_d_diagnosis.py` (error by direction, distance to the tower, fetch,
measured speed); runs in `validation/output/case-d/<arm>/`.

## 1. Where D is too slow

Thermistor K (mean speed), bias = simulated − measured, 165 measured pairs (mirrored copies left out;
every measured probe is 25–100 m from the tower):

| Distance to tower | 0° | 22.5° | 45° |
|---|---|---|---|
| 25–50 m | −0.05 (q 0.41) | −0.24 (q 0.14) | −0.28 (q 0.16) |
| 50–100 m | +0.03 (q 0.18) | −0.15 (q 0.27) | −0.19 (q 0.27) |

The deficit is an **oblique-wind** problem: at 0° D is nearly unbiased. It grows with the measured
speed (windiest third at 0.55 of measured, slowest third at 0.79) and is the same for every upwind
fetch below 80 m.

## 2. What causes it (zone ablations, D only)

| Arm | Thermistor K q / R / FAC2 / bias | 25–50 m bias at 22.5° / 45° |
|---|---|---|
| default (`wake=2`) | 0.237 / 0.426 / 0.561 / −0.163 | −0.24 / −0.28 |
| no street canyon, no sidewall, no upwind cavity, no rooftop (each alone), `wake=1` | within 0.02 of default | −0.24 / −0.28 to −0.30 |
| **cavity and far wake only** (all other zones off) | 0.227 / 0.421 / 0.545 / −0.164 | — |
| **no zones at all** (projection around the buildings only) | **0.389 / 0.375 / 0.854 / −0.027** | −0.08 / −0.05 |
| `wake=3` | 0.136 / 0.393 / 0.409 / −0.235 | −0.31 / −0.33 |
| `wake=3, tall_buildings=1` | 0.328 / 0.453 / 0.611 / −0.156 | −0.19 / −0.21 |

The whole deficit comes from the **code-2 cavity and far wake** of the buildings. Without them D's
bias nearly vanishes and q and FAC2 rise sharply, but R falls: the wakes carry real pattern and too
much magnitude. The other zones do not matter here. The tall-building zone helps near the tower
(on `wake=3`) but leaves most of the oblique deficit.

## 3. Hypotheses (to be tested in this order; none is assumed)

- **H1 — compounding.** Overlapping code-2 far wakes multiply: each building's far wake sets
  u ← u (1 − d_i) on top of the field it finds (`PolygonWake.cpp`), so a point behind n blocks gets
  Π(1 − d_i). In a regular array at an oblique angle more block wakes overlap each street than at 0°,
  where the streets are aligned with the wind and clear. The same mechanism leaves the
  far wake | far wake seams on the comfort map (86 of 238 open-ground steps at 270° after edge
  diffusion and canyon fade).
- **H2 — rotated-block wake extent.** For a block at 45° the projected width W' = 56.6 m (40 m at 0°);
  the cavity length, far-wake length 3 L_r and width all follow W', so each block shades more ground.
  Measured wakes of cubes at 45° are shorter than at 0° (strong corner vortices); QES's formula does
  not know that.
- **H3 — missing tower corner streams.** Near the tower (25–50 m) part of the deficit is the
  down-wash and corner acceleration that `tall_buildings` adds on `wake=3`; code 2 has no such zone.

Case E (a real city) is **too fast** before construction (K bias +0.17); any change that only weakens
sheltering will hurt it. Every candidate is scored on D and E together.

## 4. Plan

1. **Instrument (no physics change).** Count, at every D and E probe and direction, how many far
   wakes and cavities cover it and the product of their factors; split D's error by that count.
   H1 predicts the error grows with the count and that oblique directions have higher counts.
2. **Combination rules (H1), declared before runs.** A native option for how code-2 far wakes
   combine: product (today), largest deficit, and root sum of squares (Katić et al. 1986, the
   wind-farm wake superposition). Literature rules only, no fitted constant. Gates: D thermistor and
   split-fibre rows improve (q, |bias|) without E worsening (V2 rules), A/B unchanged (isolated
   buildings: bitwise), C reported; G1 isolated centreline unchanged (single wake).
3. **Rotated-block wakes (H2)**, only if H1 leaves the 45° deficit: compare QES's L_r(W', L') with
   published reattachment lengths for cubes and blocks at 0°, 22.5° and 45° (literature before code).
4. **Tower corner streams (H3) on code 2**, only if a near-tower deficit remains: port the
   tall-building zone of `wake=3` (constants from Reiter 2010, already in `TallBuildingModel`).
5. The full 92-run campaign (section 5) decides whether the 2 m picture holds at 1 m.

## 5. Full campaign results (control vs `fade + 0.072-keep`, 92 runs each, 2 m and 1 m)

Tables: `validation/output/full-campaign/compare-{full,full-tail}.md`.

- **D's deficit is grid-independent.** At 1 m the control's thermistor K table is the same as at 2 m
  to within 0.01 in every cell (25–50 m: −0.05 / −0.24 / −0.28 at 0° / 22.5° / 45°). It is a
  zone-model error, not a resolution error, so finer grids will not fix it.
- **The small D effect of fade + keep holds.** It fails D √(U²+2k) FB at both spacings (2 m
  0.292 → 0.305, 1 m 0.279 → 0.295) and moves the same 2 of 20 windy-tail observations below 0.8 at
  both; q and R of D mostly improve. By the declared persistence criterion the effect is real, and
  its size is about 0.015 in FB. Nothing in the edge or seam treatments addresses D's deficit.
- **E with all 16 directions** improves slightly on every row at both spacings (e.g. E before
  √(U²+2k) R 0.278 → 0.298 at 1 m; E after K q 0.278 → 0.285). A and B pass at both spacings.
- **C (held out, reported):** q rises in 0H and 2H at both spacings; 1H at 1 m falls (q 0.306 →
  0.283, R 0.374 → 0.324).

## 6. Order of work

The campaign confirms the priority: D's deficit is the largest validated error, is the same at 1 m,
and sits entirely in the code-2 cavity and far wake. Start with section 4, step 1 (instrument the
wake overlap at D and E probes), then step 2 (combination rules). Every step is declared in this file
before its runs, scored on D and E together, with A, B and C held out.

## 7. Step 1: wake-overlap instrument (declared 2026-12-04 before any run)

No physics change. `validation/wake_overlap.py` builds each AIJ configuration exactly as the runner
does, solves once with the read-only construction trace (`_solve_trace`, frames after every
building's pass) at the probe cells, and records per probe and direction:

- n_far: buildings whose code-2 far wake multiplied the probe's speed (0 < after/before < 1, no sign
  change), n_cav: buildings whose cavity overwrote it, n_up: upwind-cavity writes;
- F: the speed after the wake stage over the speed before it (the compounded factor);
- the error of the control run (2 m), from the full-campaign records.

Cases: D (3 directions) and E (16 directions, both states), 2 m. Read-outs (no gates): D's bias and
q by n_far and by direction; the distribution of n_far per direction; the same for E.
**H1 is supported** if D's bias worsens with n_far, oblique directions have more probes with
n_far ≥ 2 than 0°, and F explains most of the oblique deficit (simulated/F close to measured where the
deficit is large). **H1 is weakened** if the deficit at oblique angles is as large at n_far ≤ 1 (then
H2/H3 come first).

### Step 1 results (2026-12-04)

`validation/wake_overlap.py`; data in `validation/output/case-d/wake_overlap{,_E}.npz` (control,
2 m). Case E has 513–533 buildings, over the native trace's 1,024-frame limit for per-building
frames, so E has the compounded factor F and the zone flag but no per-building counts.

**H1 is weakened (declared rule).** Compounding is rare: at most 6 % of D probes in any direction lie
under two or more far wakes, none under three. The deficit sits under a single far wake
(n_far = 1: bias −0.225, q 0.14) and in cavities (bias −0.265):

| D | cavity write | far wake only | no wake |
|---|---|---|---|
| 0° | n 15, sim/meas 0.49 | n 1 | n 17, 1.38 |
| 22.5° | n 34, 0.37 | n 23, 0.69 | n 9, 0.98 |
| 45° | n 26, 0.41 | n 32, 0.62 | n 8, 0.63 |

D's near-zero bias at 0° is a cancellation (cavities too slow, open streets too fast). The oblique
directions put far more probes into wakes: 3 % of probes under a far wake at 0°, 35 % at 22.5°,
50 % at 45°, with median factor F ≈ 0.48. Where the deficit is large and no cavity is involved,
dividing out F brings sim/meas from 0.47 to 0.91. This supports **H2** (each oblique block's wake
covers too much or is too strong), not compounding.

**The same pattern in D and E: too much contrast.** By the zone a probe is in after the wake stage
(K, sim/meas):

| | open | far wake | cavity |
|---|---|---|---|
| D (share 21 / 36 / 41 %) | 1.12 | 0.58 | 0.41 |
| E after (51 / 34 / 15 %) | 1.62 | 1.01 | 0.63 |
| E before (60 / 29 / 11 %) | 1.92 | 1.29 | 0.81 |

In both cases sheltered places are too slow and open places too fast. D looks too slow overall
because 77 % of its probes are sheltered; E looks too fast because most of its probes are open. This
is the headline slope signal (measured on simulated: D 0.38, E 0.31–0.41; below 1 when the
simulated spread is too large) and it **resolves the D/E tension**: the fix is less contrast, not
weaker shelter alone. With √(U²+2k) D's cavities rise from 0.41 to 0.58 (part of the cavity deficit
is the thermistor reading scalar speed), but QES-Turb's k makes every E zone far too fast (1.6–2.3),
so k cannot settle it.

### Revised next steps (replace section 4, steps 2–4)

1. **H2, literature first.** Compare QES's cavity length and far-wake extent for a 40 × 40 × 10 m
   block at 0°, 22.5° and 45° (projected width W', length L') with published reattachment lengths
   and wake widths of low blocks and cubes at those angles (e.g. Castro & Robins 1977; Martinuzzi &
   Tropea 1993; Becker et al. 2002). Then the same per-zone table restricted to probes inside one
   block's wake, by direction.
2. **H4 — contrast.** Two halves, measured separately before any change: (a) the wake strength
   inside cavities and far wakes (cavity reverse speed u0h scaling, far-wake factor), (b) the open
   streets being too fast in a dense fabric, the missing distributed shelter that a mass-consistent
   model cannot transfer (TRANSPORT_FIELD_PLAN.md / MOMENTUM_PLAN.md on develop). Any candidate must
   improve the slope in D and E together, with A, B, C held out.
3. Combination rules (old step 2) are deprioritized: compounding affects at most 6 % of D probes.
4. Tower corner streams (H3) stay last: the deficit is as large 50–100 m from the tower.

### H2 results: rotated-block wakes (2026-12-04)

**Code.** For a block at an angle, `PolygonWake.cpp` takes W_eff = area / along-wind extent and
L_eff = area / cross-wind extent (40 × 40 m at 0°, 28.3 × 28.3 m at 45°), the Fackrell (1984) cavity
length L_r = 1.8 H (W/H) / ((L/H)^0.3 (1 + 0.24 W/H)) with L/H capped at 3 (26.4 m at 0°, 22.8 m at
22.5°, 22.2 m at 45° for the 10 m blocks; 44–47 m for the tower), scaled by cos(face angle) per lee
face and measured from the downwind faces. The wake spans the full cross-wind extent (40, 52.3, 56.6 m)
and the far wake runs to 3 dn.

**Literature.** Nelson, Addepalli, Hornsby, Gowardhan, Pardyjak and Brown (LANL/University of Utah,
"Improvements to a Fast-Response Urban Wind Model") compared QUIC-URB, this code's ancestor, with
Snyder's (2005) wind-tunnel data for a wide building at 45°: the flow reattaches on the downwind face
and the cavity splits into two small recirculations, while the original algorithm puts "an overly large
cavity zone behind the entire building", as if "the entire frontal area acted to block the flow as
efficiently as a perpendicular face does"; their conclusion: "the downwind cavity algorithm was found to
be far too large for wide buildings under oblique winds". Measuring from the downwind faces (which QES
does) shrinks it but does not split it. For cubes, a secondary citation of Snyder and Lawson gives
reattachment about 15 % longer at 45° than at 0°; the Silsoe 6 m cube (Hoxey, Richards and Short 2002,
Wind and Structures 5, 165–176) measured ground reattachment at 0° and 45°, but the numbers are in the
full text, which was not available. No accessible source gives cavity lengths or wake widths for low
4H × 4H blocks at 22.5° or 45°.

**Case D's own data** (`validation/wake_overlap.py`, now also recording the building that wrote each
probe's wake and the probe's position behind it; control, 2 m). Measured K of probes in a model zone,
against the measured K of open probes in the same direction:

| Direction | open: meas / sim | one far wake: meas / sim | cavity: meas / sim |
|---|---|---|---|
| 0° | 0.47 / 0.58 | (1 probe) | 0.33 / 0.16 |
| 22.5° | 0.56 / 0.50 | 0.51 / 0.30 | 0.42 / 0.14 |
| 45° | 0.61 / 0.41 | 0.53 / 0.30 | 0.46 / 0.16 |

Single-block far wake by position (10 m blocks), measured / measured-open against the model's factor F:

| | x < L_r | L_r ≤ x < 2 L_r |
|---|---|---|
| 22.5° | 0.69 vs F 0.53 | **1.02 vs F 0.68** |
| 45° | 0.78 vs F 0.58 | **1.03 vs F 0.74** |

Cavities: block cavities read 0.66–0.69 of open at every direction including 0° (model 0.38–0.47 of
measured); the **tower's** cavity reads 0.87–1.17 of open (no shelter; model 0.29–0.56 of measured).
Lateral position is inconclusive (at 45° the outer half reads more sheltered than the inner, on 4 probes).

Share of D's summed error: block cavities 46 %, far wake 36 %, tower cavity 17 %, open probes 0 %
(open probes cancel: too fast at 0°, too slow at 45°, where even unsheltered probes read 0.63 of
measured, n = 8). Dividing out every far-wake factor moves D's bias from −0.190 to −0.114 (q 0.22 →
0.33); dividing it out only beyond one L_r gives −0.178.

**Verdict on H2.** Not supported in its declared form (oblique blocks' wakes too wide). What the data
show is not specific to oblique winds: (1) block cavities are real but about twice too strong at every
direction; (2) the far wake is roughly right within one L_r but persists where the real flow has
recovered, from L_r to 3 L_r; (3) the tower's cavity is wrong in kind (the measurement shows no shelter
there). Oblique winds matter because the array then puts 35–50 % of probes in wakes instead of 3 %.
This is the **strength half of H4** (section "Revised next steps", 2a), measured directly. The open
probes at 45° that are too slow without any wake point at the mean-flow half (2b).

### Next (not started)

H4 with these measurements: (a) cavity strength and far-wake length for blocks in an array, against
literature on wake recovery in arrays (to be read before any change); (b) why unsheltered probes are
too slow at 45° and too fast at 0°; (c) the tower cavity (H3) for the 14 near-tower probe-directions.

### H4 review: what remains of Case D's deficit (2026-12-04)

**Instruments first.** The thermistors read scalar speed (with turbulence and a low-speed floor); the
model's K is a mean vector. Case D also has a split-fibre probe (mean vector, 0° only) at the same
points:

| Zone at 0° | split fibre: measured / model | thermistor: measured / model |
|---|---|---|
| open (17) | 0.36 / 0.58 | 0.47 / 0.58 |
| block cavity (12) | 0.24 / 0.14 | 0.31 / 0.14 |
| tower cavity (3) | 0.16 / 0.23 | 0.41 / 0.23 |

Scored through the AIJ thermistor operator H(|U|) = √(|U|² + 0.067) (fitted on D at 0° where both
instruments measured; development case), **D's bias is −0.068 instead of −0.190 and q 0.44 instead of
0.22**: about two thirds of the headline under-prediction is the comparison, not the flow. This
corrects the H2/H3 verdicts above. What remains (H(|U|) vs thermistor):

| | open | far wake | block cavity | tower cavity |
|---|---|---|---|---|
| 0° | 0.64 vs 0.47 | (1 probe) | 0.30 vs 0.31 | 0.35 vs 0.41 |
| 22.5° | 0.57 vs 0.56 | 0.42 vs 0.49 | 0.30 vs 0.39 | 0.30 vs 0.55 |
| 45° | 0.51 vs 0.61 | 0.39 vs 0.51 | 0.30 vs 0.40 | 0.34 vs 0.71 |

Shares of the summed remaining error: far wake 47 %, block cavity 42 %, tower cavity 31 %, open −20 %
(too fast). Far wake beyond one L_r: −0.155 (13 probes) against −0.077 within it.

1. **Oblique-specific shelter excess (H2, strength form: supported).** Real block cavities are faster
   at oblique winds (thermistor 0.39–0.40) than at 0° (0.31); the model's are the same (0.14–0.16 mean
   vector at every direction), and its far wakes persist beyond one L_r. At 0° the vector instrument
   still shows the cavity mean 0.1 too slow (0.14 vs 0.24), which the operator's floor hides.
   Literature (qualitative): Nelson et al. (Snyder 2005 data) — oblique cavities split and the
   Röckle-type cavity is far too large; Cheng, Hayden, Robins and Castro (papers/, "Flow over cube
   arrays of different packing densities") — an element in an array has a significantly smaller drag
   coefficient than an isolated cube because of sheltering (so a weaker wake), staggered arrays (the
   45° case) have more drag than aligned ones, and D's street aspect ratios (H/W 0.33–0.5) are in the
   wake-interference regime, where wakes are cut short by the next element. **No accessible source gives
   a quantitative rule** for cavity strength or far-wake length of low blocks in an array or at 45°; the
   eprint's figures (element drag, in-canopy profiles) are not in the file.
2. **Tower at oblique winds (H3: supported at 22.5° and 45°).** At 0° the tower cavity's mean vector is
   fine (0.23 vs 0.16) and the thermistor excess is turbulence; at 22.5° / 45° the thermistor reads 0.55 /
   0.71 against the operator's 0.30 / 0.34 — the corner streams of an oblique tower. `high_rise=1`
   (QES's tall-building cavity length) lifts these probes by 0.1–0.14 only (D bias −0.190 → −0.175).
3. **Open streets aligned with the wind are too fast (H4b, mean flow).** At 0° the vector instrument
   reads 0.36 against 0.58, and the no-zones run is also too fast (0.52); at 45° the open probes are too
   slow (0.51 vs 0.61) with or without zones. This is the mass-consistent mean flow itself (no momentum
   exchange with the flow above: Cheng et al.'s "flow in the wide channel … remains separate"), the same
   over-speed as Case E's open probes (1.6–1.9 of measured). Zones cannot fix it.

### Recommendation: what to implement next

1. **Tall-building zone for code 2 (implement next).** Port the existing tall-building zone (Reiter
   2010 speed ratios in `TallBuildingModel`, mean share 0.8 plus turbulence, already tested on
   `wake=3`) to `wake=2` as an opt-in, without the root-sum-of-squares shelter rule (that belongs to
   `wake=3`'s deficit field). Evidence: the near-tower oblique gap is the clearest remaining D error
   (0.25–0.37, 31 % of what is left), its constants are published and not fitted, and on `wake=3` the
   same zone raised D's hit rate 0.414 → 0.515 and E's before-construction hit rate 0.327 → 0.450.
   Gates to declare before runs: D near-tower rows by direction, E within 30 m of the towers, A/B
   bitwise (isolated buildings are not eligible), the D/E V1–V3 rules, C reported.
2. **Oblique cavity and far-wake strength (literature, then a rule).** Obtain Snyder (2005,
   PHYSMOD) and the full Hoxey, Richards and Short (2002) 0°/45° reattachment data, and array data for
   wake length in the wake-interference regime (e.g. Hall et al. cube arrays, Meinders and Hanjalić
   1999), before proposing any change; a uniform weakening would be fitted to D and is not
   recommended.
3. **Open-street over-speed** is a solver-level limitation (no momentum exchange in the canopy); it is
   the momentum plan's territory (MOMENTUM_PLAN.md on develop), not a zone change.
4. **Scoring:** report D's thermistor rows through the instrument operator next to raw K in every
   future campaign (raw K overstates sheltered-zone errors by about 3×); split-fibre data remain the
   only mean-vector check.

Not recommended: wake-combination rules (compounding is rare), a corner-stream zone at 0°, stronger
edge diffusion (it redistributes deficit but does not move D's bias).

## 8. Tall-building zone for code 2 (declared 2026-12-04 before any run)

`Parameterizations(wake=2, tall_buildings=1)`: the existing zone (`TallBuildingZone.cpp`, Reiter 2010
ratios in `TallBuildingModel`, mean share 0.8, the rest as turbulence after the solve) on the code-2
field. Without `wake=3`'s deficit field there is no root-sum-of-squares shelter rule. Faces next to a
cavity cell (flag 4) are skipped, the code-2 counterpart of `wake=3`'s cavity mask. The result carries
wake fields with zero deficit and the zone's turbulence as k_w, so `scalar_speed()` and the AIJ
`K_scalar_wake` rows (k = k_inflow + k_w) work as for `wake=3`. No constant changes.

Arms: control (`wake=2`) and `wake2-tall`, 2 m fast screen plus the all-direction tail.

- **T0** an isolated building and an equal-height array are bitwise unchanged (not eligible).
- **T1 (primary)** D thermistor rows near the tower at 22.5° and 45° (probes in the tower's cavity or
  within 0.75 H of its walls): bias through the thermistor operator H(|U|) and of K_scalar_wake halves
  at least, without making 0° worse by more than 0.02.
- **T2** D and E: the V2 rules (q, R, FAC2, |bias|, |FB|, |slope − 1| within 0.01) on K, H(|U|) and
  K_scalar_wake; E is scored on all its probes and separately within 30 m of buildings the zone makes
  eligible.
- **T3** V3 windy tail with the max(1/n, 0.01) tolerance.
- **T4** held-out A and B unchanged (isolated buildings), C reported.

### Section 8 results (2026-12-04)

Implemented (uncommitted): `tall_buildings=1` now accepts `wake=2`; code-2 cavity cells (flag 4) are
skipped; the result carries zero-deficit wake fields with the zone's k_w (`metadata["wake"]["model"] =
"code2-tall-building-zone"`). Campaign: `validation/output/tall/` (fast 2 m, A/B at 1 m, all-direction
tail); T1 by `validation/tall_zone_gate.py`.

| Gate | Result |
|---|---|
| T0 / T4 isolated building, equal-height array, A and B (2 m and 1 m) | pass, bitwise |
| T1 near the tower | **fail** at 0° only: K_scalar_wake bias +0.021 → +0.068 (allowed +0.02); H(|U|) +0.080 → +0.097 passes. At 22.5° / 45°: H(|U|) −0.084 → −0.008 and −0.128 → −0.050; K_scalar_wake −0.154 → −0.043 and −0.198 → −0.082 (all better than halved) |
| T2 D | thermistor K q 0.237 → 0.288, R 0.426 → 0.520, bias −0.163 → −0.093; H(|U|) R 0.421 → 0.515, bias −0.044 → +0.013; K_scalar_wake q 0.308 → 0.359, R 0.423 → 0.497, bias −0.110 → −0.019 but slope 0.435 → 0.369; **split fibre (mean vector, 0°) fails** bias 0.077 → 0.089, FB, slope 0.361 → 0.317 |
| T2 E | before: unchanged within 0.01. **After fails**: K R 0.524 → 0.603 but bias +0.045 → +0.065; K_scalar (QES-Turb) q 0.275 → 0.203; K_scalar_wake R 0.542 → 0.649, q 0.319 → 0.247, bias +0.128 → +0.171 |
| T3 windy tail | pass: D −0.416 → −0.272 (slow share 0.80 → 0.50); E after −0.118 → −0.001 (0.27 → 0.19) |

Inside an active zone in E after (164 of 320 probe-directions): R 0.579 → 0.677 (K) and 0.593 → 0.704
(K_scalar_wake), bias +0.052 → +0.091 and +0.123 → +0.207, q down; outside: unchanged.

**Reading.** On code 2 the zone does what section 4 asked of it: the oblique near-tower deficit of D
is closed (bias at 22.5° / 45° within 0.05 through the operator) and the spatial pattern improves
strongly in D and E (R +0.07 to +0.11). It overshoots in magnitude where the code-2 field is already
too fast: D at 0° and E after construction. The zone's speed ratios scale the undisturbed inflow, so
the open-street over-speed of the mass-consistent field (section "H4 review", 3) adds to it; the
mean-vector rows at 0° worsen as `docs/tall-buildings.md` limit 1 warns. By the declared rules it fails
T1 (0°) and T2 (D split fibre, E after) and passes T0, T3, T4. Recommendation: keep it experimental
and opt-in, as on `wake=3`; the overshoot points back at the open-street over-speed (momentum plan),
not at the zone's constants, which were not tuned.

## 9. Mean-flow limitation: in-canopy background, sensitivity to constants (declared 2026-12-04)

**Mechanism (measured before any run).** Probes no zone reaches carry the approach flow: in E the open
probes read 0.65–0.68 against an undisturbed 0.75 and a measured 0.37–0.48; in D they read 0.53
against 0.575 undisturbed and 0.53 measured (0° too fast, 45° too slow, cancelling). E's district
slowdown is missing; D's open streets need almost none. Plan-area fractions are alike (D 0.44, E 0.41
within 200 m of the probes), frontal densities are not (D ≈ 0.1, E ≈ 0.25).

**Caveat stated in advance.** Published canopy profiles are spatial averages that include the wakes;
used as the background before the zones they double-count shelter, so they are expected to be too slow.

**Arms** (development cases D and E only, 2 m fast screen; A and B have no district and are unchanged;
C held out; H = area-weighted mean height within 200 m of the probes: D 11.0 m, E before 6.0 m,
E after 6.8 m):

- control: the measured approach profile;
- F1 `canopy` (shifted log below z_b, the runner's existing kind): z_b / H ∈ {1.8, 2.5} (roughness-
  sublayer depth of regular and random-height arrays, Cheng et al., papers/) × z0_u / H ∈ {0.05, 0.1}
  (urban rule-of-thumb range): 4 arms;
- F2 `canopy_exp` (density-aware): below H, U = U_a(H) exp(a (z/H − 1)), a = 9.6 λf (Macdonald 2000,
  via a secondary source; fitted for λf < 0.3), λf the frontal area index for the wind direction within
  200 m; above H the approach profile;
- each with and without `tall_buildings=1` (12 arms).

**Read-outs.** For each arm: D and E headline rows (K, H(|U|)) against control by the V2 rules; E and D
open-probe sim/meas; the tall zone's E-after overshoot. An arm "fixes the mean-flow limitation" only
if E's K bias falls by at least half without any D row failing V2. All arms are reported.

### Section 9 results (2026-12-04)

`validation/canopy_sensitivity.py`; runs in `validation/output/canopy/`, log in
`validation/output/canopy_sensitivity.log`. Geometry: D H 11.0 m, λf 0.13 / 0.17 / 0.18 at 0° / 22.5° /
45°; E H 6.0 / 6.8 m (before / after), λf 0.30–0.36 (above the exponential law's fitted range).

| Arm | D K q / R / bias | D H(\|U\|) q / bias | E before K q / R / bias | E after K q / R / bias |
|---|---|---|---|---|
| control | 0.237 / 0.426 / −0.163 | 0.460 / −0.044 | 0.175 / 0.583 / +0.168 | 0.347 / 0.524 / +0.045 |
| control + tall | 0.288 / 0.520 / −0.093 | 0.470 / +0.013 | 0.175 / 0.588 / +0.167 | 0.344 / 0.603 / +0.065 |
| log z_b 1.8 H, z0_u 0.05 H | 0.111 / 0.486 / −0.260 | 0.424 / −0.120 | **0.497 / 0.593 / +0.016** | 0.434 / 0.581 / −0.099 |
| … + tall | 0.187 / 0.408 / −0.225 | 0.424 / −0.097 | 0.500 / 0.598 / +0.015 | **0.469 / 0.631 / −0.085** |
| log z_b 1.8 H, z0_u 0.1 H | 0.091 / 0.498 / −0.279 | 0.419 / −0.132 | 0.503 / 0.596 / −0.025 | 0.366 / 0.602 / −0.137 |
| … + tall | 0.136 / 0.328 / −0.248 | 0.404 / −0.113 | 0.512 / 0.601 / −0.025 | 0.406 / 0.641 / −0.124 |
| log z_b 2.5 H, z0_u 0.05 H | 0.091 / 0.492 / −0.265 | 0.429 / −0.122 | 0.506 / 0.594 / +0.010 | 0.419 / 0.583 / −0.103 |
| … + tall | 0.172 / 0.409 / −0.231 | 0.419 / −0.101 | 0.512 / 0.598 / +0.009 | 0.469 / 0.632 / −0.089 |
| log z_b 2.5 H, z0_u 0.1 H | 0.086 / 0.506 / −0.284 | 0.409 / −0.135 | 0.478 / 0.597 / −0.034 | 0.347 / 0.606 / −0.145 |
| … + tall | 0.131 / 0.329 / −0.255 | 0.404 / −0.118 | 0.487 / 0.602 / −0.035 | 0.375 / 0.643 / −0.133 |
| exp (a = 9.6 λf) | 0.101 / 0.392 / −0.287 | 0.379 / −0.137 | 0.034 / 0.226 / −0.243 | 0.034 / 0.579 / −0.321 |
| … + tall | 0.141 / 0.164 / −0.264 | 0.424 / −0.123 | 0.031 / 0.229 / −0.243 | 0.047 / 0.428 / −0.325 |

**No arm meets the declared criterion** (E's bias halved with no D row failing V2): every canopy arm
fails D.

1. **The district slowdown is real and is what E misses.** The shifted-log background with literature-
   range constants (z_b 1.8–2.5 H, Cheng et al.; z0_u 0.05 H) takes E before construction from q 0.175 /
   bias +0.168 to q ≈ 0.50 / bias ≈ +0.01, and raises R in E after (0.52 → 0.58). z0_u = 0.1 H already
   over-slows E after (−0.14); z_b matters little.
2. **Applied without regard to density it wrecks D**, whose open streets need no slowdown (D bias
   −0.16 → −0.26 to −0.28). λp does not separate the cases (0.41–0.44); λf does (D 0.13–0.18, E 0.30–0.36).
3. **The exponential (canopy-average) law is far too slow in both**, as stated in advance: it counts the
   wakes a second time.
4. **The tall-zone overshoot was the missing slowdown.** On an E-appropriate background the zone
   improves E after (q 0.434 → 0.469, R 0.581 → 0.631, |bias| 0.099 → 0.085) instead of overshooting; in
   D it helps on the approach-flow background. Its own constants are not the problem, so they were not
   varied.

### Decision options

- **Commit the code-2 tall-building zone as experimental and opt-in** (as on `wake=3`): its D gains
  are large, and the E-after failure is explained by, and reverses with, the missing district slowdown.
- **The mean-flow limitation needs a density-aware district background.** No accessible literature gives
  the switch between "open streets near the approach flow" (D: wide straight streets, λf ≈ 0.15) and
  "district slowdown" (E: λf ≈ 0.33); the z0 peak / regime transition near λf ≈ 0.2–0.3 is the candidate.
  Any rule chosen on two development cases is a fit, so it must be declared first and judged on the
  held-out Case C (not looked at here) before it enters the package. Not implemented.

## 10. Decision and the default package (2026-12-04)

**User decision.** End users make no simulation choices: treatments enter only as defaults that select
themselves from the input model. Nothing from sections 8–9 is committed until the combined default
package is validated. The package: the tall-building zone on code 2 (eligibility from building height
against neighbours), a density-aware district background (below), edge diffusion with the far wake
kept (0.072), and the canyon end fade.

### 10.1 Density-aware district background (declared before any Case C geometry or score is computed)

U(z) = (1 − w) U_a(z) + w U_c(z), with U_a the approach profile and U_c the shifted-log canopy profile
below z_b (`canopy`): z_b = 1.8 H (Cheng et al. roughness-sublayer depth), z0_u = 0.05 H (the lower
rule-of-thumb value; 0.1 H over-slowed E after, section 9). H is the area-weighted mean building height
and λf the frontal area index for the wind direction, both within 200 m. The weight follows the flow
regime: w = smoothstep((λf − 0.2) / (0.3 − 0.2)), 0 below λf = 0.2 and 1 above 0.3, the band where the
roughness length peaks and wake interference gives way to skimming flow (Grimmond and Oke 1999;
Macdonald et al. 1998; band quoted from those papers' summaries, not checked against the originals).

D (λf 0.13–0.18) and E (0.30–0.36) fall on either side of the band, so they cannot test the band; they
only check that the rule reproduces section 9 (D ≈ control, E ≈ `log z_b 1.8 H, z0_u 0.05 H`).
**Held-out test, Case C** (blocks with a centre building of 0H/1H/2H; three directions), with and
without the tall-building zone, at 2 m: the background passes if C's K rows keep q and R within 0.01 of
control in every state and the mean |bias| over the states does not grow. Its λf decides whether the
background acts there at all; that is part of the test.

### 10.1 results (2026-12-04)

`validation/district_background.py`; runs in `validation/output/district/`, log in
`validation/output/district_background.log`. Weights: D λf 0.13–0.18 → w = 0; E λf 0.30–0.36 → w = 1;
**C λf 0.025–0.045 → w = 0 in every configuration** (its blocks stand in open ground within 200 m).

| Comparison (K) | control | control + tall | district | district + tall |
|---|---|---|---|---|
| C 0H | q 0.333 R 0.521 b +0.015 | same | same | same |
| C 1H | q 0.294 R 0.391 b −0.031 | same | same | same |
| C 2H | q 0.253 R 0.193 b −0.143 | **q 0.292 R 0.196 b −0.125** | = control | = control + tall |
| D | q 0.237 R 0.426 b −0.163 | q 0.288 R 0.520 b −0.093 | = control | = control + tall |
| E before | q 0.175 R 0.583 b +0.168 | q 0.175 R 0.588 b +0.167 | q 0.497 R 0.593 b +0.016 | q 0.500 R 0.598 b +0.015 |
| E after | q 0.347 R 0.524 b +0.045 | q 0.344 R 0.603 b +0.065 | q 0.434 R 0.581 b −0.099 | q 0.469 R 0.631 b −0.085 |

The declared held-out test **passes trivially and is uninformative**: C is far below the band, so the
background never acts there. No AIJ case lies inside 0.2 < λf < 0.3, so the band itself has no
independent test. The rule behaves as intended at the two ends (D untouched, E corrected).

**Held-out evidence for the tall-building zone:** in C 2H (centre block twice the height, the only C
state with an eligible building) it raises q 0.253 → 0.292 and lowers |bias| 0.143 → 0.125; 0H and 1H are
unchanged (no eligible building).

**Open before the default package can be built:** (1) the district background must act locally in the
package (λf and H per neighbourhood in a real city, not one inflow per case); (2) the λf band has no
independent test.

### 10.2 District background in the package, and the default-package campaign (declared 2026-12-04)

`Parameterizations(district_background=True)` (`src/qes_core/winds/DistrictBackground.{h,cpp}`) applies
rule 10.1 locally: H and λf from the buildings within 200 m of each point (centroids on a 10 m grid), the
blend applied to the initial field before any zone, and the tall-building zone's reference speed taken
from the background at the tower. Fast screen on the native version (2 m): D unchanged (K q 0.24, bias
−0.16); E before q 0.28, bias +0.11 (uniform-inflow test: 0.497, +0.016); E after q 0.36, bias −0.04
(0.434, −0.099). The difference: E's model city ends 200 m from its centre, so each probe's own
neighbourhood includes open ground (probe λf median 0.25 before / 0.27 after construction; weight median
0.49 / 0.83), whereas the uniform test used the probes' centre. The radius is not tuned.

**Default package:** `tall_buildings=1, district_background=True, edge_diffusion=0.072,
edge_diffusion_keep_far_wake=True, canyon_end_fade=True` (on `wake=2`). Control: today's defaults.
Full 92-run campaign (A–E, 2 m and 1 m, all 16 E directions) and the 1 m / 2 m comfort demo.

- **P1** held-out A and B, K: q and R within 0.01 of control at both spacings.
- **P2** development D and E, thermistor K and H(|U|), at both spacings: the mean q over D, E before and
  E after rises by at least 0.03 and their mean |bias| falls; no single row loses more than 0.03 in q or
  R. (A package moves many rows at once, so this replaces the 0.01-per-row rule used for single options.)
- **P3** windy tails (D, E, both spacings): no worsening beyond max(1/n, 0.01).
- **P4** held-out C, K: q and R within 0.01 of control in every state at both spacings.
- **P5** comfort demo (no measurements, report only): walking-or-worse and unsafe shares at 1 m and 2 m,
  open-ground steps at 247.5° and 270°, and the 1 m vs 2 m gap.
The package becomes the default only if P1–P4 pass.

### 10.2 results: the default package (2026-12-04)

`validation/output/package/compare-{full,full-tail}.md` (92 runs per arm); comfort demo captures in the
session scratchpad (`ed/pkg`).

| Gate | Result |
|---|---|
| P1 held-out A, B | **pass** (A q +0.011, R +0.009–0.012; B q +0.013 / −0.004, R +0.005–0.009) |
| P2 development headline | **pass**: mean q over D, E before, E after 0.230 → 0.284 (2 m), 0.228 → 0.291 (1 m); mean \|bias\| 0.133 → 0.072, 0.139 → 0.077; largest single loss E-before R −0.023 |
| P3 windy tails | **fail**: E after −0.118 → −0.210 (slow share 0.27 → 0.42) at both spacings; E before slow share 0.04 → 0.09; D improves −0.416 → −0.275 (0.80 → 0.45) |
| P4 held-out C | **fail**: 1H R 0.391 → 0.361 (2 m), 0.374 → 0.324 and q 0.306 → 0.283 (1 m); 2H gains (q 0.253 → 0.325); 0H gains q |
| P5 comfort demo (report) | open-ground steps −88 % / −71 % (247.5° / 270°); walking+ 0.94 → 0.67 % (1 m), gap 0.67 → 0.48 pp; unsafe 0.28 → 0.10 % (1 m); mean speed −9 %; mean-only class change 21.8 % |

Row detail (K, 2 m): D q 0.237 → 0.298, R 0.426 → 0.523, bias −0.163 → −0.091; E before q 0.161 → 0.227,
bias +0.176 → +0.124, R 0.515 → 0.492; E after q 0.293 → 0.328, bias +0.060 → +0.002; D split fibre fails
FAC2 / FB / slope (the mean vector near the tower at 0°).

**By the declared rule the package does not become the default.** Attribution from the
single-component campaigns:

- **P4 (C 1H) is the edge diffusion + canyon fade pair:** the same numbers as `fade-keep` alone
  (q 0.306 → 0.283, R 0.374 → 0.324 at 1 m); neither the tall zone (no eligible building in 1H) nor the
  district background (w = 0 in C) acts there.
- **P3 (E tails) is the district background,** and partly my choice of the tall zone's reference speed:
  alone, the tall zone improved E after's tail (−0.118 → −0.001). In the package the zone's reference is
  the district-slowed background at the tower, so its corner streams shrink with the district factor;
  Reiter's ratios are relative to the undisturbed flow at that height, and corner streams bring down air
  from above the canopy. The district background also slows E's windiest exposed streets, which a
  200 m density average does not distinguish (E before's slow share 0.04 → 0.09 has no tower).

## 11. Acceptance gates, revised (adopted 2026-12-04)

The per-row gates used so far (0.01 on every score) were below the sampling noise of most rows: a paired
bootstrap of the package campaign gives 95 % half-widths of about ±0.07 for D's q, ±0.025 for E's and C's,
and ±0.17 for D's split fibre. With six scores on 8–10 rows at two spacings, almost any real change failed
somewhere. The user adopted these gates for every campaign from now on; earlier verdicts stand as recorded
under the gates declared for them. Code: `validation/aij/gates.py` (tests `validation/tests/test_gates.py`);
`validation/edge_diffusion_comparison.py` and `validation/gradient_comparison.py` use them by default
(`--declared-gates` reproduces the earlier rules).

1. **Paired bootstrap over probes** (all directions of a probe together; 2000 resamples, fixed seed):
   the 95 % interval of each change, candidate minus control on the same probes.
2. **Gated scores:** q, R and |bias|; on the windiest 10 % of measured values the underprediction
   min(0, relative bias) and the share more than 20 % too slow. FAC2, FB and slope are reported only.
3. **Harm** = the interval excludes zero in the harmful direction **and** the change is beyond the margin:
   q or R −0.03, |bias| +0.02 (K), tail underprediction −0.03, slow share +0.05.
4. **Not resolvable** = the interval's half-width exceeds the margin: reported, not gated; changes there
   that are significant beyond the margin are listed beside the harms.
5. **Instrument-consistent:** thermistor rows are judged on H(|U|) = √(|U|² + floor), the AIJ thermistor
   operator; mean K is reported beside it.
6. **Held-out A, B, C:** no harm. **Development D, E:** no harm, and for a default a **benefit**: the mean
   change of q over D thermistor, E before and E after has a 95 % interval above zero, and the mean change
   of |bias| is not harm.

**The default package under these gates** (illustration; the package was judged on P1–P5 and does not
become the default): benefit passes at both spacings (mean Δq +0.049 [+0.014, +0.080] at 2 m, +0.056
[+0.024, +0.085] at 1 m; mean Δ|bias| −0.042 / −0.044); harm on C 1H R at 1 m and on E after's windy-tail
underprediction at both spacings (−0.086 [−0.101, −0.073]); E after's slow share (+0.12 [+0.07, +0.20]) is
significant but not resolvable. The D split-fibre and E-before R "failures" of the old gates are not harm.
Tables: `validation/output/package/revised-{full,full-tail}.md`.

### 11.1 Earlier AIJ verdicts re-scored under the revised gates (post hoc, 2026-12-04)

Stored records, each arm against its own campaign's control (same build); 1000 resamples. Not a
verdict: candidates worth re-running under declared conditions. City mechanism gates (G1–G4, S0–S3)
are deterministic and are not affected.

| Option (campaign) | Old verdict | Revised gates |
|---|---|---|
| edge diffusion 0.072 (G5, fast + grid + tail) | V3 fail (2 of 20 D tail points) | no harm; small benefit (mean Δq +0.007 [+0.001, +0.014]) |
| edge diffusion 0.072-keep (G5) | V3 fail (D tail), E after mean | no harm; no measurable benefit (+0.003 [−0.001, +0.009]) |
| canyon fade (S4, fast) | V2 fail (D split-fibre FAC2) | **harm: C 1H q −0.036, R −0.037 (2 m)** |
| canyon fade + keep (S4 fast; full campaign) | V2 / V3 fail (D) | fast: no harm; **full: harm C 1H R −0.049 (1 m)** |
| tall zone on wake=2 (section 8) | T1 (0°) and T2 fail | no harm (fast, grid, tail); no measurable q benefit (−0.006 [−0.039, +0.028]); its gains are in D's bias and tail and C 2H |
| `fixed_8m` turbulence on AIJ (step 3) | T2 (D FB) and T3 (E after tail) fail | **no harm**; turbulence-inclusive rows improve broadly: R +0.03 to +0.13 (D, E, held-out C), \|bias\| −0.03 to −0.05 (C, E); E after tail −0.018 within the margin |

Candidates: `fixed_8m` as the default turbulence gradient (the comfort product already uses it); the
tall zone and edge diffusion (keep) as package parts. Canyon fade stays out: its C 1H harm is real.

## 12. Next round: reduced default packages and the turbulence gradient (declared 2026-12-04 before any run)

**Code change before the runs (design correction, section 10.2):** the tall-building zone takes its
reference from the undisturbed approach flow, captured before the district background is applied, as
Reiter's ratios are defined; it no longer scales with the district factor. Canyon fade is out (real
held-out harm, section 11.1).

**Arms** (one build; full 92-run campaign, A–E at 2 m and 1 m, all 16 E directions; gates of section 11):

| Arm | Settings |
|---|---|
| control | today's defaults (`wake=2`, `local` turbulence gradient) |
| PA | `tall_buildings=1`, `edge_diffusion=0.072`, `edge_diffusion_keep_far_wake=True` |
| PB | PA + `district_background=True` |
| T8 | defaults with `Turbulence(horizontal_gradient="fixed_8m")` |

**Decision rules.**
- PA / PB become the default candidate if, at both spacings: no harm on A, B, C (held out) or D, E
  (thermistor rows through H(|U|), split fibre and A/B as measured), no harm on the windy tails of D and
  E, and the benefit test passes (mean Δq over D, E before, E after with its 95 % interval above zero). If
  both qualify, PB is preferred only if it is better than PA on E's mean |bias| beyond the margin (0.02)
  with no extra harm; otherwise PA (fewer parts).
- T8 becomes the default turbulence gradient if every mean-speed comparison is bitwise unchanged, the
  turbulence-inclusive rows (A/B k, C/D/E √(U²+2k)) show no harm at either spacing, the windy tails of
  √(U²+2k) show no harm, and the benefit test over D, E before and E after √(U²+2k) passes.
- The comfort demo (1 m and 2 m) is run for PA and PB and reported (walking-or-worse, unsafe share,
  open-ground steps, 1 m vs 2 m gap); no gate.
- Nothing becomes a default or is committed without the user's decision on these results.

### 12 results (2026-12-04)

Full campaign, 92 runs per arm, no failures; fingerprint `602e45e4…`. Reports:
`validation/output/round12/compare-{full,full-tail}.md`, `validation/output/round12grad/compare-{full,full-tail}.md`.

**PA (tall zone + edge diffusion): fails.** Harm on E after construction at 1 m (q −0.034
[−0.057, −0.013]); |bias| also rises there (+0.016 at 1 m, +0.017 at 2 m, under the margin). Benefit
fails at both spacings (mean Δq −0.003 at 1 m, −0.008 at 2 m). Without the district background the
tall zone's corner streams add speed to a district that is already too fast.

**PB (PA + district background): passes every rule.**
- No harm on any row or tail at either spacing. A, B, C and D are identical to PA (λf below the band,
  weight 0 everywhere: the self-selection works as designed).
- Held out: A K q +0.011, |bias| −0.010 to −0.013; B within noise; C (H(|U|)) q +0.011 to +0.025,
  R +0.007 to +0.016, |bias| −0.009 to −0.013 at all three heights.
- D thermistor (H(|U|); n/r, 198 pairs): R +0.10 to +0.11, |bias| −0.032, windy-tail relative bias
  +0.13, share > 20 % too slow −0.30. This is the original Case D target; the direction is clear but the
  sample is too small to resolve at the margins.
- E before: q +0.052 to +0.057, |bias| −0.044 to −0.047, R −0.025 (interval includes zero).
  E after: q +0.045 / +0.052, R +0.067 to +0.074, |bias| −0.028 to −0.030; windy tail +0.024 / +0.025
  (the 10.2 tail failure, −0.118 → −0.210, is gone: the approach-flow reference was the cause).
- Benefit: 1 m Δq +0.043 [+0.012, +0.071], 2 m +0.034 [+0.001, +0.065] (marginal at 2 m); Δ|bias|
  −0.036 / −0.034.
- PB beats PA on E |bias| by 0.046 (after) and 0.042 (before), beyond the 0.02 margin with no extra
  harm: PB is the default candidate.

**T8 (`fixed_8m` turbulence gradient): passes every rule.** Mean-speed comparisons bitwise unchanged;
no harm; benefit 1 m Δq +0.028 [+0.016, +0.041], 2 m +0.031 [+0.021, +0.042], Δ|bias| −0.024 at both.
Largest gains on C (R +0.08 to +0.22, |bias| −0.03 to −0.08). Small adverse changes, all under their
margins: D |bias| +0.007 / +0.009; E-after windy-tail −0.027 at 1 m (interval excludes zero, margin 0.03).

**Comfort demo (reported, no gate; Lawson 2019, 16 directions).**

| Arm | Mean-only class change vs control, 1 m | Standing share 1 m | Walking+ 1 m / 2 m | Unsafe 1 m / 2 m | Open-ground steps 247.5° / 270° | Wall 1 m / 2 m |
|---|---|---|---|---|---|---|
| control | — | 41.4 % | 0.94 / 0.26 % | 0.28 / 0.10 % | 1159 / 555 | 53.5 / 16.4 s |
| PA | 6.0 % | 34.0 % | 0.88 / 0.26 % | 0.18 / 0.09 % | 491 / 498 | 73.7 / 18.9 s |
| PB | 18.7 % | 22.9 % | 0.78 / 0.23 % | 0.15 / 0.08 % | 455 / 429 | 67.5 / 18.7 s |

PB moves a fifth of the demo map one class calmer (standing → occasional sitting), mostly through the
district background.

**Caveats.**
1. The district background's constants (z0 = 0.05 H) were chosen on E (section 9), and E carries most
   of PB's benefit. No held-out case is dense enough to test it, and none lies in the λf band 0.2–0.3.
   The demo city's 18.7 % class change rests on that untested range.
2. PB and T8 were run separately. T8 changes only turbulence and PB only the mean flow, but the
   K_scalar rows combine both, so their joint effect is untested.

## 13. Combined check: PB with the fixed_8m gradient (declared 2026-12-04 before any run)

PB and T8 passed section 12 separately. One arm combines them: PB's settings with
`Turbulence(horizontal_gradient="fixed_8m")`, full 92-run campaign, gates of section 11, against the
section-12 control (same build, fingerprint `602e45e4…`).

- **C0 (mechanism):** `fixed_8m` changes only turbulence, so every mean-speed comparison of PB+T8 must be
  bitwise identical to PB's. If it holds, PB's section-12 verdict on the mean rows (K through H(|U|), split
  fibre, A/B K) carries over unchanged.
- **C1:** turbulence-inclusive rows against the control (A/B k; C, D, E thermistor √(|U|² + 2k)): no harm
  at either spacing.
- **C2:** windy tails of D and E √(|U|² + 2k) against the control: no harm.
- **C3:** benefit over D, E before and E after √(|U|² + 2k) against the control passes at both spacings.
- Reported, not gated: the same rows against PB alone and T8 alone, to show whether the two gains add up.

If C0–C3 hold, the recommendation is PB + `fixed_8m` as the self-selecting default. The user decides, and
nothing is committed before that. If C0 fails, stop and find the coupling.

### 13 results (2026-12-04)

92 runs, no failures, same fingerprint. Reports are in `validation/output/round13/compare-{full,full-tail}-{local,PB,fixed_8m}.md`
(base arm in the file name, candidate PB-T8) and `compare-full-local-PB.md` (PB alone against the control, added
after the run to locate the A k change).

- **C0 passes:** all mean-speed comparisons are bitwise identical to PB's, so PB's section-12 verdict on the mean
  rows stands.
- **C1 passes:** no harm at either spacing against the control.
  - √(|U|² + 2k) gains: C q +0.03 to +0.07, R +0.05 to +0.25, |bias| down to −0.10; D q +0.106, R +0.13,
    |bias| −0.07; E before q +0.073 / +0.076; E after q +0.048 / +0.054, R +0.13 to +0.14, |bias| −0.07.
  - Several large gains are marked n/r only because their intervals are wider than the margin.
  - **Flag (significant, not resolvable, so not gated):** held-out A turbulence k at 2 m, q −0.038 [−0.075, −0.005]
    (0.081 → 0.043, i.e. 15 → 8 of 186 probes). It comes from PB (alone −0.022; with T8 against T8 alone −0.048,
    which would be harm on q and R), and within PB from edge diffusion alone: with `tall_buildings=1` or
    `district_background=True` alone Case A is bitwise unchanged (an isolated building is not eligible for the
    zone, and its λf is far below the band); with edge diffusion (0.072, keep) alone k changes by up to 7.5
    (checked after the run, 2 m, 0°). At 1 m: −0.005. The model has no skill on this row in any arm (q ≤ 0.09,
    slope 0.04, FB −1.24: k far too high everywhere), so the change moves a handful of probes in a row that is
    already wrong for a structural reason.
- **C2 passes:** no tail harm; D windy-tail relative bias +0.146, share > 20 % too slow −0.35 to −0.40; E after +0.018 / +0.026.
- **C3 passes:** benefit 1 m Δq +0.076 [+0.050, +0.101], 2 m +0.079 [+0.052, +0.104]; Δ|bias| −0.072 at both.
- **Additivity (reported):** PB-T8 against T8 alone gives Δq +0.048; PB-T8 against PB alone gives +0.025 / +0.028.
  These are close to the separate gains, so apart from the A k row there is no material interaction.

Verdict under the declared rules: PB + `fixed_8m` qualifies as the self-selecting default. Open items for the
user's decision: the A-k flag, and the district background's untested λf band (section 12, caveat 1).

### 13.1 Decision (2026-12-04)

The user adopted PB + `fixed_8m` as the default, accepting the Case A turbulence flag (from edge diffusion)
and the district background's caveat (z0 chosen on E; no case inside the λf band), both to be documented.
`wind.Parameterizations()` resolves the package with `wake=2` (and to off with other wake codes or `wake_blend`,
the combinations not validated); `wind.Turbulence()` and the comfort `gust_gradient` default to `fixed_8m`. The
validation archive keeps its identities: RunSpec settings are relative to `runspec.REFERENCE_PARAMETERIZATIONS`
(the earlier model), and `run_full_validation.py` runs the shipped model unless `--reference-model` is given.
