# Transported speed field and coarse momentum correction: findings and plan

Revision 4, 2026-11-17, on `main` 5f84efc (0.1.0b7, native identity df09ee9d). History: revision 1 2026-11-16;
revisions 2–3 2026-11-17 (a newcomer read); revision 4 2026-11-17 merges `MOMENTUM_PLAN.md` revision 2
into §4 P2, so that this file is the only plan needed (§11).

**Status.**

- **Prototype A:** done and rejected as a correction method. Its code is in `research/transport_field/`.
- **P0:** done in `validation/`.
- **P1:** not started.
- **P2:** not started. It is specified completely in §4; its starting code is in `research/momentum/`.
- **Decisions 1–6 in §7:** agreed on 2026-11-17.
- **Nothing in `src/` has changed.**

**Reading order for a developer.** Read §0, then §9 (the tasks, in order), then the section of the task.
§1–§3 are the evidence behind the choices; §4 P2 is the momentum specification.

## 0. Summary

**Question.** The error maps `validation/output/full/D_1_error_maps.png` and `E_1_error_maps.png` show
three errors: Case E is too fast almost everywhere, the simulated pattern is sharper than the measured one,
and the speed-up beside tall buildings is missing (Case D at oblique angles, the new Case E tower). The
hypothesis (prototype A) was that all three come from the missing momentum budget, and that a transported
"available speed" q could correct them. In that model, q is carried by the solved flow, lost to drag and
walls, mixed by turbulence and refilled from above.

**Answer: right about the cause of the level error, wrong about the vehicle.**

- **The Case E level error is a fetch effect.** In E-before, where a building stands within 10 m upwind
  of the probe, dtcc-qes is right on average. With a longer open fetch it is 0.18–0.30 too fast at 2 m
  (0.19–0.31 at 1 m, in the P0 report). The model returns to the free approach flow within about 20 m
  of the last building, and the measured speed does not (§3.2). The transported budget is the only model
  tested that removes this dependence. The shipped `wake=3, tall_buildings=1` option only lowers the
  level; its error still rises with fetch as steeply as the default's.
- **A transported scalar without pressure lowers speeds where they should rise.** The prototype ran in
  12 configurations: the predeclared constants, both drag forms, two input variants, and one-at-a-time
  changes over the literature ranges. Four of them were also run on held-out Case C. In every
  configuration:
  - Case D comes out too slow, and so does Case C in all four that ran on it.
  - The tower responses have the wrong sign or none: Case E −0.03 to −0.11 against +0.33 measured
    (12 configurations), Case C −0.02 to 0.00 against +0.18 (4 configurations).
  - The correlation with the measurements in Case E falls.

  Its one consistent gain, E before construction, is a level shift in the one case where dtcc-qes was
  too fast. Against the shipped `wake=3, tall_buildings=1` scalar speed it loses on Case D, E-after and
  both tower responses (§2).
- **Most of the Case D "too slow" in the old map is the instrument.** At the 33 points measured with
  both probes, the thermistor reads 0.10 U_H more than the split fibre's mean-vector speed. Passed
  through a thermistor operator fitted there, dtcc-qes's overall Case D bias falls from −0.16 to −0.04.
  By direction it is too fast at 0° (+0.08) and too slow at 22.5° and 45° (−0.08, −0.12). The oblique
  values assume the 0° relation holds there (§3.1).
- **The AIJ approach flows are not in surface-layer equilibrium near the floor.** Three estimates of the
  friction velocity differ by a factor of three (§3.5). Every model that transports momentum or
  turbulence from this inflow inherits the choice.

**Plan (§4).**

- **P0 (done):** the validation compares like with like, and reports the error by upwind fetch.
- **P1:** make the inflow turbulence consistent and testable: first a check in the validation (P1a), then
  request R11 in native code (P1b).
- **P2:** a momentum correction with pressure on a 4 m grid. The diagnostic field is restricted to the
  coarse grid, a steady mixing-length RANS is relaxed there, and only the change is carried back to the
  fine grid and re-projected. A coarse-only arm is tested beside it.
  - **Runtime budget:** Case E at 2 m within 12 s per direction (20 s hard limit).
  - **First gate:** a solver spike that proves this budget is reachable.
  - **Origin:** formerly `MOMENTUM_PLAN.md`, amended with the prototype's lessons.
- **P3:** a street-canyon momentum balance, only if the momentum line stops.

Rejected (§5): the transported scalar as a correction, any recalibration on AIJ data, and per-case
tuning of constants.

---

## 1. Prototype A

### 1.1 Model

`research/transport_field/transport.py`. It solves for a steady scalar speed scale q (m/s) on the solved
dtcc-qes field of each run:

    a · ∇q = ∇·(ν_t ∇q) − drag − wall friction        (no interior source: 0 ≤ q ≤ max U_in)
    a = c · U*                                          (U* the dtcc-qes velocity; c the correction below)

**Turbulence.** A one-equation k–l closure with C_μ = 0.09 and no adjusted constant:

    a · ∇k = ∇·(ν_t ∇k) + ν_t |∇q|² + ½ C_D a_f |q|³ − C_μ^¾ k^{3/2} / l
    ν_t = C_μ^¼ l √k

- l is the smaller of κ × (distance to the nearest surface) and the free length of the approach profile
  (u*/|dU_in/dz|).
- The wall friction is the log law on ground and roof cells.
- The top boundary supplies the constant stress u*².
- The inflow turbulence is k_in = u*²/√C_μ.
- The first configuration (`central`, a mixing-length closure without the k equation) gave the same
  picture and is not tabulated.

**Drag.** Two forms were tested.

- **Local** (canopy-model form): ½ C_D a_f |q| q, where a_f is the frontal area density placed at the
  leeward faces and spread over a 10 m neighbourhood. C_D = 2.0, referenced to the local canopy speed
  (Coceal & Belcher 2004, from Cheng & Castro 2002; Santiago & Martilli 2010 give 1.85).
- **Approach** (bluff-body form): each windward face removes ½ C_D q_w² per unit area, with q_w the speed
  that face sees. The deficit is released behind the leeward face on the same wind ray. C_D = 1.2 for a
  surface-mounted cube referenced to the approach speed (Macdonald, Griffiths & Hall 1998).

**Coupling to the solved field.** The speed is K_qes · c, with c = (q/U_in(z)) / r̄, where r̄ is
dtcc-qes's own neighbourhood-mean speed ratio. The budget sets the neighbourhood mean; dtcc-qes keeps
the pattern. This is scored as "matched" (mean-vector speed) and "matched_s" (√(K² + 2k), the quantity
a thermistor reads).

**Pre-registration.** All constants and their ranges were written into the code before the first
comparison with measurements: C_D local 2.0 (1.2–3.0), C_D approach 1.2 (1.0–1.4), kernel 10 m (5–20),
mixing-length factor 1 (0.5–2).

### 1.2 Numerics and verification

| Check | Result |
|---|---|
| Empty-domain homogeneity over a 600 m fetch, the measured inflows of D, E and C, tail-roughness stress | q stays within 1.5 % of U_in for D and E, and within 4.3 % for C |
| The same with the profile-fit stress (§1.3) | Not homogeneous near the ground: −14 % in the lowest cell (0.5 m), −4 to −6 % at 2 m, +2 % at 6 m, below 0.5 % above 18 m |
| Transport grid: 4 m (the default, 2 × 2 blocks of the solved 2 m cells) against 2 m, Case E before, W | At the probes: mean difference 0.009, largest 0.049, correlation 0.993 |
| Linear solver | Jacobi-preconditioned BiCGSTAB returned success (`info = 0`) with a true relative residual of 3.6e4 on an upwind operator (fine Case D empty domain). Every solve now checks its true residual and falls back to downstream-ordered Gauss–Seidel sweeps |
| Picard iterations (lagged ν_t, drag and c, relaxation 0.5) | Local drag converges in 9–10, change < 2e‑3 U_ref. The non-local approach form needs 20, and ground cells were still moving by 0.05 U_ref after 20 |
| Run time per direction, SciPy, three runs in parallel on a loaded 14-core machine | Case E 13–36 s, Case D 27–66 s, Case C 11–32 s; the profile-fit variants take 1.6–1.8 times as long |

### 1.3 Inputs

The first configurations took the approach-flow stress from the wall law at the first layer, using the
profile's lower-tail roughness (z0 = 3.5e‑5 m in D, 1.4e‑4 m in E).

The "profile-fit stress" configurations instead use the friction velocity of a log fit to the whole
profile, the value dtcc-qes uses for its wake inflow turbulence (`profiles.friction_velocity`). It is
1.8–2.5 times larger, which roughly doubles the mixing length aloft (Case E at 10 m: 1.8 → 3.7 m).

With that stress the measured profile is no longer homogeneous near the ground (§1.2). The variants
therefore carry up to about 5 % of added shelter at 2 m that no building causes. That is small next to
the errors in §2.

---

## 2. Results

Scores are at the 2 m grid; the P0 report in §4 is at 1 m. q is the hit rate; bias is model minus
measured; R is correlation. Case C (all three centre heights) is held out. "–" means the configuration
was not run on Case C.

**Sources.**

- The prototype rows (all 12 configurations, both scorings) come from `summarize.py`; tracked copy:
  `research/transport_field/evidence/summary.md`.
- The two `wake=3, tall_buildings=1` rows come from `options_scores.py`; tracked copy:
  `evidence/options_scores.md`.

| Variant | E-before q / bias / R | E-after q / bias / R | D thermistor q / bias / R | D mean by angle (measured 0.40 0.46 0.50) | E tower ΔK (measured +0.33) | C 1H q / bias / R (held out) | C 2H−1H ΔK (measured +0.18) |
|---|---|---|---|---|---|---|---|
| dtcc-qes default (parent) | 0.16 / +0.18 / 0.51 | 0.29 / +0.06 / 0.46 | 0.24 / −0.16 / 0.43 | 0.37 0.25 0.25 | +0.01 | 0.29 / −0.03 / 0.39 | +0.02 |
| `wake=3, tall_buildings=1`, vector | 0.35 / −0.06 / 0.54 | 0.29 / −0.14 / 0.62 | 0.33 / −0.16 / 0.45 | 0.33 0.29 0.28 | +0.16 | 0.24 / −0.28 / 0.33 | +0.09 |
| `wake=3, tall_buildings=1`, `scalar_speed()` | 0.45 / +0.03 / 0.52 | 0.45 / +0.01 / 0.67 | 0.52 / −0.03 / 0.56 | 0.44 0.42 0.41 | +0.31 | 0.46 / −0.04 / 0.34 | +0.16 |
| A, local C_D 2.0 (predeclared), matched | 0.22 / −0.15 / 0.35 | 0.08 / −0.28 / 0.35 | 0.09 / −0.29 / 0.31 | 0.21 0.14 0.14 | −0.05 | 0.34 / −0.32 / 0.53 | 0.00 |
| A, local, profile-fit stress, matched_s | 0.48 / 0.00 / 0.32 | 0.34 / −0.13 / 0.27 | 0.21 / −0.22 / 0.23 | 0.27 0.21 0.21 | −0.06 | 0.46 / −0.22 / 0.52 | 0.00 |
| A, approach C_D 1.2, matched_s | 0.46 / +0.01 / 0.32 | 0.33 / −0.14 / 0.21 | 0.14 / −0.26 / 0.21 | 0.19 0.19 0.22 | −0.07 | 0.32 / −0.33 / 0.36 | −0.01 |
| A, approach, profile-fit stress, matched_s | 0.39 / +0.09 / 0.34 | 0.39 / −0.06 / 0.22 | 0.21 / −0.23 / 0.20 | 0.21 0.21 0.24 | −0.08 | 0.35 / −0.29 / 0.37 | −0.01 |
| A, local C_D 3.0, matched_s | 0.33 / −0.11 / 0.25 | 0.14 / −0.24 / 0.21 | 0.12 / −0.28 / 0.18 | 0.21 0.16 0.16 | −0.06 | – | – |
| A, approach mixing ×0.5, matched_s | 0.31 / −0.10 / 0.25 | 0.14 / −0.24 / 0.22 | 0.06 / −0.33 / 0.18 | 0.13 0.12 0.14 | −0.05 | – | – |
| A, approach mixing ×2, matched_s | 0.28 / +0.17 / 0.37 | 0.39 / +0.02 / 0.20 | 0.30 / −0.14 / 0.22 | 0.32 0.29 0.32 | −0.08 | – | – |

The "E tower ΔK" column is the mean change, after minus before, at the 9 probes within 0.5 × the tower
height (31 m) of the new 60 m tower, over 16 directions (`research/transport_field/evaluate.py`,
`tower_site`). `docs/tall-buildings.md` uses a 30 m radius and gets +0.262 measured. The Case C column
is the change within about 29 m of the centre block (76 probes).

Ranges over the configurations and both scorings (all 12 for D and E; the four local and approach
configurations, with either stress, for Case C):

1. **Case E before construction.** The hit rate rises from 0.16 to as much as 0.48, but falls to 0.13
   with C_D 3.0. R falls from 0.51 to 0.25–0.40 in every configuration.
2. **Case E after construction.** The bias runs from −0.31 to +0.02; only the doubled mixing length is
   not too slow. R falls from 0.46 to 0.20–0.36 in every configuration.
3. **Case D.** Every configuration is too slow (bias −0.14 to −0.34). R is 0.16–0.45 against the
   parent's 0.43; the one higher value (kernel 20 m, 0.45) has a hit rate of 0.04.
4. **Held-out Case C.** All four configurations are too slow: bias −0.11 to −0.35 at 0H, −0.22 to −0.44
   at 1H, −0.34 to −0.58 at 2H. R is about the parent's at 0H (0.47–0.56 against 0.52). At 1H it
   ranges from 0.36 to 0.53, and some configurations beat the parent's 0.39. At 2H it is worse (−0.06 to
   0.18 against 0.19).
5. **The tower responses have the wrong sign or none:** Case E −0.03 to −0.11 against +0.33 measured,
   Case C −0.02 to 0.00 against +0.18.
6. **The Case D angle trend is never reproduced.** The measured mean rises by 0.10 from 0° to 45°.
   - The local-form configurations fall by 0.05–0.08.
   - The approach-form configurations change by −0.05 to +0.05.
   - Every configuration stays 0.08–0.38 below the measured means.
7. **The constants only move which case is right.** Doubling the mixing length fixes the E-after level
   (+0.02) and spoils E-before (+0.17); C_D 3.0 makes every case worse.
8. **Comparison with the shipped `scalar_speed()` of `wake=3, tall_buildings=1`.** The transported field
   is worse on Case D, E-after and both tower responses on every metric. It is level in E-before (hit
   rate 0.48 against 0.45, at a lower R) and has a higher R at Case C 1H (up to 0.53 against 0.34). The
   shipped option's tower zone was chosen on Cases D and E, so those columns are not independent tests
   of it (`ACCURACY_CLOSEOUT_PLAN.md`, D2).

**Isolated buildings (Cases A and B, split-fibre vectors), mechanism test only.**

- The local form improves the Case A vertical section (q 0.70 → 0.85). Across the configurations, the
  other sections stay within ±0.08 of dtcc-qes.
- Neither dtcc-qes nor the prototype reproduces Case B's far wake. At x/b = 8–11 and y/b = 3–4 the
  measured speed is 0.30–0.46 U_H; dtcc-qes gives 0.59–0.61 and the transported field (approach form)
  0.59–0.62. The measured wake is wider and recovers more slowly.

**Turbulence.** At the Case D split-fibre points, the transported √(2k)/U_H is 0.12–0.15 against 0.21
measured (25–40 % low), and its correlation with the measured value is −0.43 to −0.56.

---

## 3. What the errors in the maps are

### 3.1 Case D: mostly instrument, plus a real error with wind angle

At 0° both instruments measured the same 33 points (`aij.tables.load_exp_s`, `load_exp_t`):

- **Means:** thermistor 0.398, split-fibre mean-vector speed 0.297, √(|U|² + 2k) from the split fibre 0.376.
- **The thermistor follows the RMS speed:** correlation 0.95 with √(|U|² + 2k), against 0.87 with the
  vector speed.
- **Fitted instrument relation:** a constant turbulent floor, thermistor² = vector² + 0.067 U_H².

**The P0 report applies this relation forward** (`compare.thermistor_operator`). The model's vector
speed is passed through H(|U|) = √(|U|² + 0.067) and compared with the untouched readings. Inverting the
relation instead would clip every reading below 0.26 U_H to zero. At 1 m (tracked copy:
`research/transport_field/evidence/validation_summary_5f84efc.txt`):

| Direction | Bias, \|U\| vs thermistor | Bias, H(\|U\|) vs thermistor | Bias, √(\|U\|²+2k) vs thermistor |
|---|---|---|---|
| 0° | −0.03 | +0.08 | −0.00 |
| 22.5° | −0.21 | −0.08 | −0.16 |
| 45° | −0.25 | −0.12 | −0.19 |
| all | −0.16 | −0.04 | −0.11 |

The relation is measured only at 0°; its use at 22.5° and 45° is an assumption. Revision 1 inverted it
on the means and got the same picture (+0.09, −0.10, −0.15).

The opposite trends with angle are real: the model is too fast at 0° and too slow at the oblique
angles, while the measured mean rises with angle.

The fastest probes at 22.5° and 45° are the four on the street 25 m north of the tower centre, on the
tower's downwind flank (x = −5 to 25 m). They read 0.83–0.96 U_H, the approach speed between about 50
and 90 m height, against 0.57 U_H at 2 m. This suggests air coming down the tower's windward face from
its upper half with little loss. Corner streams of this kind are a standard feature of tall buildings:
the downflow is driven by the stagnation pressure on the windward face, which rises with height.

### 3.2 Case E: the error is set by the upwind fetch

Each probe and direction gets an upwind fetch: the distance along the wind ray, at 2 m, to the first
building footprint. Elevated slabs (arcades, canopies) are not footprints and do not count.

The table below comes from the prototype at the 2 m grid, with the fetch measured on the grid
(`research/transport_field/fetch_compare.py`; tracked copy `evidence/fetch_compare.txt`). The P0 report
computes the same quantity from the footprint geometry at 1 m (`compare.upwind_fetch`). For dtcc-qes in
E-before it gives −0.00, +0.19, +0.29, +0.28 and +0.31 per bin, with R +0.59. The report is the
reference from now on.

| Upwind fetch | 0–10 m | 10–20 m | 20–40 m | 40–80 m | 80–200 m | R (log fetch, error) | q |
|---|---|---|---|---|---|---|---|
| E-before, measured mean | 0.26 | 0.32 | 0.34 | 0.39 | 0.42 | | |
| dtcc-qes default | 0.00 | +0.18 | +0.28 | +0.27 | +0.30 | +0.58 | 0.16 |
| `wake=3, tall_buildings=1`, vector | −0.16 | −0.14 | −0.05 | +0.05 | +0.09 | +0.57 | 0.35 |
| `wake=3, tall_buildings=1`, scalar | −0.01 | −0.04 | +0.04 | +0.11 | +0.14 | +0.39 | 0.45 |
| Transported, profile-fit stress, matched_s | −0.01 | +0.03 | +0.03 | +0.01 | −0.06 | −0.07 | 0.48 |
| E-after, measured mean | 0.34 | 0.42 | 0.48 | 0.54 | 0.50 | | |
| dtcc-qes default | −0.08 | +0.04 | +0.13 | +0.18 | +0.26 | +0.47 | 0.29 |
| Transported, profile-fit stress, matched_s | −0.10 | −0.11 | −0.14 | −0.21 | −0.18 | −0.18 | 0.34 |

dtcc-qes's speed rises steeply with fetch: its correlation with log fetch is 0.76 at 2 m (0.77 at 1 m),
against 0.49 (0.48) for the measured speed. The same holds for Case D and held-out Case C in the P0
report (R(log fetch, error) +0.51 and +0.61).

- **Physical reading.** At 2 m in a dense city, the street flow is fed from the canopy shear layer
  above it, not by the free approach flow. Outside its wake zones, dtcc-qes keeps the approach profile
  down to the ground, so any street with more than one or two building heights of open fetch is close to
  the free approach speed.
- **The shipped shelter rule moves the level but keeps the slope.**
- **The transported budget gets the slope right in E-before**, which is the evidence that a momentum
  budget is the right physics for the level error. In E-after the same budget is 0.10–0.21 too slow at
  every fetch: the new 60 m tower raises speeds across the probe area (measured mean ΔK +0.10, +0.33
  within 31 m), and the transported field cannot.

### 3.3 Why a transported scalar cannot produce the speed-ups

The quantity a parcel carries is its total head, not its speed. The speed it shows depends on the local
pressure. A transported, lossy scalar has no pressure, so it can raise the speed at a point only by
bringing in air from higher up, along the advecting flow.

In the prototype the advecting flow is dtcc-qes's own. Upwind of the Case D tower its downflow is
1.2–1.6 m/s at 16–60 m, but it turns before the ground. At 2 m the transported q rises only from 0.48
to 0.55 U_ref towards the face, below the inflow's 0.57; this holds with both input variants.

A new tall building therefore only adds loss, which is why every configuration gives the tower
responses the wrong sign or none. In the real flow it is the building's own stagnation pressure that
drives the air down to the street. Only a solve that carries pressure provides that.

### 3.4 Why the budget over-shelters

Three reasons, in order of the evidence for them:

1. **No pressure-driven recovery** (§3.3).
2. **Double counting.** The resolved buildings already block the flow through the mass-consistent
   projection, and their form drag is a pressure force on resolved walls. A drag sink on resolved walls
   removes that momentum a second time. The approach form, which gives every resolved building its full
   bluff-body drag, is the most over-sheltered on held-out Case C (bias down to −0.58).
3. **Too little turbulence where the shear layers are.** The coarse field cannot resolve the shear layers
   at roof edges, so production is too low: √(2k) is 25–40 % low with the wrong pattern (§2), and
   vertical exchange into the canopy is too weak.

### 3.5 The approach flows are not in surface-layer equilibrium near the floor

Three estimates of the friction velocity of the AIJ approach flows, all near the ground, where 2 m is a
measured height in both cases:

| Source | Case D | Case E |
|---|---|---|
| Log-law wall stress at the first layer (0.5 m) with the profile's lower-tail roughness | 0.14 m/s | 0.13 m/s |
| Log fit to the whole profile (`profiles.friction_velocity`) | 0.25 m/s | 0.27 m/s |
| Measured turbulence, √(√C_μ · k), at the lowest three heights | 0.40–0.45 m/s | 0.38–0.41 m/s |

A wind-tunnel boundary layer near the floor often looks like this: the shear is low and the turbulence
high, because the turbulence is advected from the upstream roughness. No single stress makes such a
profile an equilibrium of a local closure. With the profile-fit stress, the prototype's inflow
decelerates by 4–6 % at 2 m over 600 m (§1.2). With the measured turbulence, exchange would be stronger
than in any tabulated configuration. The doubled mixing length (§2) brackets that: E-after comes right
and E-before becomes too fast.

**What dtcc-qes uses today:**

- **QES-Turb's ground wall model** takes the profile's lower-tail roughness: the first row's input. The
  code path, from R11, is `_city.py:437` → `model_inputs.cpp:167,177` → `TURBWallTerrain.cpp:103`.
  The input table in `QES_TURBULENCE.md` (around line 340) lists the profile roughness as used only
  without buildings. That row describes QES-Turb's reference, not its wall model.
- **QES-Turb's own reference** u* is morphometric: taken from the solved field at 3 H̄, with z0 = 0.1 H̄
  and d = 0.7 H̄, where H̄ is the mean building height (`QES_TURBULENCE.md`). That is a fourth estimate.
- **The wake's inflow turbulence (`wake=3`)** is k = 5.5 u*² with the profile-fit u*: the second row.
  `result.scalar_speed(inflow_tke=…)` already accepts another inflow k.
- **Only the validation uses the measured k,** for its `K_scalar_wake` comparison.

**Request R11** is recorded in `experiments/validation/docs/DTCC_REQUESTS.md`, a git-ignored local
archive, so it is restated here.

- **Measured (Phase 5, 2026-11-02, before 0.1.0b5):** with the base profile, QES-Turb's k at 2 m in the
  undisturbed approach flow is 0.31 (E) and 0.44 (D) of the tunnel's inflow k. With a ground roughness
  of 0.05 m it becomes 1.07 (E) and 2.43 (D): no single roughness fits both cases.
- **Request:**
  1. A QES-Turb ground roughness of its own, separate from the profile's tail.
  2. Preferably, a turbulence reference taken from the inflow (u* or a k(z) table).
- **Possible drift:** QES-Turb's k has changed since then, in 0.1.0b5's fixes F3 and F6
  (`experiments/validation/docs/PHYSICS_BUG_FIX_RESULTS.md`, in the same git-ignored archive), so the
  Phase 5 ratios may no longer hold.

---

## 4. Plan

### P0. The validation compares like with like — done 2026-11-17

Implemented in `validation/aij/compare.py`, `validation/aij/metrics.py` and `validation/run_full_validation.py`,
with tests in `validation/tests/test_p0_diagnostics.py` (139 validation tests pass). The run fingerprint is
unchanged, so stored runs are reused and the report regenerates in under half a minute:
`uv run --group validate python validation/run_full_validation.py`.

On a fresh clone the stored runs do not exist: `validation/output/` is git-ignored. The first full run
solves all 92 configurations, which took 1695 s last time.

| # | Change | Why |
|---|---|---|
| P0.1 | Case D thermistor data scored three ways and drawn in `D_1_error_maps.png`: \|U\|, H(\|U\|) and √(\|U\|²+2k) against the thermistor (§3.1) | The old map attributes the instrument difference to the model and inverts the sign of the 0° error |
| P0.2 | Upwind-fetch stratum per (probe, direction) for Cases C, D and E: bins 0–10, 10–20, 20–40, 40–80 and over 80 m; a summary block with the error per bin and R(log fetch, error); `fetch_error.png`; fetch classes in the location figures | It isolates the canopy-budget mechanism (§3.2); a level shift and a mechanism fix become distinguishable |
| P0.3 | R, slope (of measured on simulated) and bias beside every hit rate. Reference models beside every thermistor comparison: "no building" (a real null model), "best constant\*" and "probe mean\*" (oracles fitted to the measurements) | A level shift raises q while lowering R; q alone rewards it |
| P0.4 | Score table in two blocks: development (D, E) and held out (A, B, C) | §6 |

**Change from revision 1 (P0.1):** the instrument relation is applied forward, not inverted (§3.1).

**First results at 1 m.**

- **Case D through the operator:** q rises from 0.25 to 0.47, the best-constant oracle's level, at the
  same R (0.42).
- **The error grows with fetch in every case:** R(log fetch, error) is +0.51 (D), +0.59 (E before),
  +0.48 (E after) and +0.61 (C, held out).
- **No case beats its best-constant oracle.** In E-before even "no building" scores 0.02 against
  dtcc-qes's 0.16.

**Caution for later changes:** `validation/aij/conventions.py` is part of the run fingerprint
(`runner.RUN_MODULES`); `compare.py`, `metrics.py` and `run_full_validation.py` are not. A report-only
helper placed in `conventions.py` marks every stored run stale and re-solves all of them.

### P1. Consistent inflow turbulence (request R11)

**Physics.** A model domain must keep its approach flow and approach turbulence unchanged where no
building acts. Otherwise part of the computed shelter, or of the computed k, comes from the inflow
treatment, not the buildings. For a log profile the standard conditions are Richards & Hoxey (1993).
Blocken, Stathopoulos & Carmeliet (2007) show how a wall roughness inconsistent with the inflow spoils
this near the ground. The AIJ inflows are not log profiles near the floor (§3.5), so no choice of u* and
z0 alone will do.

**What this means for dtcc-qes today.** The mean flow is not at risk. The mass-consistent solve keeps the
inflow profile in an empty domain, and QES-Turb is a post-processor: it never changes the velocity. The
inconsistency is in the turbulence. QES-Turb computes k from local gradients with a mixing length, and
its ground wall model and reference u* are not tied to the inflow (§3.5). That matters for
`√(|U|²+2k)`, for `scalar_speed()` and for every comfort statistic that uses k.

**P1a. A check in the validation (Python, `validation/` only, about a day).**

- **Quantity.** The ratio of QES-Turb's k to the inflow table's k at 2 m, in the undisturbed approach
  flow, each normalised as K is:
  - **simulated:** k from the run's 2 m plane over `reference_speed`², both stored in
    `output/runs/<case>/<key>.npz`;
  - **measured:** the inflow table's k (`tables.load_inflow_d()`/`load_inflow_e()`), interpolated to 2 m
    in log height as `runner._wake_scalar` does, over the square of the table speed at the reference
    height (`inflow.reference_speed` of the approach profile).

  Report the median over cells, per case and state.
- **Undisturbed cells.**
  - Plane cells 25 m or more from every building footprint (shapely distance), with no building on the
    upwind ray within 1000 m: `compare.upwind_fetch(..., limit=1000.0)` equal to the limit.
  - Use the runs with buildings. In an empty domain QES-Turb takes a different reference branch (100 z0
    instead of 3 H̄), so an empty domain does not test what matters.
  - The stored 1 m baseline planes have enough such cells. In a 4 m subsample: Case D 45°, 2218; Case E
    before, NNE, 4065.
- **Runs.** The finest stored resolution (1 m), all directions of Case D and of both Case E states.
  Report the 2 m ratio beside it as a grid check.
- **Output.** One line per case and state in the "Flow features" block of `summary.txt`.
- **Test.** A unit test in `validation/tests/` with a synthetic plane and polygons. It checks the cell
  selection and the normalisation; the stored runs are git-ignored, so they cannot be test inputs.
- **Done when:** the line is in the report and the test passes.
  - Compare with R11's 0.44 (D) and 0.31 (E). That is a consistency check, not a gate.
  - If they differ by more than 0.05, record the new values as the current baseline, with the likely
    reason: QES-Turb changed in 0.1.0b5, §3.5. Do not tune anything to match.

**P1b. R11 in native code (decision 3: on `Turbulence`).**

- A separate QES-Turb ground roughness.
- An inflow turbulence reference: u* or a k(z) table.

For example `Turbulence(ground_roughness=…, inflow_tke=…)`; the exact signature is the implementer's,
recorded in the API docs.

Tests:

- **P1a ratio:** within 0.8–1.25 in both D and E.
- **Velocity:** bit-identical in every validation run, since QES-Turb does not touch it.
- **Scores:** `√(|U|²+2k)` and `scalar_speed()` reported against the thermistors and the split-fibre k
  before and after. No accuracy gate: R11 notes that the in-city k pattern is wrong at any roughness, so
  this step fixes the level only.

Cost: native, so re-qualification follows. Run `tools/check_policy_compatibility.py`, then regenerate
and check the audited turbulence fixtures:

```sh
python tools/make_reference.py --embedded-physics
python tools/make_reference.py --embedded-physics --check
```

Then bump the version, and batch the re-qualification with any other native change, such as P2's M5.

**Not covered by P1:** `ACCURACY_CLOSEOUT_PLAN.md` D7. In Case C, the `wake=3` rule k = 5.5 u*² gives
1.3–2 times the measured σ_u². That is a validation-setup question for Case C and stays with that plan.

### P2. Coarse momentum correction

P2 is the former `MOMENTUM_PLAN.md` revision 2 (2026-11-09, branch `research/unified-wind-turbulence`,
commit `29eacae`). It is merged here with the lessons of prototype A, and adapted to `main`. The
original is kept verbatim in `research/momentum/reference/MOMENTUM_PLAN_rev2.md`; where the two differ,
this file governs. "[verify]" marks a reference that has not yet been checked.

#### P2.0 Starting point

**What the work builds on.**

- **E5a**, a full-grid 2 m momentum pilot in Python (`experiments/E5A_REPORT.md`, git-ignored).
  - Its operators were correct.
  - Its solver was too slow and did not converge (P2.3).
- **F11's native estimate** for full-grid momentum is about 26 s per direction for Case E at 2 m, never
  measured: about 4× today.
- Under the runtime rule, the coarse correction therefore becomes the main line. The full-grid solver
  becomes the numerical reference the coarse correction is checked against, and the candidate for an
  explicit enhanced mode.

**Code.** `research/momentum/` (see its README):

- `mac_pressure.py`: E5a's MAC grid and pressure projection.
- `mac_momentum.py`: E5a's steady RANS step, with residual.
- `cases.py`: E5a's mechanism cases, self-contained: `dense-canopy-0` (6 × 6 blocks of 20 × 20 × 10 m,
  plan density 0.36, aligned, 0°), `tower60-0`, `wall-0` and `empty-check`, plus the canopy and tower
  matrices.
- `reference/native-export-attempt-007.patch`: the unmerged native exports E5a used.
- **Not preserved:** the 19 operator tests the E5a report mentions do not exist on disk.

**What `main` provides without native changes.**

- The solid mask: `WindResult.cell_flags`, with flags 0 and 2 solid.
- `WindResult.z_faces`.
- The closure length ℓ = 0.4 × wall distance: `WindResult.turbulence.mixing_length`, when the run
  requests `wind.Turbulence()`.
- The diagnostic velocity at cell centres.
- **Enough for:** M1b, M0a and M2, all of which run on a binary mask from a plain start.

**What `main` lacks.**

- QES's face velocities and stencil coefficients, which M1c's exact flux restriction (P2.5) needs. Port
  the exports in the reference patch to a research build, or add an equivalent export; that is task
  M1c-native in P2.12.
- A "project this given field with fixed-flux faces" entry point, added in M5.

**Dependencies to add (M-setup).**

- `pyamg`, which `mac_pressure.py` imports; not in `uv.lock`.
- For M1b's compiled kernel: `numba`, or a small C++ extension built outside `src/qes_core`.

#### P2.1 Requirements

Each was broken by an earlier attempt: E1a, E1b and E5a, recorded in `PAPER_OUTLINE.md` §6. That file
was added in commit `7f9a85f` and later removed.

| # | Requirement | Broken by |
| --- | --- | --- |
| C1 | Momentum and continuity are solved together. The pressure that enforces continuity is the same pressure that appears in the momentum balance. | E1a: kinematic background. E1b: drag columns inserted before an independent projection; the projection fought them and the top-band residual rose. |
| C2 | Momentum and pressure share one set of boundary conditions and the same solid mask. The pressure solve must not re-open the inflow or the top that momentum holds fixed. | QES's projection, which keeps λ = 0 on its outer lateral ring and its top layer (P2.7) |
| C3 | The result is a steady state, judged by an absolute residual and by the estimated remaining error at the receptors, not by iteration count. It does not depend on the start (QES field or plain profile). | E5a: 2,000 steps, not converged |
| C4 | Each scale is represented once. No wake is produced both by a Röckle zone and by momentum at the same scale. No drag sink is applied to a resolved wall (T2). | The E5b warning in `QES_PHYSICS_MODEL_EXPERIMENTS.md` §9; prototype A's double counting (§3.4) |
| C5 | Reynolds-number independence is kept, so K stays independent of U_ref and one solve per direction is still enough. | New property to protect |
| C6 | The approach profile is preserved in an empty domain, using E5a's ambient momentum source. | New property to protect; prototype A's homogeneity results (§1.2) |
| C7 | The final field passes today's mass, impermeability and boundary-flux diagnostics. QES-Turb and the comfort outputs use it unchanged. | E1a: the flux check |

- **C1 holds at the coarse scale.** Below 4 m, the final field is kinematic, as today. The
  retained-Δ gate (P2.7) is C1's working test.
- **Isotropic weights stay** (α1 = α2 = 1). With those weights, the QES projection is exactly the
  pressure-correction step of a fractional-step method, so with fixed-flux boundaries it can serve as
  the final fine-scale pressure correction. E0e showed that the weight ratio cannot create momentum
  anyway.

#### P2.2 Lessons from prototype A, and where they are applied

| # | Lesson | Applied in |
|---|---|---|
| T1 | Pressure is required; a lossy scalar misses every speed-up (§2, §3.3) | C1 |
| T2 | No drag sink on resolved walls; their form drag must come from the resolved pressure (§3.4) | C4; P2.4 "Resolved and subgrid walls"; M1c test that a fully resolved building gets zero subgrid drag |
| T3 | The inflow must stay homogeneous (§1.2) | C6; M1c's empty-domain test |
| T4 | Near-ground mixing set from the tail-roughness stress over-shelters; the AIJ inflows are not in equilibrium (§3.5) | P2.5: the ground z0 is the profile-fit value (decision 5); the declared k–ℓ variant takes the measured inflow k |
| T5 | 4 m is enough for a neighbourhood scalar budget (§1.2) | P2.4; re-verified for momentum in M1a and M1c |
| T6 | Check every linear solve's true residual (§1.2) | P2.6; M1b and M1c |
| T7 | Gate on R and slope as well as hit rate and bias (§2) | M3 |

#### P2.3 Evidence this plan builds on

| Source | Finding | Consequence |
| --- | --- | --- |
| E5a, full-grid 2 m pilot | **Operators:** correct (19 tests, not preserved; divergence ≤ 3e-13). **Solver was slow:** a global Δt at CFL 0.4, an AMG-CG solve to 1e-8 every step, and NumPy. That gave about 2.3–2.6 s per step on 1.25 M cells. 2,000 steps covered 1.65 flow-throughs, with a residual of 0.0025 against a limit of 0.001. **Domains:** city cases with full clearance need 6.9–173 M cells. | Keep the closure, extend the operators and replace the steady solver. Do not solve momentum on the full fine grid or on the full-clearance domain in fast mode. |
| E5a, initialisation | At step 200 (13 s of physical time), the QES start and the plain start differ by at most 0.074 U_ref at the probes. Between steps 800 and 2,000, the probes still moved by up to 0.31 U_ref. | The QES start is forgotten quickly. Step budgets are set as if from a plain start. |
| E5a, stopping | The probe-stability check passed at steps 1,625–1,675, then failed again. | A change over a window is not convergence. The stopping rule is calibrated against long solves (P2.6). |
| E5a operators | `mac_pressure.Grid` is built from a binary fluid mask. `Pressure.project` needs one scalar Δt (a constant-coefficient AMG solve). | FAVOR fractions and a local Δt are new operator code and need their own tests (M1c). |
| F11 cost model | Native full-grid 2 m: 800 steps × 18 WU × 1.8 M cells ≈ 26 s. This was never measured. | About 4× today, so too slow for fast mode. It stays the enhanced-mode candidate. |
| E1b | Drag columns followed by the projection raised the top-band residual in every canopy. | Insert only corrections that are already divergence-free (C1). |
| E1b canopies | 20 m blocks with 13 m (λp 0.36) or 30 m (λp 0.16) streets: 5 coarse cells per block, 3–7 per street at 4 m. | Nearly resolved at 4 m, so on their own they cannot calibrate subgrid drag (M2). |
| E1a, Phase 5 | The level moved; the pattern did not. Prototype A repeated this (§2). | Judge by the pattern (R, slope, ΔK, the fetch test), not by the level alone. |
| QES projection | The SOR sweeps update only interior cells (`src/qes_core/solver/cpu_float32.cpp`, the loops near lines 83 and 146). The outer lateral ring and the top layer keep λ = 0, while the RHS is built over all i and j (near line 46). | Continuity is not solved in those cells. The restriction identity holds in the interior only, and the re-projection must hold fluxes fixed there (C2, P2.7). |
| Case E domain | 500 × 500 m (`validation/aij/grids.py`). The top is about 80 m, 20 m above the 60 m tower (`runspec` clearance). The fine layers are 2 m, uniform to 36 m. | A closed top may squeeze the flow over the tower (M1c tests it). H̄ ≈ 6 m spans only about three fine layers (P2.4). |
| AIJ Cases A and B | In the harness (`validation/aij/case_ab.py`): A is a 16 × 16 × 32 m prism, B an 8 × 32 × 32 m slab. Probes are in the upwind, roof, side and wake regions. | A measured isolated tall building on a small domain: the missing mechanism, with data. It is used in M1b, M0a, M1c and M3, as a numerical and mechanism case (§6). |
| Today's cost | **Case E at 2 m:** about 7 s, of which about 4 s is preparation and 3 s the solve with turbulence. **SOR:** 2,000 sweeps at 2 m and 6,000 at 1 m; bandwidth-bound. | The momentum stage has about 3–4 s at 2 m. The 7 s is historical and is re-measured (M0c). |
| Earlier speed work | PyAMG was slower than native SOR. Preparation reuse across directions (S8a) saved 7 %, and its API was deferred. | Python timings are not evidence of native cost, so M1b includes a compiled kernel. Coarse geometry is charged per direction. |
| QES-Turb | A geometry-only mixing length (`LocalMixingSerial`) already exists, and it does not depend on wind direction. | Reuse it as the closure length, computed once per geometry. |

#### P2.4 Architecture: a two-level momentum correction

```
 fine grid (2 m or 1 m)                         coarse grid (4 m)
 ──────────────────────                         ─────────────────
 Röckle zones + QES projection  (unchanged)
          │ u_diag
          ├──────── restrict fluxes R ────────▶ F0 = R(u_diag)   (divergence-free in the interior)
          │                                       │
          │                                       ▼
          │                                steady RANS: mixing length,
          │                                drag, wall stress, pressure
          │                                       │ F_mom
          │                                       ▼
          │◀─────── prolong Δ = F_mom − F0 ──── P (flux-conserving)
          ▼
 u0 = u_diag + P(Δ)  →  fine re-projection (local, few sweeps, inflow and top fluxes fixed)
          ▼
 QES-Turb, sampling, comfort (unchanged)
```

The result takes its coarse scales from the momentum solution and its sub-4 m detail from the diagnostic:
u ≈ P(F_mom) + (I − P R) u_diag + a small local projection correction. That separation of scales is what
satisfies C4.

- **Arm AΔ** is the main arm above.
- **Arm A0, coarse-only,** skips the first two boxes: F0 = R(ambient profile) and u0 = P(F_mom) (P2.8).

**Coarse grid and geometry.**

- **Horizontal ratio.**
  - Coarse faces coincide with fine faces: 2 × 2 fine columns at 2 m and 4 × 4 at 1 m, so the coarse
    grid is 4 m in both cases.
  - There is no 8 m arm: Case E's H̄ is about 6 m.
- **Vertical grid, set by target thickness.**
  - The layers are about 2 m up to 2 H̄, then grow by about 1.15 per layer to at most 8 m.
  - They are built by merging fine layers, so the coarse faces are a subset of the fine faces and
    restriction stays exact. At 2 m the fine layers are kept; at 1 m they are merged 2:1.
  - The coarse grid, and with it the cost, is then nearly the same at 1 m and 2 m.
- **Declared exception: layers across the canopy.**
  - E5a's rule asks for at least four layers across H̄. Case E at 2 m cannot meet it: its fine layers
    are 2 m (probe-centred, `grids.vertical_faces`), so H̄ ≈ 6 m gets about three.
  - The coarse grid cannot be finer than the fine grid. M0a checks the effect against a 1 m reference on
    one mechanism.
- **Fractional obstacles** (FAVOR, Hirt & Sicilian 1985 [verify]).
  - Each coarse face gets an open-area fraction from the fine solid mask, and each coarse cell a
    fluid-volume fraction.
  - Fluxes are restricted, not velocities: a coarse face's flux is the sum of the fluxes through its
    fine faces.
  - The fluxes summed are QES's discrete fluxes, including its stencil coefficients (`cpu_float32.cpp`,
    the RHS near lines 57–67), so the identity holds wherever those coefficients are not 0/1. This needs
    the native face export (P2.0).
- **Key property.**
  - Because the fine field is mass-consistent in the interior, its flux restriction is divergence-free
    on the interior coarse cells, up to round-off.
  - The coarse solve therefore starts from a valid field without a projection, and this can be tested
    exactly.
- **Boundary ring.**
  - QES does not solve continuity in its outer lateral ring or its top layer (P2.3).
  - The coarse domain therefore covers the fine interior only. The inner faces of the ring carry the
    prescribed approach-profile fluxes, in the coarse solve and in the fine re-projection alike (P2.7).
  - The ring's own divergence is reported, not tested.
- **Resolved and subgrid walls (T2).**
  - A fine solid face counts as **resolved** only if its whole coarse face is solid. Resolved walls get
    log-law wall stress and nothing else (C4).
  - Every other fine solid face is **subgrid**. Its area is summed per coarse cell and per axis, giving
    A_x and A_y.
  - The drag on u is −½ C_d (A_x / V_fluid) |u_i| u_i,x, and on v likewise with A_y. Here u_i is the
    intrinsic velocity, the flux divided by the open area. This follows Coceal & Belcher (2004).
  - Horizontal subgrid faces (roofs) get wall stress on their fine area.
  - **Why per-axis:** the geometry is then independent of wind direction and computed once. It handles
    channelling in streets, where the local flow is not along the inflow, and it does not flip with the
    grid origin as a rule based on internal faces would. M1c tests this with an origin shift.
- **Small cells.**
  - A coarse cell with a small fluid fraction forces a tiny local Δt and can stall convergence.
  - Cells below a fluid fraction of 0.1 are merged into the neighbour across their largest open face.
    They are never closed, because that could block a street.
  - Merged cells are counted in the audit.
- **Connectivity audit** (M1a).
  - A coarse cell whose fluid splits into separate fine components joins two streets through a wall.
    These cells are counted for each case.
  - If they exceed 1 % of the fluid volume below 2 H̄, that case does not get the coarse correction, and
    the result says so.
  - Lost walls are never treated as open flow.
- **Domain and top.**
  - The coarse domain starts equal to the fine interior. Case E's top is about 80 m, only 20 m above the
    tower.
  - M1c compares three top treatments, declared now:
    1. closed at the QES top;
    2. open at the QES top (p = 0, zero-gradient w);
    3. stretched padding on the coarse grid only, to ≥ 5 H_max at the top and ≥ 5 H laterally and
       upwind.
  - The cheapest treatment within 0.01 U_ref (p95) of the padded one is adopted for every case. P2.9
    budgets its cells.
  - This stays far below E5a's 6.9–173 M-cell domains.

#### P2.5 Equations and closure (frozen before any AIJ run)

These are E5a's closure choices (`mac_momentum.Momentum`), with decision 5 applied. The operators are
E5a's, with two extensions (FAVOR fractions and a local Δt) that get their own tests (M1c).

- **Equations:** steady incompressible RANS on the MAC grid, with kinematic pressure.
- **Viscosity:** ν = 1.5e-5 + ℓ² |S|, with ℓ = 0.4 × the `LocalMixingSerial` distance
  (`WindResult.turbulence.mixing_length`), restricted as a fluid-volume mean.
- **Walls:** log-law wall stress.
  - **Buildings:** z0 = 0.001 m.
  - **Ground, decision 5, recorded 2026-11-17 before any AIJ run:** z0 is the roughness of the log fit
    to the whole profile, `profiles.friction_velocity(profile, top)["roughness_length"]`, for a
    measured profile; for a `LogProfile`, its declared z0. This is not the tail roughness (§3.5).
  - **Code change this needs:** E5a's driver passed `profile.roughness_length`, which is the tail value
    for the AIJ profiles. The adapter (M-setup) must pass the fitted value to `Momentum(ground_z0=…)`.
- **Ambient source (C6, T3):** the source that holds the external profile in an empty domain (E5a;
  Richards & Hoxey 1993).
  - It is built from the same ν and wall stress, so it balances any z0 exactly. The choice of z0
    therefore affects only the flow inside the city.
  - On the coarse grid it is built from R(ambient profile), so an empty domain gives Δ = 0 exactly.
- **Advection: bounded second order** (deferred correction with a TVD limiter, around first-order
  upwind) is the primary scheme.
  - At 4 m, upwind's numerical viscosity, about |u|Δ/2 or 3–10 m²/s, would likely exceed the
    mixing-length ν_t in the streets, about 0.5–1 m²/s (both estimates).
  - The scheme, rather than the closure, would then set jet widths, and the C_d fit would absorb a
    numerical error.
  - First-order upwind is the declared robustness fallback. M1c reports ν_num / ν_t in canopy cells.
- **Boundary conditions:**
  - inflow faces prescribed, with a Neumann condition on pressure there;
  - outflow with zero gradient and p = 0;
  - the top as chosen in M1c, with a prescribed tangential velocity if closed.
- **The only new constant is the subgrid drag law.** It is one C_d, or one declared scale-aware form
  (M2), set by numerical upscaling against the full-grid solution of the same equations. No AIJ data
  are used to set it.
- **The one declared closure variant: one-equation k–ℓ on the coarse grid** (T4).
  - It is used only where the M1c trigger or the M3 decision table calls for it.
  - Its constants are frozen now, as in §1.1: C_μ = 0.09; ν_t = C_μ^¼ ℓ √k; production by shear and by
    subgrid drag; dissipation C_μ^¾ k^{3/2}/ℓ.
  - **Production limit:** a stagnation-point limiter (Kato & Launder 1993).
  - **Inflow k:** the measured k where the case supplies it (AIJ D and E inflow tables), otherwise
    u*²/√C_μ with the profile-fit u*.
  - **Inflow k held:** with the matching ambient source.
  - It is never tuned to AIJ data.

#### P2.6 Steady solver: the main performance lever

E5a was slow because of its solver, not its physics: the global Δt was set by the smallest cell, and
every step solved the pressure to 1e-8.

**Three declared solver arms** solve the same discrete equations. M1b chooses between them by measured
work to the stopping rule below; ties go to the simpler arm.

- **S1, local pseudo-time projection.** It makes four changes.
  1. **Local pseudo-time steps,** with a per-cell CFL of about 1.
     - The pressure equation becomes ∇·(Δt ∇p) = ∇·u\*.
     - At steady state the Δt field drops out, so the answer is unchanged.
  2. **Implicit stiff terms.**
     - Vertical diffusion is one tridiagonal solve per column, which is O(n).
     - Drag and wall stress are point-implicit.
     - Advection and horizontal diffusion stay explicit.
  3. **An inexact pressure solve each step.**
     - Each step does one geometric multigrid V-cycle, or at most 20 warm-started SOR sweeps.
     - Δt is frozen and the pressure hierarchy rebuilt every 50–100 steps.
     - One tight pressure solve is done at the end.
  4. **The stopping rule below.**
- **S2, S1 with Anderson acceleration** (depth 5–8) on the pseudo-time fixed point (Walker & Ni 2011
  [verify]). It costs a few stored iterates.
- **S3, SIMPLEC** with implicit upwind momentum and a multigrid pressure solve (Van Doormaal & Raithby
  1984 [verify]).

**Every linear solve checks its true residual (T6).** Prototype A's Jacobi-preconditioned BiCGSTAB
reported success with a true residual of 3.6e4 on an upwind operator (§1.2). Use ordered Gauss–Seidel,
ILU or multigrid on upwind operators.

**Stopping rule.** All three conditions must hold.

- **An absolute momentum residual.** The normalised momentum residual has max and RMS ≤ 1e-3,
  normalised by the largest term (`Momentum.residual`). It is the same for both starts, so a worse start
  does not stop more easily (C3).
- **Estimated remaining error at the receptors.**
  - Let δK be the change in receptor K over the last 50 steps. "δK" here means the iteration change;
    "ΔK" keeps its meaning of after − before.
  - From the measured contraction rate ρ, the remaining error is about δK × ρ⁵⁰ / (1 − ρ⁵⁰).
  - It must have a p95 ≤ 0.005 and a maximum ≤ 0.02. These are the tolerances of
    `QES_PHYSICS_MODEL_EXPERIMENTS.md` §3.1, the same as for the remaining SOR iteration error against
    a longer solve.
- **Calibration against long solves.** In M1b and M0a, the remaining error predicted at the stop must
  bound the actual error against the long solve at ≥ 95 % of the receptors. If it does not, the window
  is lengthened before any further use.

A hard step cap returns a result marked *unconverged*, as bounded mode does today. Reaching the cap is
never reported as convergence.

**Start.** Step budgets assume a plain start (P2.3). Any saving from the QES start is measured in M1c
and counted as a bonus.

**If no arm fits the budget:** momentum is offered only as an enhanced mode, possibly on the full 2 m
grid (P2.9). The closure is never changed in order to get convergence.

#### P2.7 Transfer and fine re-projection

- **Prolongation.**
  - Each coarse face's Δ flux is spread over its open fine faces in proportion to their area.
  - Fine faces inside a coarse cell are interpolated linearly.
  - The fine divergence then sums to zero in every coarse cell, so what is left is local and
    high-frequency.
  - If the re-projection removes too much of Δ, the upgrade is a divergence-preserving prolongation
    (Tóth & Roe 2002 [verify]).
- **Re-projection with fixed fluxes.**
  - The QES projection (α1 = α2 = 1) is run on u0, with the inflow faces and the top held at the coarse
    field's fluxes.
  - Today's projection keeps λ = 0 on its outer lateral ring and its top layer, which would re-open both
    (C2). The fixed-flux option is therefore part of the native entry point (M5). In M1c, the Python
    projector (`mac_pressure.Pressure`, with fixed faces) does the same.
  - It stops on divergence, because stopping on the change in λ stalls in canyons.
  - SOR removes local residuals in a few sweeps.
  - **Gate:** at most 20 % of the first solve's sweeps.
- **Consistency gates.**
  - R(u_final) must keep at least 90 % of Δ in the interior coarse cells, measured as RMS.
  - The inflow and top fluxes may change by at most 1e-3, relative to the coarse field's fluxes.
- **Native entry point.** The re-projection needs a "project this given field, with these fixed-flux
  faces" call. The API does not expose one today, so adding it is a native edit (M5).

#### P2.8 Fine-scale detail and double counting

- **The detail kept (arm AΔ).** (I − P R) u_diag keeps the Röckle detail below 4 m.
- **Is it worth keeping?**
  - By C3, F_mom does not depend on u_diag, so the diagnostic contributes only its sub-4 m high-pass.
  - That high-pass is also where the binary zone edges sit. Those edges caused Phase 4's grid
    sensitivity and QES-Turb's spurious strain, so the kept detail may be mostly artefact.
- **Arm A0, coarse-only, declared beside AΔ.**
  - Run the coarse momentum from the plain profile, with no Röckle zones and no first fine solve.
  - Set u0 = P(F_mom) on the fine grid, and run one fixed-flux fine projection. It converges quickly,
    because u0 is already divergence-free at coarse level.
  - Cost: preparation + coarse solve + a short projection (P2.9).
  - **Decision:** if A0 is within the M1c and M3 tolerances of AΔ, A0 becomes the momentum mode. It is
    simpler, independent of the start, and the reversal problem below disappears. If AΔ is clearly
    better, the Röckle detail has earned its place.
- **The reversal problem (AΔ only).** Where momentum has reversed the coarse flow, the Röckle detail no
  longer fits; for example, a cavity may have moved.
  - **The diagnostic:** flag fine cells where the coarse direction changed by more than 90°, and report
    the fraction of receptors that fall in them.
  - **The declared variant:** damp the fine residual in those cells. It is adopted only if it improves
    the pattern on the development cases.
- **If corner jets prove narrower than 4 m.**
  - Case A in M1c tests this directly: corner streams of a measured 16 m-wide tall building against M0a
    and the measurements. M3 would show it again: the tower effect is present in the coarse field but
    lost at the receptors.
  - The upgrade is then a few fine-grid momentum smoothing steps in a near-ground band (H04c in
    `CLAUDE_WIND_EXPERIMENTS.md`), its cost assessed separately.

#### P2.9 Performance budget

**Re-baseline first (M0c).** The 7 s is from the historical validation. It is re-measured under the
timing protocol (below), and all targets are relative to the re-measured value.

**Per direction, Case E at 2 m** (1.8–2.6 M fine cells, about 0.3–0.6 M coarse cells before any padding):

| Stage | Today | AΔ target | A0 target |
| --- | --- | --- | --- |
| Preparation | ≈ 4 s | ≈ 4 s | ≈ 4 s |
| Coarse geometry (per direction until a session API exists) | — | ≤ 0.3 s | ≤ 0.3 s |
| Diagnostic solve and turbulence | ≈ 3 s | ≈ 3 s | turbulence only |
| Coarse momentum, including any padding | — | ≤ 3 s | ≤ 3 s |
| Transfer and fine projection | — | ≤ 1 s | ≤ 2 s (one projection from a coarse-consistent start; estimate) |
| **Total** | **≈ 7 s** | **≤ 12 s target, 20 s hard limit** | **≤ 12 s target, 20 s hard limit** |

**What 3 s buys, and why it is the hinge.**

- **Cost per step (estimates).** F11's unmeasured figures are about 20 WU per step and 1 ns per WU·cell.
  At those figures, 3 s is about 300 steps on 0.5 M cells; a bandwidth estimate gives about half that.
- **Steps needed.** Case E is 125 coarse cells across, so one free-stream flow-through at a CFL of about
  1 is about 125 steps. E5a was still changing after 1.65 flow-throughs. So 150–300 steps is tight, and
  the budget must hold from a plain start.
- **Measured, not assumed.** No runtime is claimed from assumed work per cell. M1b measures both factors
  before anything else is built, and M4 measures the integrated stage.
- **Padding.** If M1c adopts padding, it may add 50–75 % coarse cells (estimate). They count inside the
  3 s.

**At 1 m** (13–19 M fine cells, 31–37 s today):

- The coarse grid is the same as at 2 m, so momentum costs about the same.
- The re-projection is local but runs on 13–19 M cells: at 20 % of 6,000 sweeps, about 6–7 s
  (estimate).
- The target is ≤ 1.3× today, well inside the 120 s detail-tier target.

**Directions.**

- **Linearity in inflow speed (C5).** With fully rough walls and negligible molecular viscosity, the
  equations are scale-invariant in U_ref. Every threshold is non-dimensional, including the stopping
  rule, so both speeds stop at the same step.
  - **Gate:** K differs by at most 1e-4 between U_ref = 2 m/s and 10 m/s. The molecular term makes the
    difference nonzero, so it has to be measured.
  - If the gate holds, comfort statistics still need only one solve per direction, and the cost of
    12–36 directions grows by the same factor of at most 1.7×.
- **Optional warm start.** Start each direction from the neighbouring direction's coarse solution.
  Adopt it only if it saves at least 30 % of the steps.

**Memory.** About 20 coarse arrays × 0.5 M cells × 8 B ≈ 80 MB. Anderson acceleration adds up to 8 stored
iterates, about 100 MB. Peak process RSS limits: 2 GiB for fast AIJ at 2 m, 8 GiB for the
complex/enhanced tier, with no swapping.

**The full grid as the enhanced mode.**

- If M1b cuts the step count about 3× against E5a, a full-grid 2 m solve takes about 13 s (estimate).
- With preparation that misses the 20 s fast limit, but fits Case E's 60 s accuracy-for-time allowance.
- **The allowance:** a candidate may use up to 60 s per Case E direction at 2 m only if it passes its
  accuracy gates. These include at least 15 % lower speed MAE in each E state, at least 20 % lower
  ΔK MAE, and at least 10 % improvement over the best ≤ 20 s candidate with a paired 95 % interval
  excluding no improvement (`QES_PHYSICS_MODEL_EXPERIMENTS.md` §2.1).
- An enhanced mode is never presented as the fast mode.

**Native multigrid for the fine projection** is not a prerequisite, because the coarse system is small.
It is still the largest single speed-up at 1 m; with it, the whole momentum mode could become cheaper
than today's legacy solve.

**Timing protocol** (`QES_PHYSICS_MODEL_EXPERIMENTS.md` §2.2).

- **Machine:** the validation workstation, four physical threads, one direction at a time, no
  concurrent jobs.
- **Workflows:**
  - **Cold:** a fresh worker; includes imports, City loading, preparation, every model stage, the mass
    solve, requested turbulence, sampling and writing the pedestrian plane.
  - **Warm:** same process and City, with only permitted geometry and operator caches.
- **Repetitions:** screening uses three repetitions of Case E N, E, SW and W and the three Case D
  directions; promotion uses three complete sequential direction sweeps, alternating baseline and
  candidate.
- **Reported:** median, empirical p95 and maximum, without removing slow runs. Every direction's median
  and the p95 must meet the limit.

#### P2.10 What does not change

- **Off by default.** Momentum defaults to `off`. With it off, legacy, bounded and adaptive
  (`pedestrian-v1`) results stay bitwise identical.
- **QES-Turb** runs on the final field as it does today. Its k-pattern weakness is shared by RANS and is
  outside this plan (P1 covers its inflow level).
- **Provenance** records:
  - the momentum settings, the arm (AΔ or A0) and the coarse grid;
  - the top treatment and any padding;
  - the solver arm, the step count and the convergence status;
  - the connectivity audit and the merged-cell count;
  - the fraction of Δ retained;
  - the ground z0 used and its source.

#### P2.11 Mechanism tests and acceptance

**Mechanism tests, reported before aggregate scores. Nothing is tuned against them (§6):**

1. The empty-domain homogeneity test (C6, T3): the coarse empty domain gives Δ = 0 exactly; the full
   pipeline keeps the profile within 2 % at 2 m.
2. Isolated buildings (Cases A and B, held out): reattachment length, and the width and recovery of the
   far wake (§2: Case B's measured far wake is 0.30–0.46 U_H, where dtcc-qes gives about 0.6).
3. Regular cube arrays: canopy mean profiles from the literature (§9, task 6).
4. The fetch test (P0.2): R(log fetch, error) near zero in E-before and E-after (development).
5. Towers: the sign and size of ΔK within 0.5 H (31 m) of the Case E tower (development), and of Case C
   2H−1H within about 29 m (held out).
6. The Case D angle trend through the thermistor operator H (P0.1, development).

**Acceptance, in addition to M3's gates:**

- **Held-out cases.** On Case C (each height, thermistor K) and Cases A/B (|U|/U_H), the hit rate is
  higher than the parent's. Test it with the 95 % interval of the paired difference
  (`tools/experiment_tools/statistics.paired`, whose `interval` is a 95 % percentile bootstrap); it must
  lie above zero.
  - **Groups:** for C, D and E, the probe id (all directions of a probe together; a mirrored Case D copy
    shares its source probe's group); for A and B, each measured point.
- **Development cases.** No development case is worse than the parent beyond the same interval.
- **Correlation.** R is no lower than the parent's by more than 0.02 in any comparison (T7). The
  physics plan's common guardrail is looser: no non-target comparison more than 5 % worse in MAE, R not
  more than 0.03 lower (`QES_PHYSICS_MODEL_EXPERIMENTS.md` §3.5). The tighter rule governs.
- **Fetch.** The fetch test (item 4) passes.
- **Default change.** It additionally needs unseen tall-building data (`ACCURACY_CLOSEOUT_PLAN.md`, D2)
  and the H09 transfer set (M6).

#### P2.12 Phases and gates

Each phase has a gate. Failing a gate stops the line or switches to the declared fallback. There are no
closure sweeps.

**Sequence:**

1. M-setup.
2. M0b, M0c and M1a, in parallel. M0b, the external RANS reference, starts at once: it is the long pole,
   and it is needed before the M3 decision.
3. M1b, the feasibility gate.
4. M0a.
5. M1c-native, then M1c.
6. M2.
7. M3.
8. M4, M5 and M6.

M0d is done by this revision (below).

**Where code goes.**

- **Python phases** (M-setup, M1a, M1b, M0a, M1c, M2, M3): `research/momentum/`, with outputs in its
  ignored `output/`.
- **M1b's compiled kernel and M4's C++:** a separate research extension, for example
  `research/momentum/native/`. `src/qes_core` stays untouched until M5.
- **M5:** in `src/`.
- **Tests:** in `research/momentum/tests/`, run explicitly. The repository's `testpaths` collects only
  `tests/`.

**M-setup. Make the starting code run on `main`** (new; about 2–3 days)

- **Dependency.** Add a dependency group `momentum = ["pyamg"]` to `pyproject.toml` and run `uv lock`. If
  M1b chooses numba, add it then.
- **Adapter.** `research/momentum/geometry.py` builds the E5a inputs from a dtcc-qes run on `main`:
  - `run_inputs(args)`: `wind.run` with `turbulence=wind.Turbulence()`;
  - `grid(result)`: `mac_pressure.Grid(~isin(result.cell_flags, (0, 2)), result.resolution,
    result.resolution, result.z_faces)`;
  - `length(result)`: `result.turbulence.mixing_length`, with NaN and solid cells set to 0;
  - `ground_z0(profile)`: decision 5 (P2.5);
  - `plain_start(grid, profile)`: `grid.ambient(profile.evaluate)`, enforced and projected by
    `Pressure`;
  - `qes_start(grid, result)`: cell-centre velocities averaged to faces, then projected.

  The QES start is approximate on `main`. E5a used the exact native faces; the difference matters only
  for M1b's start comparison and is reported as such.
- **Tests,** replacing the 19 that were lost:
  - the projection's divergence is at most 1e-10 relative;
  - the discrete gradient and divergence are adjoint (D = −Gᵀ) on a small masked grid;
  - an empty domain with the ambient source keeps the profile: maximum change at most 1e-6 U_ref after
    100 steps;
  - K is unchanged between U_ref = 2 and 10 m/s (C5);
  - `Momentum.residual` falls on `empty-check`;
  - `cases.py` builds all four named cases.
- **Smoke run:** 50 steps of `dense-canopy-0` from the plain start, recording seconds per step.
- **Done when:** the tests pass, the smoke run completes, and its time per step is recorded here.

**M0. Yardsticks**

- **M0a: an in-house full-grid reference** (after M1b, with its winning solver).
  - No budget limit. Mechanisms:
    - `dense-canopy-0`;
    - Case A;
    - `wall-0`;
    - `tower60-0`, if it fits the cell cap;
    - the small-block canopies of M2;
    - one mechanism at 1 m, for the three-layer exception (P2.4).
  - **Gate (C3):** converged by the P2.6 criterion, with the QES start and the plain start within
    0.01 U_ref of each other at the receptors.
  - It also calibrates the stopping rule (P2.6). This is the numerical truth for the coarse
    approximation.
  - **Cost (estimate):** at E5a's 2.3–2.6 s per step on 1.25 M cells in NumPy, 3,000 steps take about
    2 h per history; less with M1b's solver.
- **M0b: an external RANS reference** (starts now; the long pole).
  - OpenFOAM or IBOFlow (from FCC, a DTCC partner), run through the same harness and probes.
  - It covers the 11 M3 runs and Case A at 0°.
  - E-after SW is also run on a guideline-sized domain, which separates domain error from closure error.
  - **Setup requirements** (`QES_PHYSICS_MODEL_EXPERIMENTS.md` §3.2):
    - a validated steady RANS with an inflow consistent with the tunnel's;
    - domain clearances to the reference solver's own guidelines, not QES's shallow top;
    - mesh and iteration checks, with vertical as well as pedestrian samples;
    - up to six refinements, chosen by geometry difficulty before any comparison.
  - If its uncertainty is comparable to a proposed gain, the conclusion is inconclusive.
  - **Cost:** about 11 runs × 1–3 h on 16–32 cores (H01 in `CLAUDE_WIND_EXPERIMENTS.md`).
  - **Required before the M3 decision,** not only before promotion: it puts a number on "near-RANS", and
    the M3 decision table depends on it.
  - Its setup also prepares the 24 H09 reference runs that M6 needs.
- **M0c: timing re-baseline.** Re-measure Case E and Case D at 2 m and 1 m under the timing protocol
  (P2.9).
- **M0d: close E5a — done.** E5a's global-Δt solver is numerically infeasible within the pilot's budget.
  Its remaining histories are replaced by M1b and M0a, and no new physical conclusion is drawn from
  them.

**M1a. Geometry audit** (a few days; geometry only)

- **Cases:** A, B, D and E (both states), at 2 → 4 m and 1 → 4 m. It needs only the solid masks, which
  `main` provides.
- **Reported:**
  - connectivity splits, as a fraction of the fluid volume below 2 H̄;
  - the unresolved fraction of frontal area;
  - small and merged cells;
  - layers across H̄;
  - coarse cell counts with and without padding.
- **Gate:** a case with split volume above 1 % is excluded at 4 m, and the result says so.
- **If Case E is excluded:** the fast coarse line stops. Only the full-grid enhanced mode continues
  (M1b → M0a → M3 with the full grid).

**M1b. Solver spike and kernel benchmark** (the feasibility gate)

- **Grid:** E5a's binary-mask operators on the full fine grid, with no FAVOR, on `dense-canopy-0` and
  Case A. It runs on `main` through the M-setup adapter.
- **Arms:** S1, S2 and S3 (P2.6).
- **Each arm runs long,** so that its own long solve calibrates the stopping rule.
- **Measured:**
  - steps and work units to the stopping rule, from the plain start and from the (approximate) QES
    start;
  - the convergence rate ρ.
- **Kernel benchmark:** compile the leading arm's step (numba or a small C++ kernel), and time it per
  step on 0.3–0.6 M cells at 4 threads.
- **Gate:** projected coarse stage = (steps from a plain start, scaled to Case E by cells across the
  domain) × measured seconds per step.
  - Target: ≤ 3 s.
  - Limit: ≤ 8 s, which keeps the 20 s total.
- **If it misses:** there is no fast momentum mode. The line continues only as the enhanced mode (P2.9)
  or stops; if it stops, P3 is considered.

**M1c-native. Exact face fluxes** (research build only)

- Expose QES's face velocities and stencil coefficients after the solve, as the reference patch's
  `_solve_experiment(export_projection=True)` and `_geometry_experiment()` did.
- Build it in a research build that never ships (no policy identity change on `main`).
- **Done when:** restricting the exported fluxes gives a coarse divergence equal to the fine residual to
  round-off in the interior coarse cells.

**M1c. A coarse prototype in Python** (in `research/momentum/`, no native change on `main`)

- **Build:**
  - the FAVOR restriction of QES's discrete fluxes;
  - per-axis subgrid drag and small-cell merging;
  - the chosen solver, with second-order advection;
  - prolongation;
  - the fixed-flux re-projection.
- **Arms:** AΔ and A0 (P2.8).
- **Unit tests:**
  - restriction is exact: the coarse divergence of R(u_diag) matches the fine residual to round-off in
    the interior coarse cells;
  - the prolongation preserves the flux identity;
  - FAVOR operators:
    - divergence and gradient are adjoint with area fractions (D = −Gᵀ);
    - a uniform stream past a plate aligned with the flow gets no drag;
    - a manufactured solution with fractional cells;
    - with 0/1 fractions, the new operators reproduce E5a bitwise;
  - a fully resolved building receives zero subgrid drag (T2);
  - the empty domain gives Δ = 0 exactly, and preserves the profile (T3);
  - K is invariant to U_ref;
  - a no-op test: Δ = 0 returns u_diag bitwise, with zero re-projection sweeps;
  - every linear solve's true residual is checked (T6).
- **Mechanism tests, against M0a:**
  - the three top treatments (P2.4), on `tower60-0` and Case E-after SW;
  - a 2 m grid-origin shift of the geometry;
  - upwind against second-order advection, reporting ν_num / ν_t in canopy cells;
  - restricted ν_t from M0a against coarse ν_t in canopy cells;
  - the 4 m re-verification of T5: the coarse field against R(M0a) at the receptors.
- **Gates:**
  - the receptor vector RMS difference from M0a is at most 25 % of the diagnostic field's own
    difference, or at most 0.02 U_ref;
  - the origin shift changes receptor K by at most 0.02 at p95;
  - the step count stays within M1b's feasible budget;
  - at least 90 % of Δ retained (AΔ);
  - the connectivity audit is reported.
- **Trigger:** if the coarse ν_t is more than 2× below the restricted M0a value in canopy cells, no
  drag law can fix it. Go to the k–ℓ variant (P2.5) instead of M2.

**M2. Subgrid drag by upscaling** (no AIJ data)

- **Fitting set.** It spans b/Δ = 1–5, building size against coarse cell size:
  - the eight E1b canopies: `cases.canopy_matrix()`, densities 0.16 and 0.36, aligned and staggered,
    0° and 45°;
  - small-block canopies with 6–8 m blocks, 4–6 m streets and H = 6 m, aligned and staggered, at 0° and
    45°, built with `cases.add_block`;
  - tiles of the non-AIJ `industrial_residential` geometry (`tools/urban_wind_cases.py`), which H05
    allows for training. The three H09 families (`perimeter_neighbourhood`, `slab_estate`,
    `mixed_downtown`) stay out.
- **Fit:** one C_d, so that the coarse solution matches R(M0a) in receptor and plane vector RMS.
- **Identifiability:** report the objective against C_d. A flat curve means C_d is not identified, and
  the result says so.
- **Freeze** the value afterwards.
- **Gate:** one C_d serves all cases within the M1c tolerance.
- **If no single value does:** use the scale-aware form declared now. C_d becomes a function of λ_f and
  of the unresolved fraction of frontal area, fitted once and frozen. Array RANS shows sectional drag
  varying with λp and height (Santiago et al. 2008 [verify]), so this is the likely outcome.

**M3. AIJ screen** (Python, overnight)

- **Runs:**
  - Case E at SW, SSW, E and WSW in both states, and Case D at three directions: 11 runs (F11). These
    are the four directions whose measured K changes most between the states.
  - Cases A and B at their measured directions; B's inferred V-sign flip applies.
- **Gates, F11's H11a in full,** with baselines recomputed on this subset:
  - Case E:
    - ΔK MAE at least 20 % below the baseline;
    - |mean ΔK bias| ≤ 0.05;
    - balanced sign accuracy ≥ 0.82;
    - strongest-speed-up recall ≥ 0.70 (the tower metric);
    - |FB| ≤ 0.2 for Case E before;
    - median per-direction R ≥ 0.6 in both states.
  - Case D split fibre: R ≥ 0.55, and median angle error ≤ 25°.
  - P2.11's acceptance, including R and slope (T7) and the fetch test.
  - Cases A and B are reported per region (upwind, side, wake), with no gate. They serve as mechanism
    evidence.
- **Metric definitions** (`QES_PHYSICS_MODEL_EXPERIMENTS.md` §3.4).
  - **Balanced sign accuracy:** on measured clear changes |ΔK| > 0.04, the mean of the recall of
    increases and the recall of decreases. A predicted zero counts as wrong. The full-matrix baseline
    is 0.768.
  - **Strongest-speed-up recall:** per direction, the overlap between the ten largest measured positive
    changes and the ten largest predicted changes (fewer where fewer increases were measured), with
    ties broken by probe id, macro-averaged over directions.
- **Observables.**
  - Gates use the raw mean-vector output.
  - Against the thermistors, they are labelled a mismatched observable. The thermistor operator H (P0)
    and √(U² + 2k), with k from QES-Turb on the final field, are reported beside them.
- **Uncertainty.**
  - Paired intervals come from resampling spatial groups and directions, keeping before/after pairs and
    mirrored D copies together.
  - A threshold crossing whose interval spans zero is inconclusive, not a pass.
- **Comparators.**
  - **Full grid:** the M0a solver on the same runs and the same QES-sized domain, which splits the error
    into closure error and coarse-transfer error (estimate: a 1–2 day campaign).
  - **External:** M0b.
- **Numerical confirmation, before M4.**
  - On `dense-canopy-0` and `tower60-0`, tighten the stopping and pressure tolerances, and refine the
    coarse grid where possible (2 m coarse cells under a 1 m fine grid).
  - At least 75 % of the error reduction must remain. Otherwise the gain is numerically unresolved.
- **Decision** (fixed now, before any M0b result):

  | Coarse | Full grid | RANS (M0b) | Next |
  | --- | --- | --- | --- |
  | passes, ≈ full grid | passes | — | Go native (M4). |
  | fails | passes | — | Fix the transfer, using Tóth–Roe prolongation or near-ground fine smoothing. Alternatively, use the full grid as the enhanced mode, or 2 m coarse cells under 1 m runs. |
  | fails | fails | passes | The closure or the resolution is at fault. Try the one declared variant, the k–ℓ model (P2.5). If that also fails, the momentum line stops, and P3 is considered. |
  | fails | fails | fails the absolute gates | The gates exceed steady RANS. Score by **gap closure** instead: momentum passes if it closes ≥ 50 % of the baseline-to-RANS gap in ΔK MAE and in strongest-speed-up recall, without breaking the guardrails (P2.11). |

**M4. Measured native cost** (before integration)

- **Build** the coarse step kernels in C++ with OpenMP, in a separate research extension, so that
  `src/qes_core` is untouched. M1b's kernel is the starting point.
- **Measure** the integrated coarse stage, transfer and re-projection end to end, under the timing
  protocol at 4 threads.
- **Gate:** the measured Case E total is at most 12 s, and at worst 20 s.
- **If it misses:** offer momentum only as an explicit enhanced mode under the 60 s accuracy-for-time
  rule (P2.9). It is never presented as the fast mode.

**M5. Integration**

- **API:** add `momentum="off" | "coarse"` to the unified run/Solver API. Add the native "project this
  given field, with these fixed-flux faces" entry point (P2.7).
- **Policy:**
  - This is a native edit, so it turns off adaptive acceptance.
  - Re-qualify `pedestrian-v1` with `tools/check_policy_compatibility.py`, and regenerate the audited
    fixtures (P1b).
  - Require bitwise parity when momentum is off.
  - Batch it with P1b's native change.
- **Labelling:** momentum runs get their own policy label and *experimental* maturity, as wind
  profiles did.

**M6. Validation and qualification**

- **Matrix:** the full validation, `validation/run_full_validation.py`: Cases A–E, 46 runs at 2 m and 46
  at 1 m.
- **1 m schedule:** a two-level start where needed (H04c in `CLAUDE_WIND_EXPERIMENTS.md`).
- **External reference:** compare with M0b.
  - The gate is within 0.05 of RANS in per-direction R.
  - A plane RMS difference of at most 50 % of the diagnostic field's (H04b).
- **Held-out transfer set, H09:** the `perimeter_neighbourhood`, `slab_estate` and `mixed_downtown`
  benchmark geometries (`tools/urban_wind_cases.py`), each as is and with one added tower on a clear
  site recorded in advance.
  - **Runs:** 0°, 90°, 225° and 270°; 24 RANS runs generated from M0b onward.
  - **Freeze rule:** predictions are frozen before any error is viewed, and the set is consumed for that
    candidate once viewed.
  - **Gates:** ΔK MAE against RANS falls by ≥ 20 %, macro-averaged, with no family worse; strongest-
    speed-up recall rises by ≥ 0.10 in every family.
- **Cost:** native end-to-end timing against P2.9, under the timing protocol.
- **Reporting:** the results, including failures, are written up.

#### P2.13 Risks

| Risk | Signal | Response |
| --- | --- | --- |
| Too many steps for the budget | M1b's projected coarse stage exceeds 3 s (target) or 8 s (limit) | The best of S1–S3; failing that, enhanced mode only (P2.9) |
| The QES start gives no head start | M1b: plain and QES starts need similar steps | Budgets already assume a plain start. A0 then costs less than AΔ. |
| Numerical diffusion dominates at 4 m | M1c: ν_num / ν_t ≫ 1 in canopy cells, or receptors sensitive to the scheme | Second-order advection is primary. Upwind is used only as a robustness fallback, and is reported. |
| The kept Röckle detail is mostly artefact | A0 ≈ AΔ in M1c and M3 | Adopt A0 |
| Mixing-length RANS is not accurate enough | In M3, the coarse and full-grid solutions agree but both fail while RANS passes | Try the k–ℓ variant once, then stop (M3) |
| Subgrid mixing is missing on the coarse grid | M1c: coarse ν_t more than 2× below restricted M0a | The k–ℓ variant, not a harder C_d fit |
| The near-ground inflow is inconsistent (§3.5) | Over-sheltering in the empty-domain or isolated-building tests, as in prototype A | Decision 5's ground z0; the ambient source keeps the profile; the k–ℓ variant uses the measured k |
| C_d does not transfer from the fitting set to Case E | M2's objective is flat, or C_d differs between the block sizes | The declared scale-aware form; small-block and real-geometry tiles in the fitting set |
| Grid-origin sensitivity | M1c: origin shift changes K by more than 0.02 at p95 | Per-axis subgrid areas (P2.4); if that is still too sensitive, report it as numerical uncertainty |
| The domain top distorts the tower flow | M1c: the closed top is more than 0.01 U_ref from the padded one | Open top or coarse-only padding (P2.4), counted in the budget |
| No steady state exists (shedding behind towers) | The residual plateaus and the receptors oscillate | Report the run as unconverged, with the oscillation amplitude. The coarse grid and the limiter's damping make this less likely. |
| A 4 m grid cannot represent Case E's streets | The M1a connectivity audit fails | Exclude and flag the case. Fallback: the full grid as the enhanced mode. |
| The re-projection undoes the correction | Less than 90 % of Δ retained | Tóth–Roe prolongation |
| Fine Röckle detail contradicts the coarse flow | Many receptors carry the reversal flag | The damping variant, or A0 (P2.8) |
| The gates exceed what steady RANS achieves | M0b fails the absolute M3 gates | Gap-closure scoring, fixed before M0b results (M3) |
| A silent linear-solver failure | A solver reports success with a large true residual | The true-residual check (T6) |

#### P2.14 Out of scope

- LES, gusts and k transport beyond the declared k–ℓ variant.
- New Röckle zones in parallel. They return only if M3 fails.
- Any change to defaults before M6 passes.

### P3. Street-canyon momentum balance (only if the momentum line stops)

Replace the along-street component in dtcc-qes's street-canyon zone with the steady balance between the
shear stress at the canyon top and the friction on the walls and floor (Soulhac, Perkins & Salizzoni
2008). It has no constants beyond the paper's.

- **Would address:** the fetch dependence (§3.2) and channelling at oblique angles (§3.1, the D trend).
- **Would not address:** towers.
- **Risk:** Cases D and E have short streets and many intersections, outside the model's assumptions.
- **First test:** reproduce the paper's own reference cases.

---

## 5. Not pursued, and why

| Idea | Why not |
|---|---|
| The transported scalar as a correction (prototype A) | Fails T1. With predeclared constants and across the literature ranges, it improves only E-before (a level shift), loses correlation in Case E, and gets the tower responses wrong (§2) |
| Recalibrating the output, K' = a + b K | Fitted on E-before (K' = 0.19 + 0.27 K) it lifts E-after from 0.28 to 0.42, but it compresses the windy tail that safety screening depends on, and it is a fit to the validation by construction |
| Tuning the mixing length or C_d to one case | The sweep shows that each constant only moves which case is right (§2, point 7). P2 sets C_d by numerical upscaling without AIJ data (M2) |
| The transported k as the turbulence for `scalar_speed()` | Correlation −0.4 to −0.6 with the measured k |
| Momentum on the full fine grid as the fast mode | About 26 s estimated natively, and E5a did not converge; it stays the reference and the enhanced-mode candidate (P2.0) |

---

## 6. Guarding against overfitting

1. **Constants come from the literature,** written down with their source and range before the first
   score, as in §1.1 and P2.5.
2. **Report every configuration run,** not the best one. This document reports all 12 of prototype A,
   with the ranges over all of them.
3. **Separate development and held-out data.**
   - **Development:** Cases D and E. **Held out:** Case C (all heights) and Cases A/B.
   - **What counts as selection:** choosing a physical constant, a closure or a model variant by its
     agreement with AIJ measurements. Selection is allowed on the development cases only.
   - **Allowed on held-out cases:**
     - numerical choices judged by convergence, cost or agreement with a reference solution of the same
       equations, such as P2's use of Case A in M1b, M0a and M1c, or M2's upscaling, which uses no AIJ
       data;
     - mechanism tests that are reported and not tuned against.
   - **History:** earlier work reported these cases (for example the Case C row in
     `docs/tall-buildings.md`), but its records say it chose its variants on Cases D and E.
4. **What counts as an improvement.** A change counts only if it improves the held-out set and worsens
   no development case beyond its bootstrap interval. q is reported together with R, slope, bias and the
   reference models.
5. **A gain in one case with losses in others is a compensating error,** not progress.
6. **Mechanism tests come before aggregate scores:** the homogeneity test, the fetch stratum, tower ΔK,
   the D angle trend, and the A/B wake.
7. **No default changes without independent data:** D2, and H09 in M6.
8. **Gates and decision tables are fixed before results,** as in M3, and are not weakened after viewing
   results.

---

## 7. Decisions

| # | Decision | Outcome |
|---|---|---|
| 1 | Stop prototype A as a correction method | Agreed 2026-11-17. `research/transport_field/` is kept as evidence (not packaged) |
| 2 | Commit P0, this plan and the research folders | Agreed 2026-11-17, as separate commits |
| 3 | P1b: where the inflow turbulence enters the API | Agreed 2026-11-17: on `Turbulence`, as R11 suggests; batch the re-qualification with the next native change (M5) |
| 4 | P2: resume the momentum plan, with T1–T7; where its code lives | Agreed 2026-11-17. `MOMENTUM_PLAN.md` revision 2 is merged into §4 P2 instead of being brought to `main` separately; the verbatim original is `research/momentum/reference/MOMENTUM_PLAN_rev2.md`. New code lives in `research/momentum/`, which already holds the E5a operators and cases |
| 5 | The near-ground closure input of the frozen closure | Agreed 2026-11-17. Ground z0 is the profile-fit value; the k–ℓ variant uses the measured inflow k. Recorded in P2.5 before any AIJ run |
| 6 | Unseen tall-building data (H02/H03 in `CLAUDE_WIND_EXPERIMENTS.md`) | Agreed: needed before any default change |

---

## 8. Reproduce

**Setup.** Run from the repository root.

- **Environment:** `uv sync --frozen --inexact --group dev --group validate`, plus `--group momentum`
  once M-setup has added it.
- **AIJ data:** in `validation/AIJ_A`–`AIJ_E`, or via `DTCC_QES_AIJ_DATA` (`validation/REFERENCE_DATA.md`).
- **Before measuring anything:** check that the installed native extension is current (`_qes`). A stale
  `.venv` extension has misled measurements before.

```sh
# The validation report with the P0 blocks (reuses stored runs; a fresh clone solves 92 runs first, ~28 min).
uv run --frozen --group validate python validation/run_full_validation.py
uv run --frozen --group validate pytest validation/tests -q
# The prototype: solved fields at 2 m, turbulence off (about 15 min; 1.1 GB in research/transport_field/cache).
uv run --frozen --group validate python research/transport_field/fields.py A B C D E
# Empty-domain homogeneity ("tail" or "fit" approach stress).
uv run --frozen --no-sync python research/transport_field/check_equilibrium.py fit
# One configuration over the cases (out/<tag>/), then its scores (about 6 min per configuration).
uv run --frozen --no-sync python research/transport_field/batch.py fit_local CDE stress=fit
uv run --frozen --group validate python research/transport_field/evaluate.py fit_local CDE
uv run --frozen --group validate python research/transport_field/isolated.py iso_fit_local stress=fit
# All configurations in one table (out/summary.md); the sweeps that produced them: sweep.sh, sweep2.sh.
uv run --frozen --group validate python research/transport_field/summarize.py
# Shipped options, their scores, and the prototype's fetch analysis.
uv run --frozen --group validate python research/transport_field/options_runs.py w3tb CDE wake=3 tall_buildings=1
uv run --frozen --group validate python research/transport_field/options_scores.py
uv run --frozen --group validate python research/transport_field/fetch_compare.py
# The momentum cases (no pyamg needed for this).
uv run --frozen --no-sync python -c "import sys; sys.path.insert(0, 'research/momentum'); import cases; print(cases.arguments('dense-canopy-0')['run']['bounds'])"
```

---

## 9. Next steps, in order

| # | Task | Depends on | Done when | Rough effort |
|---|---|---|---|---|
| 1 | Commits of decision 2 | – | Done 2026-11-17: P0, then the plan with the research folders, on `main`, not pushed | – |
| 2 | P1a: the QES-Turb k check (P1a) | – | The report line and its unit test exist; the values are recorded in this file | ~1 day |
| 3 | M-setup: dependency group, geometry adapter, rewritten operator tests, smoke run (P2.12) | – | M-setup's "done when" | 2–3 days |
| 4 | M0b: external RANS reference (P2.12). It needs a cluster and OpenFOAM or IBOFlow | – | 11 runs plus Case A and E-after SW (guideline domain) in the harness | weeks, external compute |
| 5 | M0c and M1a: timing re-baseline and geometry audit (P2.12) | 3 for M1a's coarse counts | Their reports, and M1a's gate | ~1 week |
| 6 | Canopy reference data for P2.11 test 3 | – | See below | ~1–2 days |
| 7 | M1b: solver spike and kernel benchmark, the feasibility gate | 3, 5 | M1b's gate met or failed | ~1–2 weeks |
| 8 | P1b: R11 in native code, batched with M5 if the momentum line reaches it | 2 | P1b tests pass; re-qualified; version bumped | 2–4 days with re-qualification |

After task 7, P2 continues in its own order: M0a, M1c-native, M1c, M2, M3, then M4, M5 and M6
(P2.12). Each step's gate decides whether the next one starts.

**Task 6, data for P2.11 mechanism test 3.**

- **Arrays:** the λp = 0.25 arrays of equal-height cubes. These are the staggered and square arrays of
  Cheng & Castro (2002, wind tunnel), and the aligned, staggered and square arrays of Coceal et al.
  (2006, DNS); check the exact array set against the papers.
- **Quantities:** the spatially averaged mean streamwise velocity ⟨U⟩/U_ref against z/h for
  0 ≤ z/h ≤ 3, and the averaged shear stress ⟨u'w'⟩/U_ref² where it is published.
- **Format:** one CSV per array in `research/canopy_reference/` (columns `z_over_h`, `U_over_Uref`,
  `uw_over_Uref2`), plus `SOURCE.md` with the citation, the figure, the digitising tool and the
  estimated digitising error.
- **Licence:** use values digitised from published figures, with citation. Use the authors' raw data
  only with permission, and record it.
- **Metric for P2:** the RMS difference of ⟨U⟩/U_ref over 0 ≤ z/h ≤ 2, and the mean in the canopy
  (z < h).
- **Done when:** the files exist for at least two arrays, and the metric is computed once on a test
  profile.

Tasks 2, 3, 4 and 6 are independent and can start at once. The effort figures are estimates, not
measurements.

**Known limits of the evidence:**

- **The thermistor operator** is fitted at 0° only (§3.1).
- **The fetch** ignores elevated slabs and building height (§3.2).
- **Scale of the scores:** the prototype's scores are at the 2 m grid, P0's at 1 m.
- **Case C coverage:** Case C was run for 4 of the 12 configurations.
- **R11's numbers** predate 0.1.0b5.
- **E5a's numbers** in P2.3 come from its report in the git-ignored archive, and its tests were lost.
- **The QES start** on `main` is approximate until M1c-native.
- **References:** page numbers are from memory, and "[verify]" marks references not yet checked.

**References.**

- AIJ guideline for practical CFD of the pedestrian wind environment: doi:10.1016/j.jweia.2008.02.058.
- Blocken, B., Stathopoulos, T. & Carmeliet, J. (2007) *Atmos. Environ.* 41, 238–252.
- Cheng, H. & Castro, I. P. (2002) *Boundary-Layer Meteorol.* 104, 229–259.
- Coceal, O. & Belcher, S. E. (2004) *Q. J. R. Meteorol. Soc.* 130, 1349–1372.
- Coceal, O., Thomas, T. G., Castro, I. P. & Belcher, S. E. (2006) *Boundary-Layer Meteorol.* 121,
  491–519.
- Gowardhan, A. A. et al. (2011): QUIC-CFD, a fast-response urban RANS solver [verify].
- Hirt, C. W. & Sicilian, J. M. (1985): the FAVOR porosity technique [verify].
- Kato, M. & Launder, B. E. (1993) Proc. 9th Symp. Turbulent Shear Flows.
- Macdonald, R. W., Griffiths, R. F. & Hall, D. J. (1998) *Atmos. Environ.* 32, 1857–1864.
- McAdams, A. et al. (2010): a parallel multigrid Poisson solver for fluid simulation [verify].
- Richards, P. J. & Hoxey, R. P. (1993) *J. Wind Eng. Ind. Aerodyn.* 46–47, 145–153.
- Santiago, J. L. & Martilli, A. (2010) *Boundary-Layer Meteorol.* 137, 417–439.
- Santiago, J. L. et al. (2008): the sectional drag coefficient of building arrays against packing
  density [verify].
- Soulhac, L., Perkins, R. J. & Salizzoni, P. (2008) *Boundary-Layer Meteorol.* 126, 365–388.
- Tóth, G. & Roe, P. L. (2002): divergence-preserving prolongation and restriction [verify].
- Van Doormaal, J. P. & Raithby, G. D. (1984): SIMPLEC [verify].
- Walker, H. F. & Ni, P. (2011): Anderson acceleration for fixed-point iterations [verify].

---

## 10. Changes in revision 3

From an independent read of revision 2 by someone without the context:

- **Constraint names.** This plan's constraints were renamed T1–T7, because `MOMENTUM_PLAN.md` already
  has its own C1–C7.
- **Order and fallback.** P2 now follows `MOMENTUM_PLAN.md`'s own phase order and its own fallback.
- **Held-out data.** "Selection" is now defined.
- **The frozen closure.** The conflict over the ground z0 became decision 5.
- **P1a:** fully specified.
- **P2 acceptance:** a 95 % interval and defined bootstrap groups.
- **Task 6:** specified.
- **Evidence:** tracked copies in `research/transport_field/evidence/`.
- **Smaller corrections:** smaller wording and pointer corrections.

## 11. Changes in revision 4

- **Decisions 1–6 agreed** (§7).
- **The momentum plan is merged.** `MOMENTUM_PLAN.md` revision 2 is now §4 P2:
  - its requirements (P2.1), evidence (P2.3), architecture and geometry (P2.4), closure (P2.5), solver
    (P2.6), transfer (P2.7), double counting (P2.8), budget (P2.9), invariants (P2.10), phases and gates
    (P2.12), risks (P2.13) and scope (P2.14);
  - T1–T7 are folded into the places they apply (P2.2);
  - decision 5 is applied to the closure.
- **Adapted to `main`:**
  - the code moved from git-ignored `experiments/` to `research/momentum/`: the operators unchanged,
    the cases checked identical, the native-export patch kept as a reference;
  - what `main` does and does not provide is stated (P2.0);
  - a setup phase replaces the lost tests (M-setup);
  - a research-only native export is added for exact flux restriction (M1c-native);
  - M0d is closed here;
  - the E5a report's numbers are restated;
  - the dead `PAPER_OUTLINE.md` references are resolved.
- **Definitions inlined from other plans:**
  - the timing protocol and the 60 s accuracy-for-time allowance;
  - the convergence tolerances;
  - the H11a gates;
  - balanced sign accuracy and strongest-speed-up recall;
  - the M0b reference requirements;
  - the H09 transfer set;
  - the M2 fitting set.
- **§9 renumbered** for the merged work.
