# Transported speed field and coarse momentum correction: findings and plan

Revision 6, 2026-11-17, based on `main` 5f84efc (0.1.0b7, native identity df09ee9d). History:

- revision 1, 2026-11-16;
- revisions 2–3, 2026-11-17: a newcomer read;
- revision 4, 2026-11-17: merges `MOMENTUM_PLAN.md` revision 2 into §4 P2;
- revision 5: resolves the implementation contracts and acceptance gates (§12);
- revision 6: amends four of them after a measured review, `TRANSPORT_FIELD_PLAN_REV5_REVIEW.md` (§13).

This file governs over the archived plans; P2.11 is the sole accuracy-gate specification.

**Status.**

- **Prototype A:** done and rejected as a correction method. Its code is in `research/transport_field/`.
- **P0:** done in `validation/`.
- **P1a:** done 2026-11-17; the current approach-k ratios are recorded below. **P1b:** not started.
- **P2:** M-setup in progress. A separate research-only native build now exports the complete
  physical wall-distance mixing-length field with exact interior parity; its installed/shipping
  counterpart is unchanged. The adapter-backed mechanism checks now run. Full research qualification
  of 184 B0/B1 cases passes float64 stopping and covariance checks and restores all 33 K_T gaps.
  Subsequent four-case pilots resolve the top and lateral inconsistencies and pass numerical
  conservation over every physical fluid cell. The open boundary condition's inflow changes
  and local re-entry remain for physical review; calibration is still inconclusive before
  M-setup can pass. §4 specifies the experiments and their gates; feasibility and
  accuracy remain unproven. Its starting code is in `research/momentum/`.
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

**Answer: evidence for a missing momentum budget, against this scalar correction.**

- **The Case E level error is strongly associated with fetch.** In E-before, where a building stands within 10 m upwind
  of the probe, dtcc-qes is right on average. With a longer open fetch it is 0.18–0.30 too fast at 2 m
  (0.19–0.31 at 1 m, in the P0 report). The model returns to the free approach flow within about 20 m
  of the last building, and the measured speed does not (§3.2). The transported budget is the only model
  tested that removes this dependence. The shipped `wake=3, tall_buildings=1` option only lowers the
  level; its error still rises with fetch as steeply as the default's. This is consistent with overly
  rapid recovery, but does not uniquely establish the cause or rule out inflow and observation errors.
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
  - **First gate:** a plain-start solver spike that screens out implausible budgets; M4 measures
    feasibility.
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

### 3.2 Case E: the error is strongly associated with upwind fetch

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
- **The transported budget gets the slope right in E-before**, which supports testing a momentum
  budget for the level error; it is not a unique causal identification. In E-after the same budget is 0.10–0.21 too slow at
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

**P1a completed, 2026-11-17.** `validation/aij/turbulence_check.py` adds one line per case/state
to the Flow features block, pooling eligible cells across all directions. Synthetic tests cover
cell selection, log-height interpolation, independent normalisation, pooled medians and state/grid
reporting. All 141 validation tests pass; the full report reused all 92 fingerprint-current runs
and completed with no failures. `src/` is unchanged.

| Case/state | Median ratio, 1 m grid | Eligible cells / directions | Median ratio, 2 m grid | Eligible cells / directions |
| --- | --- | --- | --- | --- |
| D | 0.306 | 95,796 / 3 | 0.251 | 23,650 / 3 |
| E before | 0.188 | 1,027,090 / 16 | 0.166 | 251,023 / 16 |
| E after | 0.188 | 1,027,090 / 16 | 0.166 | 251,023 / 16 |

These supersede R11's 0.44 (D) and 0.31 (E) as the current baseline: the 1 m differences
are −0.134 and −0.122, both larger than 0.05. QES-Turb's F3/F6 fixes in 0.1.0b5 are a likely
contributor (§3.5); the historical upstream-probe population also differs from this specified
whole-plane selection, so this comparison does not isolate the cause. No parameters were tuned.
The grid dependence is retained explicitly for P1b's checks.

Evidence: `research/transport_field/evidence/validation_summary_p1a_f8ff15e.txt`, including the
native binary SHA-256 and the run fingerprint. The imported native identity is `df09ee9d`;
every source hash in its CMake build manifest was checked against the current tree.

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

**P1b revision, 2026-11-21 (agreed and implemented on branch `p1b-inflow-turbulence`).**
`OPENFOAM_RESULTS_PLAN.md` §1–4 showed that the 2 m ratio is not enough. 90 m upstream of AIJ Case A,
QES-Turb's k is 5 times too small at 1.5 m and 16 times too large at 90 m, because the mixing length
κ d is unbounded. A ground roughness alone cannot fix both. The revision replaces the separate ground
roughness with a bounded mixing length:

- **API** (experimental; both options off by default, so default results are bit-identical):
  `Turbulence(mixing_length_bound=λ, inflow_tke=k or (heights, values))`.
  - Blackadar (1962): l = κ d / (1 + κ d / λ).
  - Ambient floor: the internal k is raised so that the stress half-trace equals the inflow k where the
    strain's diagonal is small. ν_T follows k = (ν_T / (c_Pope l))², and the 20 u*² cap still applies.
  - Locally produced k above the floor is unchanged. Velocity is untouched.
- **Constants, fixed before any run:**
  - λ = 0.09 δ, Escudier's outer-layer mixing length (Pope 2000, §10.4).
  - δ is the lowest inflow-table height where U reaches 99 % of the table maximum: A 110 m, D 400 m,
    B 160 m and E 250 m (B and E: the table top, since U still grows there).
  - The validation variant (`RunSpec.turbulence_inflow`,
    `run_full_validation.py --turbulence-inflow`) uses the inflow table's k as the floor. Case C has no
    k table and keeps its baseline runs.
- **Acceptance (the variant, Cases D and E, both grids):**
  - The P1a ratio at 2 m is within 0.8–1.25 (unchanged).
  - The profile ratio at 5, 10, 20 and 40 m is within 0.67–1.5. This is the height check, reported by
    `turbulence_check.profile_report_lines`.
  - Velocity is bit-identical to the baseline runs.
  - These are consistency gates: the floor makes the undisturbed ratio at least about 1 by construction,
    so passing shows the implementation and the bound work. It is not accuracy evidence.
  - The K_T and split-fibre k scores are reported before and after, with no accuracy gate, as before.
- **Defaults** stay unchanged under decision 6 / G9 until independent data support a switch.
- **Results (2026-11-22; evidence in `docs/data/inflow-turbulence/`, campaigns `p1b-default` and
  `p1b-variant` at 51c1bc3+dirty):**
  - **Parity.** The default settings are bit-identical before and after the native edit:
    - velocity and every stored k (probes, planes, k profile) over all 92 runs (`default-vs-before.txt`);
    - plus `compare_native_builds`, CTest, the audited fixtures and pytest (`parity-review.txt`).
  - **Velocity in the variant** is bit-identical to the baseline in all 74 paired runs, A, B, D and E
    (`variant-vs-default.txt`).
  - **Acceptance passes** on both grids. Median QES-Turb / inflow-table k over undisturbed approach cells:

    | case | grid | 2 m | 5 m | 10 m | 20 m | 40 m |
    |---|---|---|---|---|---|---|
    | D baseline | 1 m | 0.306 | 0.136 | 0.230 | 0.681 | 1.815 |
    | D variant | 1 m | 1.001 | 1.002 | 1.003 | 1.004 | 1.038 |
    | D variant | 2 m | 1.001 | 0.999 | 1.003 | 1.005 | 1.040 |
    | E before, baseline | 1 m | 0.188 | 0.205 | 0.821 | 1.171 | 2.035 |
    | E before/after, variant | 1 m and 2 m | 1.000 | 1.000 | 1.000 | 1.001 | 1.000 |

    - At 2–20 m the floor binds, so these ratios are close to tautological, as stated above.
    - At 40 m the floor cannot lower k, so the drop from 1.8–2.0 to 1.0 is the Blackadar bound. With the
      constant fixed before any run, the bound removes the over-prediction aloft.
  - **Per-probe k change** (`variant-vs-default.txt`):
    - The median ratio is 1.0–3.0.
    - In E, p10 is exactly 0.933 in every run. That is the Blackadar factor (1 + κ z/λ)⁻² at z = 2 m with
      λ = 22.5 m: probes where local strain sets k above the floor.
    - p90 is 2.5–8. These are low-strain probes the floor lifts to the inflow k.
  - **Scores, development cases** (2 m grid / 1 m grid; no gate):

    | comparison | q | R | FAC2 | FB |
    |---|---|---|---|---|
    | D thermistor √(\|U\|²+2k), baseline | 0.25 / 0.27 | 0.40 / 0.41 | 0.67 / 0.65 | +0.29 / +0.28 |
    | D thermistor √(\|U\|²+2k), variant | 0.31 / 0.32 | 0.39 / 0.40 | 0.74 / 0.74 | +0.23 / +0.22 |
    | E before √(\|U\|²+2k), baseline | 0.08 / 0.08 | 0.35 / 0.28 | 0.54 / 0.51 | −0.63 / −0.65 |
    | E before √(\|U\|²+2k), variant | 0.08 / 0.07 | 0.39 / 0.32 | 0.52 / 0.50 | −0.65 / −0.67 |
    | E after √(\|U\|²+2k), baseline | 0.26 / 0.25 | 0.34 / 0.31 | 0.70 / 0.68 | −0.37 / −0.40 |
    | E after √(\|U\|²+2k), variant | 0.27 / 0.24 | 0.37 / 0.34 | 0.70 / 0.68 | −0.39 / −0.42 |

    - D improves (q, FAC2, FB).
    - E is mixed: R rises, but the bias, already too fast in E, grows by 0.02, since the floor only adds k.
    - The D direction biases of √(|U|²+2k) move by +0.02 to +0.03 (0°: −0.00 → +0.02).
  - **Held out: A and B, k/U_H²**, reported only because the constants were fixed beforehand; nothing
    was chosen on them:
    - A: q 0.08 → 0.27, FB −1.24 → −1.00.
    - B: q 0.03 → 0.10, FB −0.99 → −0.71.
    - Both still over-predict mean k (FB < 0) through a few large values (slope 0.02–0.05). The cause is
      near-building k, not inflow k, so P1b does not address it.
  - **Decision.** The options stay experimental and off by default (decision 6 / G9). The evidence is
    consistent, not independent:
    - the 40 m correction and the held-out k gains support the bound;
    - the floor's score effect is small and has opposite signs in D and E.

    Revisit the default only with independent profile data, for example the 05 follow-up case's
    upstream k profile.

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
- `native/full_domain_mixing.patch`, `native/build_research.py`: the isolated full-domain
  wall-distance length export adopted during M-setup; `native/verify_research.py` checks parity/cost.
- **Not preserved:** the 19 operator tests the E5a report mentions do not exist on disk.

**What `main` provides without native changes.**

- The solid mask: `WindResult.cell_flags`, with flags 0 and 2 solid.
- `WindResult.z_faces`.
- The interior closure length ℓ = 0.4 × wall distance: `WindResult.turbulence.mixing_length`, when
  the run requests `wind.Turbulence(mixing_length="wall_distance")`. Its physical lateral shell and
  top layer are NaN on `main`; the isolated research build now supplies the full field.
- The diagnostic velocity at cell centres.
- **With the research length export:** M1b and M0a can run on a binary mask from a plain start.
  M1c's A0 arm and M2 need no further native geometry change: A0 restricts the ambient profile,
  and its coarse operators are built in M1c.

**What `main` lacks.**

- **A way to run QES-Turb on a supplied velocity field.** Turbulence runs only inside a solve: the
  native module exposes `prepare`, `solve`, `_solve_trace` and `_solve_experiment`. The K_T observable
  (P2.11) of a Python candidate, of M0a and of the M0b fields needs one. Task M1c-hook (P2.12) adds it
  to a research build.
- **QES's face velocities and stencil coefficients,** which the exact flux restriction of arm AΔ needs.
  Port the exports in the reference patch to a research build, or add an equivalent export. That is
  task M1c-native, needed only if AΔ is pursued (P2.12).
- **A "project this given field with fixed-flux faces" entry point,** added in M5.

**Dependencies to add (M-setup).**

- `pyamg`, now locked in the `momentum` dependency group.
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
  vector transfer-error gate (P2.7) is C1's working test.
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
          ├──────── restrict fluxes R ────────▶ F0 = R(u_diag)   (preserves fine continuity residual)
          │                                       │
          │                                       ▼
          │                                steady RANS: mixing length,
          │                                drag, wall stress, pressure
          │                                       │ F_mom
          │                                       ▼
          │◀─────── prolong Δ = F_mom − F0 ──── P (flux-conserving)
          ▼
 u0 = u_diag + P(Δ)  →  fine re-projection (measured cost; boundary contract in P2.7)
          ▼
 QES-Turb, sampling, comfort (unchanged)
```

The result takes its coarse scales from the momentum solution and its sub-4 m detail from the diagnostic:
u ≈ P(F_mom) + (I − P R) u_diag + a small local projection correction. That separation of scales is what
satisfies C4.

- **Arm A0, coarse-only, is implemented first:** F0 = R(ambient profile) and u0 = P(F_mom)
  (P2.8), with no diagnostic solve.
- **Arm AΔ** is the additional arm pictured above. It must earn its extra work in M1c and M3.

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
  - Restriction preserves the integrated fine continuity residual: coarse divergence times fluid
    volume equals the sum of fine divergence times fluid volume, to round-off. It does not erase the
    finite tolerance of the QES solve.
  - Skip the initial coarse projection only if the restricted field passes the pressure operator
    continuity tolerances; otherwise project and count the cost.
- **Boundary ring.**
  - QES does not solve continuity in its outer lateral ring or its top layer (P2.3).
  - The coarse domain therefore covers the fine interior only. Classify its lateral faces by the
    prescribed approach direction: inflow is fixed to the approach profile, outflow has p = 0 and
    zero-gradient velocity. Do not prescribe approach flux on outlets. Apply the chosen top condition.
  - Enforcing these boundaries may change R(u_diag); if so, project it before the coarse iteration,
    record the adjustment, and count its cost. Keep the original R(u_diag) for defining Δ.
  - With coarse-only padding, use the overlap fluxes from the converged padded solution as the fixed
    normal fluxes on every fine overlap boundary; verify their net compatibility before transfer.
  - The ring's own divergence is reported, not tested.
- **Resolved and subgrid walls (T2).**
  - A fine vertical solid/fluid face is resolved only when it lies on a wholly blocked coarse face.
    It receives resolved pressure force and log-law tangential stress, with no subgrid form drag.
  - Other fine vertical solid/fluid faces contribute to unresolved drag. Define A_x as **half** the
    sum of their absolute x-normal projected areas, and A_y likewise; each face is assigned to its
    adjacent fluid coarse cell. Thus a fully unresolved closed box contributes one frontal area per
    axis, not two. Report resolved and unresolved areas separately.
  - Use −½ C_d (A_x/V_fluid) |u_i| u_i,x in x and the corresponding y expression. u_i is intrinsic
    velocity (face flux/open area, reconstructed to the cell); a closed face has zero flux and is
    never divided by zero. The drag's energy sink is non-negative.
  - All physical solid surfaces, including unresolved vertical walls and roofs, receive tangential
    wall stress on their fine area, exactly once; subgrid form drag is separate from wall shear.
  - This is a declared coarse closure, not a proof of pressure/drag separation. Partial apertures
    also affect resolved pressure; the force-budget tests below must detect double counting.
  - **Translation test before M2:** translate a single 8 m and a single 20 m block across a 4 m grid
    by offsets 0, 1, 2, 3 m in each horizontal axis, at winds 0° and 45°. Compare each offset with its
    own M0a fine-mask reference at 1 m or finer; a 2 m mask cannot represent 1 m and 3 m offsets.
    That is 2 blocks × 2 winds × 7 distinct offsets = 28 M0a references, budgeted under M0a. Record pressure force, wall shear and subgrid drag, and their sum.
    The spread across offsets of (coarse total streamwise force − reference force), divided by the
    mean reference drag, must be ≤ 0.10; receptor K changes must also pass M1c's 0.02 p95 gate.
    Before fitting use C_d = 2.0 under the area convention above; repeat after fitting. A failed
    translation gate blocks M2; do not fit away a geometry defect. A wholly resolved block gets zero
    subgrid drag. The resolved/subgrid split can change with origin; per-axis areas do not prevent it.
- **Small cells.**
  - Merge cells with fluid fraction < 0.1 across their largest open face, only within the same
    connected fluid component. Break equal-area ties by neighbour (k,j,i) index. Recompute faces,
    volumes, wall areas and distances conservatively after each merge; never close a fluid cell.
  - If no component-preserving merge exists, reject this coarse representation. Test conservation and
    topology after merging. Report both pre-merge and post-merge cell counts.
- **Connectivity: a hard topology rule, met with component-wise unknowns.**
  - **The rule:** no separated streets may be joined by one pressure or velocity unknown.
  - **Labelling:** face-connected fine fluid components inside every proposed coarse cell, before
    merging.
  - **Representation (M1c):** a coarse cell holding n components carries n unknowns, one per
    component. This is cut-cell agglomeration. Each component gets its own fluid volume, open-face
    fractions, wall areas and distances. A coarse face is split by the components on its two sides,
    so flux passes only between components that share open fine faces.
  - **Merging (the small-cell rule above)** acts on these component cells and never across
    components.
  - **Measured on 2026-11-17** (2 m → 4 m, below about 2 H̄, cached 2 m masks): Cases A, B, C 1H and D
    have no split cells. Case E has 255 in each state, 0.12 % of the fluid volume. The 1 m → 4 m
    audit can only add split cells.
  - **Rejection:** reject a case's 4 m representation only if its split cells cannot be represented
    this way, for example components that share no coarse face and are too small to merge. Report
    the count and volume in every case.
  - **Fallback:** the declared fallback stays the full-grid enhanced mode. If Case E cannot be
    represented, the fast coarse line stops.
  - **Required tests:** a thin wall separating parallel streets, a narrow passage and disconnected
    pockets, each under 0, 1, 2, 3 m horizontal origin shifts. Connectivity and wall impermeability
    must survive restriction, component splitting and merging exactly. A split cell's components must
    carry independent fluxes, verified by a pressure difference across the wall.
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
E5a's starting point, extended for fractions, merging, local Δt, second-order advection and the
discrete ambient source. Each extension requires its own verification before its results are used.

- **Equations:** steady incompressible RANS on the MAC grid, with kinematic pressure.
- **Viscosity:** ν = 1.5e-5 + ℓ² |S|. Request `Turbulence(mixing_length="wall_distance")`;
  `Turbulence()` defaults to height and is not this closure. Use the exported
  `WindResult.turbulence.mixing_length` directly: it already includes κ = 0.4, applied in
  `TURBGeneralData.cpp`. Never multiply it by κ again. Restrict ℓ as a fluid-volume mean.
  Test the exported values on an empty domain and beside a vertical wall. Set solid values to zero;
  a non-finite value in an active fluid cell is an adapter failure, not zero mixing.
- **Walls:** log-law wall stress.
  - **Buildings:** z0 = 0.001 m.
  - **Ground, decision 5, recorded 2026-11-17 before any AIJ run:** z0 is the roughness of the log fit
    to the whole profile, `profiles.friction_velocity(profile, top)["roughness_length"]`, for a
    measured profile; for a `LogProfile`, its declared z0. This is not the tail roughness (§3.5).
  - **Code change this needs:** E5a's driver passed `profile.roughness_length`, which is the tail value
    for the AIJ profiles. The adapter (M-setup) must pass the fitted value to `Momentum(ground_z0=…)`.
- **Ambient source (C6, T3): fixed external forcing, not an urban feedback.**
  - Construct a separate empty-domain operator on the identical grid, including stretching, selected
    boundary conditions, ground z0, the empty-domain length field and the chosen advection scheme.
    For the sampled ambient velocity U_a, define S_a = A_h(U_a) − D_h(U_a), including wall stress in
    D_h. Use zero pressure gradient. This is the negative discrete unforced RHS, not a separately
    differentiated continuum formula. Test cancellation to 1e-12 relative in float64.
  - Compute S_a once. In the urban solve, apply that acceleration per unit fluid volume at the same
    height, averaging conservatively through merged cells. Never recompute it from urban velocity,
    urban mixing length or drag: doing so could cancel the physical shelter being tested.
  - Build the coarse source with its own discrete operators and R(U_a). Compare its integrated forcing
    with restricted M0a forcing and report the difference; discretisation changes need not commute.
  - The E5a source uses (0.4 z)^2 in its ambient viscosity. Replace this construction with the discrete
    residual above before claiming exact preservation. Homogeneity alone does not validate the source
    inside the city or make the choice of z0 physically neutral outside it.
  - **Budget for every mechanism run:** integrated external forcing, advective boundary momentum flux,
    pressure force (outer boundaries and obstacles separately), viscous/wall forces and subgrid drag,
    component by component, using the assembled conservative operator. The signed imbalance must be
    ≤ 1e-3 of the sum of term magnitudes (floor U_ref² A_ref, A_ref = domain cross-section normal to
    inflow). Record the source's fraction of total positive momentum input. Apply the same accounting
    to M0a, the coarse field and transfer-induced changes. A budget failure is a numerical failure.
  - The k–ℓ variant uses the same construction for its empty-domain k balance; urban production and
    dissipation are not included in the fixed source.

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
  - **Production limit:** use P_shear = ν_t S Ω (Kato–Launder form), with
    S = sqrt(2 S_ij S_ij), Ω = sqrt(2 Ω_ij Ω_ij), S_ij the symmetric and Ω_ij the antisymmetric
    velocity gradient. Subgrid production is the non-negative drag work −u_i · f_drag per unit mass;
    do not add resolved pressure work as turbulent production.
  - **Transport:** conservative advection with the selected bounded scheme; diffusion ν + ν_t/σ_k,
    σ_k = 1. Implicit destruction, k ≥ 0, no negative-value clipping to conceal a failed solve;
    zero normal diffusive k flux at solid walls and outlets, prescribed k at inflow and open inflow
    portions of the top. A closed top has zero normal diffusive k flux. Active fluid ℓ = 0 is invalid.
    Require the normalised steady k residual ≤ 1e-3 as well as the momentum/continuity tests.
  - If this variant is triggered, regenerate M0a and M2 references with this same closure before
    fitting drag; comparisons across different closures cannot identify coarse discretisation error.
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

**Stopping rule.** All conditions below must hold.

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
- **Physical continuity at acceptance:** after the final tight pressure solve, require normalised
  divergence RMS ≤ 1e-6 and maximum ≤ 1e-4, solid normal speed ≤ 1e-6 U_ref and relative net boundary
  flux ≤ 1e-6, using `Pressure.diagnostics`'s length/area normalisation. Recompute momentum residual
  and receptor-error estimates after that solve; a pressure cleanup cannot invalidate the stop silently.
- **Contraction estimate:** fit a per-step ρ from the last three successive non-overlapping 50-step
  receptor-change windows, using the larger of the last two ratios raised to 1/50 for each receptor.
  Require 0 < ρ < 1 and three decreasing windows; otherwise remaining error is unknown and the run
  cannot stop. Exact zero changes in all three windows pass this estimate only with the residual and
  continuity tests. Record oscillations; never replace an invalid ρ with a favourable constant.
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

- **Discrete contract.** R sums oriented open-face fluxes. P spreads a coarse face flux over open fine
  faces in proportion to area; internal fine faces are linearly interpolated. Test RP = I on admissible
  coarse fluxes. Use actual cell volumes and face dual volumes in the adjoint test:
  M_c D = −Gᵀ M_f on free faces, with prescribed-boundary terms accounted for separately. This weighted
  identity replaces the unweighted D = −Gᵀ shorthand on stretched, fractional and merged grids.
- **Projection.** Project u0 with isotropic weights. Hold inflow and overlap-top fluxes at F_mom;
  outlets use the coarse outlet condition. For padded runs, all overlap-boundary normal fluxes are
  fixed to the padded solution (P2.4). Check compatibility in every disconnected fine component;
  reject incompatible fluxes rather than silently redistributing them. Stop on physical divergence.
- **No-op.** For AΔ, Δ = 0 returns u_diag bitwise without projection. Otherwise the final field must
  meet the same continuity, impermeability and boundary-flux limits as the pressure operator.
- **Transfer error.** Let E = R(u_final) − F_mom. Define ||F||_W as the RMS of F/open-area over open
  interior coarse faces, weighted by their fluid dual volumes. Define
  e_abs = ||E||_W/U_ref and e_rel = ||E||_W/max(||Δ||_W, 0.01 U_ref).
  AΔ passes if e_rel ≤ 0.10 **and** e_abs ≤ 0.02. A0 passes if e_abs ≤ 0.01.
  This measures vector error, not retained magnitude. Report the same error at receptors.
- **Boundary error.** Each prescribed normal velocity differs by ≤ 1e-3 U_ref; summed absolute flux
  discrepancy divided by U_ref times prescribed open area is ≤ 1e-3. This also works at zero flux.
- **Work gate.** Fine projection takes at most 20% of a matched diagnostic solve's sweeps, including a
  separately timed diagnostic comparator for A0. Both arms must also meet the end-to-end cost gate.
  Coarse-cell cancellation does not guarantee high-frequency-only error or rapid SOR convergence;
  measure it on narrow streets and disconnected pockets.
- **Declared fallback.** Test divergence-preserving prolongation, or the full-grid enhanced mode if
  transfer fails. Tóth–Roe (2002, doi:10.1006/jcph.2002.7120) supplies Cartesian factor-of-two formulas;
  fractional apertures, merged cells and 4:1 transfer require an explicit extension and the same tests.
- **Native entry point (M5).** Add "project this supplied field with these fixed-flux faces"; the Python
  projector implements the same contract in M1c. Today's outer-ring λ = 0 treatment is insufficient.

#### P2.8 Fine-scale detail and double counting

- **The detail kept (arm AΔ).** (I − P R) u_diag keeps the Röckle detail below 4 m.
- **Is it worth keeping?**
  - By C3, F_mom does not depend on u_diag, so the diagnostic contributes only its sub-4 m high-pass.
  - That high-pass is also where the binary zone edges sit. Those edges caused Phase 4's grid
    sensitivity and QES-Turb's spurious strain, so the kept detail may be mostly artefact.
- **Arm A0, coarse-only, declared beside AΔ.**
  - Run the coarse momentum from the plain profile, with no Röckle zones and no first fine solve.
  - Set u0 = P(F_mom) on the fine grid, and run one fixed-flux fine projection. Its convergence cost
    is measured; coarse consistency alone does not establish rapid convergence.
  - Cost: preparation + coarse solve + a short projection (P2.9).
  - **Decision:** A0 is the default research candidate. Adopt AΔ only under P2.11 G11.
    This selection uses development data only, before M6 validation.
- **The reversal problem (AΔ only).** Where momentum has reversed the coarse flow, the Röckle detail no
  longer fits; for example, a cavity may have moved.
  - **The diagnostic:** flag fine cells where the coarse direction changed by more than 90°, and report
    the fraction of receptors that fall in them.
  - **The declared variant:** set the fine residual to zero in flagged cells, with no fitted damping
    factor, then re-project. It must pass the transfer gates and G11 against both A0 and undamped AΔ.
    Do not select the variant using A/B/C or H09.
- **If corner jets prove narrower than 4 m.**
  - Case A in M1c tests this directly: corner streams of a measured 16 m-wide tall building against M0a
    and the measurements. M3 would show it again: the tower effect is present in the coarse field but
    lost at the receptors.
  - The upgrade is then a few fine-grid momentum smoothing steps in a near-ground band (H04c in
    `CLAUDE_WIND_EXPERIMENTS.md`), its cost assessed separately.

#### P2.9 Performance budget

**Re-baseline first (M0c).** The 7 s is from the historical validation. It is re-measured under the
timing protocol (below). The 12 s target and 20 s hard limit are absolute; relative slowdown is
reported against the re-measured baseline, and the 1 m limit remains 1.3× that baseline.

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
- At 13 s plus about 4 s preparation it could fit 20 s before other stages. Only the measured total
  determines whether it is fast or enhanced; estimates do not establish either classification.
- **The allowance:** a candidate may use up to 60 s per Case E direction at 2 m only if it passes its
  accuracy gates, including G10 (P2.11). This is the only accuracy-for-time exception; it does not
  waive topology, conservation, convergence or independent-data requirements.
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
  - transfer e_abs and e_rel (P2.7), and the momentum-budget terms;
  - the ground z0 used and its source;
  - the observation model, turbulence version/settings and comparator fingerprints used for scoring.

#### P2.11 Canonical accuracy specification

This section is the sole source of accuracy gates. M3 screens development data; M6 qualifies the
frozen candidate on the full matrix. Numerical gates in M-setup/M1c and cost gates in P2.9 are separate
mandatory requirements. A reported diagnostic is not an additional acceptance gate. Revisions 5 and 6
change the old gates prospectively, before any P2 result; the old scores remain historical evidence
and are not comparable without recomputation.

**Observables and comparators, frozen before the first P2 score.**

| Dataset | Scored prediction | Diagnostics and limits |
| --- | --- | --- |
| A/B and D split fibre | Mean-vector speed / U_ref | Vector angle, components, wake width and reattachment; D angle gate uses a fixed mask of measured speed ≥ 0.05 U_ref. A prediction below 0.05 U_ref receives 180° error; report counts |
| C, D and E thermistors | Two observables, each scored: mean-vector K = speed/U_ref, and K_T = sqrt(speed² + 2 k_QES)/U_ref with QES-Turb on the final field | Absolute gates (G2, G4) use K, the observable their thresholds were set for. Relative and non-inferiority gates (G1, G5, G7, G10, G11) must pass under **both** K and K_T, so that no decision depends on the observation model. K_T is an RMS-speed **proxy** whose k is unvalidated (§3.5, R11: upstream level 0.31–0.44 of the tunnel's, in-city pattern R ≈ 0); K is a mismatched observable against thermistors. Neither is exact |
| D thermistor sensitivity | H(K) = sqrt(K² + 0.067) | Diagnostic only. The fit is from 0°; bootstrap its paired instrument data to report uncertainty in the constant, and report oblique-angle extrapolation separately. Never apply this fitted constant to C/E |
| M0a and external RANS numerical comparisons | Mean velocity components at identical locations | Do not mix the reference solver's k with QES-Turb in a primary velocity comparison; thermistor comparisons use the same frozen QES postprocessor on sampled reference velocity fields |

- **Common postprocessor:** K_T uses `Turbulence(mixing_length="height")`, the existing public default,
  with the same version and input settings for all candidates and baselines. This is distinct from the
  wall-distance length used inside the momentum solver. P1b is evaluated separately; adopting it
  requires recomputing all K_T rows and rerunning acceptance with one frozen version.
  The k–ℓ variant's internal k is diagnostic only for these scores, avoiding a change of observable.
  For a final field produced outside a dtcc-qes solve (the Python candidate, M0a, M0b), K_T needs the
  research-build hook of M1c-hook (P2.12); until it exists, K_T for such fields is unavailable and every
  gate that needs it is inconclusive.
- **B0:** shipped default. **B1:** shipped `wake=3, tall_buildings=1`. Recompute both on the same grid,
  inflow, probes and turbulence version. Score both under K and K_T.
- **B1-product:** also report B1's public `scalar_speed()` with the harness's existing inflow-k inputs,
  frozen in the run manifest. On E thermistors, require product non-inferiority (table below); this is
  an additional practical comparator, not a reason to switch the primary observation model.
- **Proxy uncertainty:** paired sampling intervals do not include instrument-model error. Report D's
  paired-instrument discrepancy between K_T, H(K) and observations. If the signs of D's candidate-versus-
  baseline MAE improvements under K_T and H disagree, label D thermistor mechanism evidence
  observation-model-sensitive. It cannot independently support promotion or justify tuning k.
  C/E proxy accuracy remains an explicit limitation; independent tall-building measurements with
  documented observables are still required for a default change.

**Metrics.** q uses the existing hit definition (relative error ≤ 0.25 or absolute error ≤ 0.05).
R is Pearson correlation. b is the slope of measured on predicted speed with an intercept; slope
error is |b − 1|. ΔK always means paired after-minus-before **of the observable the gate uses**,
including for ranking and sign metrics. Case E tower-zone means use the
fixed 31 m radius; Case C uses the existing ~29 m mask, recorded by probe id in the manifest.

Balanced sign accuracy uses measured |ΔK| > 0.04 and is the mean recall of increases and decreases;
a predicted zero is wrong. If either class is absent, the metric is undefined, not perfect. Strongest-
speed-up recall is computed per direction: n = min(10, number of measured positive changes), then the
overlap of the n largest measured positive changes with the n largest predicted changes divided by n.
Predicted non-positive changes cannot be recalled positives. Break ties by probe id; macro-average
across directions. A direction with n = 0 is undefined and must be reported.

**One uncertainty protocol.** Use `tools/experiment_tools/statistics`'s frozen scheme: 2,000 draws,
seed 20261115, 95% percentile intervals. Resample source probe ids, keeping all their directions,
before/after states and mirrored D copies together. Independently resample direction columns only
when there are at least five directions; otherwise retain all directions and label the interval
conditional on those directions. A/B groups are measured point ids. For Case C, keep the same probe
and direction draws across heights. Use identical draws for candidates and both baselines. Extend
the helper for ΔK/ranking/macro metrics without changing its resampling scheme.

Fewer than ten independent probe groups, >10% undefined bootstrap draws, a missing required metric,
or a failed/unconverged run makes that gate inconclusive. Freeze measurement-valid probe masks before
prediction; a candidate cannot improve a score by dropping difficult probes. Report counts and
missingness. No multiple-comparison search is allowed: every required gate must pass.

**How each kind of requirement is judged.**

- **Relative improvement:** the point estimate must meet the stated percentage, and the paired 95 %
  interval must exclude zero improvement.
- **Non-inferiority: two parts, both required.**
  1. **Point:** the point estimate must lie inside the stated margin.
  2. **Interval:** the paired 95 % interval must not extend past the calibrated interval margin, which
     is the larger of the stated margin and the measured noise half-width.
     - **The noise half-width** is half the width of the paired 95 % interval of B1 − B0 on the same
       dataset, metric and observable, under this protocol. It is rounded up to 0.01; for the MAE
       ratio it is applied to the ratio.
     - **When it is fixed:** M-setup computes it for every gated dataset and freezes it in the
       acceptance manifest, before any P2 score.
     - **Why:** the stated margins (0.02 in R and q) are smaller than the sampling noise. Measured on
       Case E at 2 m (2,000 draws, seed 20261115), the B1 − B0 half-widths are about 0.055–0.07 in R,
       0.075–0.095 in q, 0.09–0.16 in the MAE ratio and 0.04–0.07 in slope error. With the whole
       interval held inside 0.02, even two equally scoring models fail. Example: in E-after, B1 − B0
       in q is +0.002 with interval [−0.095, +0.091].
- **Absolute threshold:** the corresponding 95 % confidence bound must meet the threshold. M-setup
  records B0's and B1's point values and bounds for every absolute threshold, so the bar is known in
  advance.
- **Common rules:** equality at an inclusive threshold passes; undefined metrics never pass.
  Inconclusive gates block promotion, not numerical investigation.

**Accuracy gates (all mandatory at their named stage).** Within a case/state, speed statistics pool
valid probes and directions unless a row explicitly says per-direction or macro-average.

| ID | Stage and dataset | Comparator | Pass rule |
| --- | --- | --- | --- |
| G1 | M3 E screen; M6 all E directions | B0 and B1 separately, under both K and K_T | ΔK MAE falls ≥ 20%; relative-improvement uncertainty rule above |
| G2 | M3/M6 E, mean-vector K | Measurements | abs(mean ΔK bias) ≤ 0.05; balanced sign accuracy ≥ 0.82; strongest-speed-up recall ≥ 0.70; abs(FB) ≤ 0.20 in E-before; median per-direction R ≥ 0.60 in each state |
| G3 | M3/M6 D split fibre at measured directions | Measurements | R ≥ 0.55; median vector angle error ≤ 25° |
| G4 | M3/M6 E-before and E-after separately | Measurements, mean-vector K | abs(R(log fetch, prediction error)) ≤ 0.15, with its 95% interval contained in [−0.15, 0.15]; use the P0 footprint fetch and existing finite/log-fetch convention |
| G5 | M3 D/E; M6 each case/state, including each C height and A/B overall | B0 and B1 separately, under both K and K_T | Non-inferiority with stated margins MAE ≤ 1.05× baseline; R difference ≥ −0.02; q difference ≥ −0.02; slope-error increase ≤ 0.10, judged by the two-part rule above (point inside the stated margin; interval inside the calibrated margin) |
| G6 | M3/M6 E states separately, thermistors | B1-product | Same non-inferiority rule and margins as G5, comparing candidate K_T with B1 scalar_speed (both scalar speeds). B1's tower zone was chosen on Cases D and E, so this comparator favours B1 |
| G7 | M6 Case C, equal-weight macro-average over its three heights | B0 and B1 separately, under both K and K_T | q improvement has a paired 95% lower bound > 0; G5 additionally protects every height |
| G8 | M6 H09 | External RANS mean-vector predictions | Tower ΔK MAE falls ≥ 20% macro-averaged versus each baseline; no family's MAE increases; strongest-speed-up recall rises ≥ 0.10 in every family, under the same uncertainty rules |
| G9 | Default change only | Independent measurements | Pass M6 and the separately preregistered unseen tall-building campaign (decision 6); H09 numerical-reference agreement alone cannot authorize a default change |
| G10 | Enhanced mode only, M3 screen and M6 full E matrix | B0 and B1, and best qualified ≤ 20 s candidate, under both K and K_T | In each E state, speed MAE falls ≥ 15% versus each shipped baseline and ≥ 10% versus the fast comparator; ΔK MAE falls ≥ 20% versus each shipped baseline. All improvements use the paired-interval rule; no gap-closure waiver of this row |
| G11 | M3 optional arm selection, before freeze | A0; additionally undamped AΔ for the reversal variant; under both K and K_T | Equal-state mean E speed MAE falls ≥ 5%, with paired interval excluding zero improvement; G5 margins hold in each E state against the arm comparator. All ordinary accuracy/numerical gates still apply; otherwise keep A0 (or the qualifying undamped AΔ) |

For G10, select the fast comparator before viewing enhanced scores: among candidates that passed the
fast gates, choose the lowest equal-state mean E speed MAE on development data, ties by lower cold
median runtime then manifest id. If none qualifies, use whichever of B0/B1-product has lower E speed
MAE and meets 20 s. If no measured ≤ 20 s comparator exists, enhanced qualification is inconclusive.

A/B have **non-inferiority gates only** (G5), not mandatory significant q improvements. Their regional
scores and wake mechanisms are reported without regional gates. Case C is a previously inspected
validation set reserved from further physical selection; it is not newly unseen evidence. At M3,
A/B mechanism runs are numerical diagnostics and cannot select a closure. G7 is evaluated only after
the candidate is frozen. A failed M6 does not license tuning on A/B/C or H09 and calling them unseen.

**Mechanisms reported before aggregate scores:** empty-domain preservation and momentum budgets
(P2.5); A/B wake recovery and reattachment; literature cube-array mean profiles (RMS over 0 ≤ z/h ≤ 2
and canopy mean); E fetch strata; E and C tower-zone ΔK; D angle trend under K_T and H. Only G1–G11
and the separately named numerical gates decide acceptance; these plots do not add hidden gates.

**Stage outcomes:** M3 requires G1–G6, plus G10 for an enhanced candidate and G11 for an optional
arm. M6 requires G1–G8, plus G10 for enhanced mode; G11's development selection is already frozen.
G9 is required only to change defaults. A failed convergence/topology/conservation test is a numerical
failure regardless of whether the accuracy evaluator labels the unavailable score inconclusive.

**External-reference fallback, limited to G1/G2 tower-change gates.** Failure of one external RANS
setup does not prove that the gates exceed all steady RANS. If M0b misses the G1/G2 ΔK MAE, bias,
sign or strongest-speed-up gates, retain G2's FB/R requirements and all applicable G3–G11 requirements, and allow
only the following preregistered substitute for those four tower-change gates:

- Here MAE means ΔK MAE and recall means strongest-speed-up recall. For each baseline B in
  {B0, B1}, let d_M = MAE_B − MAE_RANS and d_R = recall_RANS − recall_B,
  using the same observable and subset as the gate being replaced: K for G2's metrics, and both K and K_T
  for G1's ΔK MAE. Both denominators must be positive,
  with paired 95% lower bounds > 0. If either is not, fallback is inconclusive, never a pass.
- Define closure_M = (MAE_B − MAE_candidate)/d_M and
  closure_R = (recall_candidate − recall_B)/d_R. For both baselines require point closure ≥ 0.50
  and paired 95% lower bounds ≥ 0.50. Recompute all terms on each shared bootstrap draw; non-positive
  denominators in >10% of draws make the result inconclusive. Include the M0b mesh/iteration envelope:
  the conclusion must hold for every retained reference refinement, otherwise it is inconclusive.
- This is an experimental-reference result, labelled as such, not a claim to have met the original
  absolute tower gates. It never bypasses the independent-data requirement for defaults.
- M3 fallback uses the M3 subset only. To invoke it at M6, obtain M0b-quality external references for
  every required E direction/state at the offered resolutions; no subset gap may qualify the full
  matrix. This is extra external compute and must be recorded in the schedule.

**Evaluator deliverable before M1b:** store these rows in a versioned acceptance manifest in
`research/momentum/`. Include:

- observables, masks, settings, metrics, thresholds and the bootstrap seed;
- the frozen B1 − B0 noise half-widths that set the calibrated non-inferiority margins;
- B0's and B1's values and bounds for every absolute threshold.
Add synthetic tests for paired states, mirrored groups, absent sign classes, undefined correlations,
threshold equality, a zero/negative RANS gap and a comparator with better q but worse R. M3/M6 emit
one pass/fail/inconclusive row per gate and comparator; no manual selection of the best scoring view.

#### P2.12 Phases and gates

Each phase has a gate. Failing a gate stops the line or switches to the declared fallback. There are no
closure sweeps.

**Sequence:**

1. M-setup.
2. M0b, M0c and M1a, in parallel. M0b, the external RANS reference, starts at once: it is the long pole,
   and it is needed before the M3 decision.
3. M1b, the plain-start solver spike: a feasibility screen with extrapolated cost.
4. M0a.
5. M1c-hook, then M1c with arm A0.
6. M2.
7. M3.
8. M4, M5 and M6.

M1c-native (the exact face export) is needed only for arm AΔ. Do it only after A0 has passed M1c, and
only if AΔ is to be tried under G11.

M0d is done by this revision (below).

**Where code goes.**

- **Python phases** (M-setup, M1a, M1b, M0a, M1c, M2, M3): `research/momentum/`, with outputs in its
  ignored `output/`.
- **M1b's compiled kernel and M4's C++:** a separate research extension, for example
  `research/momentum/native/`. `src/qes_core` stays untouched until M5.
- **M1c-hook and M1c-native:** a research build of dtcc-qes, never shipped.
- **M5:** in `src/`.
- **Tests:** in `research/momentum/tests/`, run explicitly. The repository's `testpaths` collects only
  `tests/`.

**M-setup. Make the starting code and acceptance harness run on `main`** (about 1–2 weeks)

Implementation review after P1a (2026-11-17): the preserved `Momentum` still constructs
the old ambient source from a separately differentiated height-only viscosity. Replace that
construction with P2.5's empty-domain discrete residual before running the preservation gate;
the source must not use urban mixing lengths. The preserved README also incorrectly says
`Turbulence()` exports wall-distance length: the adapter must explicitly request
`Turbulence(mixing_length="wall_distance")`. Baseline option caches in
`research/transport_field/out/options/` contain product scalar speed but not QES-Turb K_T or
run fingerprints; they cannot supply the frozen acceptance calibration. Obtain B0/B1 through
the fingerprinted validation runner on the same grid and freeze both the M3 screen and full
M6 populations before any candidate score.

**M-setup progress and unresolved contract, 2026-11-17.** The `momentum` dependency group is
locked (`pyamg` 5.4.1), and `geometry.py` implements the specified strict adapter. The ambient
source now comes from a separate empty-grid discrete residual with identical boundary masks,
ground roughness, stretching and first-order pilot advection. It is frozen before urban stepping;
changing urban mask/length does not change the source. The initial restored numerical/adapter suite
passed (17 tests): weighted adjoints including prescribed-boundary terms, masked/stretched
projection, discrete source cancellation, 100-step empty preservation, perturbed residual decay,
empty-domain speed scaling, case factories, roughness and exported interior lengths. These initial
synthetic checks alone did not establish the whole M-setup gate or urban C5; subsequent adapter-backed
checks are recorded below.

The first real `empty-check` run fails the required `length(result)` adapter: all 8,192 cells are
fluid, but 2,116 lengths are NaN (the four lateral strips and the highest physical layer).
This is deliberate public support behaviour, not a stale extension: `src/qes_core/dtcc/turbulence.cpp`
initialises the export to NaN and fills only `turb.icellfluid`; `TURBGeneralData.cpp` excludes that
shell from `icellfluid`. Interior ground and wall samples agree with κ times the distance.
`LocalMixingSerial.cpp` computes lateral geometry lengths but also leaves the top layer unseeded,
so merely exposing its existing array is insufficient.

**Decision adopted 2026-11-17:** use a separate research-only native build for the full-domain
wall-distance length. `research/momentum/native/full_domain_mixing.patch` extends
`LocalMixingSerial`'s seed, face-distance search and height transition to the lateral shell and
highest physical layer. It exports those fluid cells through the existing turbulence length field,
while leaving QES-Turb's stress-computed and stress-valid supports unchanged. The build script copies
sources into `/private/tmp` before patching; shipping `src/` and the installed extension are untouched.
This amends the earlier no-native-prerequisite claim for M-setup/M1b. The strict non-finite check
stays; zero-filling, cropping physical fluid or borrowing interior lengths is still forbidden.

**Export verification:** `research/momentum/evidence/full_domain_mixing_v1.json` compares the installed
module and the isolated research module on empty, edge-wall, stretched and dense-canopy grids, using
the same one-sweep condition to expose the fields. Across all four, every active fluid length is finite
and nonnegative, every previously computed interior length is exactly equal, and velocity, TKE,
computed/stress-valid flags are exactly equal. The empty shell matches κz; a lateral cell 3 m from a
building wall gives ℓ = 1.2 m. On the 200×200×30 dense canopy, 63,084 formerly missing fluid lengths
are present and 1,118,916 interior lengths match exactly. The installed module SHA-256 remains
`0684cb8f1f7bd4b5f61ab08091e1ca4f1f41997566c430625e5ba3f0d8a4cd52`.
`full_domain_mixing_timing_v1.json` records seven sequential dense-canopy native preparations at four
OpenMP threads: median 0.1766 s installed, 0.1710 s research. The 5.6 ms difference is smaller than
the scope needed for a qualified performance claim; the useful conclusion is that no preparation
regression was observed in this indicative comparison. It excludes Python city preparation, solve and
output transfer and does not satisfy P2.9's cold/warm integrated timing gate. The one-sweep urban
fields are unconverged, so this comparison proves export parity, not wind-prediction accuracy.

**Independent acceptance work.** The prospective G1–G11 rules
are in `research/momentum/acceptance_rules_v1.json`; the evaluator, grouped-bootstrap extensions
and synthetic tests are implemented there. The 49 momentum tests currently pass. The evaluator
emits both K and K_T views, protects measurement-valid populations, keeps paired states/mirrors/C
heights together, rejects unproven RANS gaps, applies every retained reference refinement and keeps
default-change evidence separate. `prepare_baselines.py` reuses fingerprint-current B0 runs and
generates B1 on both grids; `calibrate_acceptance.py` freezes masks, noise and absolute bounds in
a versioned, non-overwritable manifest before candidate scores.

The public-start adapter is also verified on masked uniform/stretched grids at cardinal and oblique
wind angles: both starts preserve prescribed fluxes and satisfy relative divergence ≤ 1e-10.
`qes_start(grid, result)` replays `result.metadata["profile"]["requested"]` when no explicit profile
is supplied, and rejects a grid whose fluid mask differs from the result. These checks need no
mixing-length completion and do not claim recovery of native QES face fluxes.

The source also accepts a separate `empty_length` field, frozen independently of urban length.
This preserves the export's numerical precision: using float32-represented lengths with the
analytic float64 source left a measured residual of 3.7e-9, above the 1e-12 cancellation gate.
Supplying the matching empty length passes that gate; changing urban lengths leaves the source
bitwise unchanged. The adapter-backed run now passes a separately exported matching empty length;
the analytic κz default remains for synthetic checks.

**Adapter-backed M-setup mechanism checks, 2026-11-17.** `research/momentum/run_m_setup_mechanisms.py`
loads the isolated research extension, calls the strict `geometry.length()` for urban and identical-grid
empty results, and passes the exported empty array into `Momentum(empty_length=…)`. Its one-sweep native
runs expose geometry only; the momentum pilot starts from the projected ambient profile.

- `evidence/m_setup_empty_native_v1.json`: on the 20×20×20 blocked-case grid, the separate empty
  export equals κz at stored float32 precision, the urban and empty models assemble exactly the same
  frozen source, and the real-export empty field has zero relative residual and zero change after
  100 steps (limits 1e-12 and 1e-6 U_ref respectively).
- `evidence/m_setup_urban_c5_v1.json`: 50 steps at each U_ref = 2 and 10 m/s on the blocked case give
  maximum receptor ΔK = 7.26e-7 across eight valid receptors, below the 1e-4 C5 bound. Mass checks
  pass. These fixed-step states have maximum relative momentum residual ≈ 0.024; P2.9 still requires
  the final converged-field C5 gate under its non-dimensional stopping rule.
- `evidence/m_setup_dense_smoke_v1.json`: `dense-canopy-0` completes 50 steps from the plain start,
  with median 2.187 s/step, p95 2.251 s/step, pressure setup 1.624 s and peak RSS 2.404 GB. Final
  mass checks pass. Maximum relative momentum residual falls from 0.988 to 0.0351 but remains above
  the steady gate; a 50-step smoke is not a convergence or accuracy result.

The mechanism requirement snapshot is `evidence/m_setup_audit_v2.json`; 49 momentum tests passed.
No candidate field was scored against measurements.

**Calibration audit completed, 2026-11-17.** `acceptance_manifest_v1.json` is assembled and frozen,
SHA-256 `e9f098cb3347fd2107d87523f0f7e255c704a6431ac6b19d6fb257dbfc1e009c`. Its evaluator/source
hashes and all 184 baseline-record hashes were verified against the current files. Both B0 and B1
have 46 records at each resolution. All 184 historical fixed-work records report `converged=False`.
The manifest is therefore **frozen-inconclusive**, not a completed M-setup gate. It records 88
dataset/observable input-issue entries across the two stages and grids; these are not 88 distinct
failed solver processes. No baseline worker failed.

| Grid / stage | Numeric noise half-widths | Unavailable half-widths |
| --- | --- | --- |
| 2 m / M3 | 20 | 8 |
| 2 m / M6 | 48 | 12 |
| 1 m / M3 | 16 | 12 |
| 1 m / M6 | 36 | 24 |

The 56 unavailable entries arise from missing K_T on the frozen observation populations. At 1 m
the full-matrix missing K_T counts are B0: C heights 1/7/1, D thermistors 2, E before 5, E after 8;
B1: D thermistors 2, E after 1. The paired D instrument-floor interval is 0.06668 [0.05042, 0.08342],
conditional on 0°. E's fixed 31 m tower-zone mask retains the same nine probe IDs as the prototype;
C's tower-zone mask retains its 76 probe IDs. These zone ID lists and the full observation masks
are separate entries in the manifest.

`research/momentum/evidence/m_setup_audit_v1.json` preserves the pre-mechanism snapshot; v2 records
the mechanism checks, v3 adds the baseline audit, and v4 adds the three-case research pilot.
The acceptance input gate remains
inconclusive. The v1 manifest, observation masks and all 184 baseline records are unchanged.

**Baseline stopping and K_T audit, 2026-11-17.** `research/momentum/audit_baselines.py` inventories
the frozen records and performs isolated diagnostic reruns through the installed native module.
It writes new evidence files exclusively. `evidence/baseline_audit_v1.json` links the inventory and
the D45, E-SSE and C1H reruns. No baseline preparation or calibration was rerun.

All 184 records use float32 and the absolute multiplier-change tolerance 1.2e-7. All stop at their
iteration cap: 2,000 for the 92 records at 2 m, 6,000 for the 92 at 1 m. Their final multiplier
changes are 381–3,942 times the requested tolerance (median 699). The historical `fixed_work()`
campaign helper changes the budget, but retains `stop="multiplier_change"`; it does not select
the native `fixed` stop rule. `acceptance_data.extract_prediction()` correctly copies the recorded
false convergence flags. Thus the historical budgeted protocol does not meet M-setup's convergence
qualification; this is not an evaluator alignment or missing-worker error.

Three B0 targets reproduce stored receptor K exactly. At unchanged physical settings and tolerance,
four times the float32 work still does not converge, whereas float64 converges in all three:

| Target | Original float32 cap | Four-times-work float32 result | Float64 iterations to converge | Maximum receptor ΔK from frozen baseline |
| --- | --- | --- | --- | --- |
| D, 45°, 2 m | 2,000 | Unconverged at 8,000 | 3,616 | 1.17e-5 |
| E-before, SSE, 2 m | 2,000 | Unconverged at 8,000 | 1,946 | 2.64e-6 |
| C-1H, 0°, 1 m | 6,000 | Unconverged at 24,000 | 12,943 | 4.98e-5 |

The results demonstrate a float32 floor in these examples; D and C also need more iterations than
their original caps even in float64. Small ΔK establishes numerical stability of these probe values,
not improved agreement with measurements. The same one, one and seven missing K_T observations
remain after convergence, separating the coverage failure from the stopping problem. All 184 records
were inventoried, but only these three B0 cases were rerun; full-matrix precision/work qualification
remains open. Float64 is the mean-wind solver precision; exported turbulence tensors remain float32.
The top-band divergence also persists (about 0.118, 0.0135 and 0.00286 s⁻¹ respectively), so satisfying
this multiplier rule alone does not qualify every boundary mass diagnostic. Recorded reproduction
time includes a second solve for tracing and is not a comparable performance measurement.

The coverage inventory finds 33 missing K_T observation values on the frozen populations. These
cause 56 unavailable calibration entries because stages and metrics reuse observations. Every one
has geometric support, computed turbulence and finite mean-wind K, but an invalid source covariance.
Only seven also have an invalid interpolated tensor; the other 26 fail the required contributor rule.
At 2 m the six failures are B0: D 45° probe 75; E-before SSE probe 40 and NNW probe 66; E-after ENE
probe 59, WSW probe 50 and NNW probe 66. B1 has complete coverage at 2 m. The 27 failures at 1 m
are distributed as listed above. These are computed interior stress failures, independent of the
research wall-distance shell export; the acceptance baselines use height-based QES-Turb.

Read-only native traces expose the tensor before anisotropy, after anisotropy and after the final
magnitude bound, with exact full-stress parity against the untraced baseline. In D45's failed cell,
the uncapped constitutive reconstruction has minimum eigenvalue +16.92, but the actual pre-anisotropy
tensor has −7.56 after k is capped from 45.32 to 8.60 while ν_t is unchanged. Its final minimum
eigenvalue is −0.770. E-before SSE's failed contributor has the same sequence: +7.91 uncapped,
−2.52 pre-anisotropy, −0.194 final. The source code explains this: `getTurbulentViscosity()` caps
k independently of ν_t; `stressTensor()` then assembles (2/3)k I − 2ν_t S. Anisotropy does not repair
these tensors, and `boundTurbFields()` scales their magnitude without changing eigenvalue signs.
These negatives exceed the float32 covariance tolerance by orders of magnitude. A finite tensor
trace or valid interpolation cannot establish physical covariance support.

The C-1H trace adds seven invalid source cells with the same cap sequence, with final minimum
eigenvalues from −0.1055 to −0.00202. Across the three cases, 61 contributing cells were traced and
all nine invalid cells have this mechanism. Construction paths for the other 24 missing observations
were not individually traced, so this does not prove one universal cause for every missing value.
The focused read-only tracing and acceptance tests pass (39 tests); Ruff and `git diff --check` pass.
The audit also rechecks all 184 record hashes, eight evaluator/source hashes, seven measurement-source
hashes, the baseline fingerprint and the installed native identity. The frozen manifest hash remains
`e9f098cb3347fd2107d87523f0f7e255c704a6431ac6b19d6fb257dbfc1e009c`.

The audit stopped before a repair or v2 calibration. The subsequent authorized research pilot below
tests a numerical qualification protocol and consistent turbulence covariance limiting.
Any changed turbulence postprocessor must be requalified for both baselines and later candidates;
the diagnostic uncapped reconstruction is not an adopted replacement. A new manifest can follow
only after valid inputs are established, with v1 and its masks preserved. No mask, stress-validity
rule or convergence gate has been relaxed, and M0/M1 has not started.

**Research float64 stopping and covariance-cap pilot, 2026-11-17.** The scope remains the same
three B0 cases, the frozen v1 observation populations and the installed height-based QES-Turb
settings. `research/momentum/covariance_pilot_protocol_v1.json` records the checks before the runs.
`run_covariance_pilot.py` compares the installed module with a new isolated native build, separate
from the full-domain mixing-length build. Shipping sources, the installed extension, original run
records and the v1 manifest are preserved. This pilot does not create or score a new calibration.

The candidate stopping protocol uses float64, multiplier-change tolerance 1.2e-7, relaxation 1.78
and budgets eight times the historical caps (16,000 at 2 m; 48,000 at 1 m). A 100-times tighter
1.2e-9 solve provides an independent longer reference. Both must converge before their caps;
the maximum normalized full-field velocity difference and receptor K/K_T differences must each
be ≤ 1e-4, with unchanged required K_T support between tolerances. This is a three-case stopping
stability check, distinct from P2's momentum, boundary-mass and full-matrix qualifications.

`native/consistent_covariance_cap.patch` scales both k and ν_t by
alpha = min(1, k_bound/k_raw), so that the constitutive covariance is alpha times its uncapped
value, up to roundoff. It retains the original anisotropy, final spectral magnitude bound and
stress validity criterion. After limiting, k = (ν_t/(cPope ℓ))² no longer holds: the operation is a
covariance limiter, not a replacement mixing-length closure. It preserves a positive-semidefinite
raw tensor; it cannot repair an already indefinite one. The read-only trace separately retains
pre-cap viscosity to keep the uncapped reconstruction scientifically meaningful.

The pilot requires exact field hashes for mean velocity, flags, computed support, mixing length,
internal k and CoEps between builds at each tolerance; identical uncapped-cell stress; no validity
regressions; all required target K_T values finite; and the existing spectral bound. It records
global computed-cell validity and independently checks eigenvalue bounds. Diagnostic traces cover
the 61 contributors from the previous failure audit. No observations are removed or resampled to
improve turbulence validity.

`native/verify_covariance.py` independently checks the cap on the existing three-building fixture
with uniform and stretched grids: exact traced/untraced fields, raw-gradient reconstruction,
uniform constitutive scaling, positive-semidefinite bounded stress, calm wind and speed scaling
from 2 to 10 m/s all pass. Its 64-sweep fields expose the turbulence mechanisms; they are not
converged wind-accuracy evidence. The unchanged installed module passes 130 tracing, turbulence
and momentum tests. The exploratory research-module regression run has 69 passes and 10 failures:
eight shipping physics fixtures reject the deliberately different native identity, and two tests
require invalid tensors that the new cap removes. Two original trace cases assuming unbounded
ν_t were deselected; the independent mechanism check exercises their new cap contract instead.
These results are recorded in `evidence/covariance_verification_v1.json`; no shipping tests or
frozen fixtures were changed, and the research model has not passed shipping physics qualification.

At the proposed tolerance, the cap restores all nine missing K_T observations on the same sampled
coordinates and frozen populations. It also removes invalid covariances from all computed cells in
these three runs:

| Case | Required observations | Missing K_T, installed → research | Invalid computed covariances, installed → research | Float64 iterations, 1.2e-7 / 1.2e-9 reference |
| --- | --- | --- | --- | --- |
| D45, 2 m | 66 | 1 → 0 | 50,129 → 0 | 3,616 / 5,088 |
| E-before SSE, 2 m | 80 | 1 → 0 | 16,782 → 0 | 1,946 / 2,671 |
| C-1H, 1 m | 120 | 7 → 0 | 44,323 → 0 | 12,943 / 19,530 |

These are 266 target observation values and 16,914,003 computed cells; uncomputed physical boundary
shell cells are not included in the covariance claim. Mean wind remains the same physical model.
The installed-model stopping comparisons give maximum full-field velocity differences of
1.61e-7 / 2.48e-7 / 5.54e-7 times U_ref for D/E/C, and maximum receptor ΔK of
2.44e-8 / 4.20e-8 / 1.35e-7. These are below the prespecified 1e-4 limits.

Restoring covariance support changes the turbulence prediction. For example, D45 probe 76 was
already valid: K_T rises from 0.473175 to 0.592786 (Δ = 0.119611). The largest E-SSE change on a
previously valid probe is 0.012784. These changes have not been scored against measurements;
neither positive-semidefinite covariance nor restored coverage proves improved accuracy.

**Pilot outcome:** `evidence/covariance_pilot_v1/summary.json` reports all three cases passing the
prespecified checks in both builds and at both tolerances. Research stopping changes have the same
maxima as the installed checks above; the largest K_T change against the tighter reference is
1.43e-7. The new cap leaves mean velocity, flags, computed support, lengths, internal k, CoEps and
native solver/mass diagnostics exactly unchanged. Uncapped-cell stress and sampling locations also
match exactly. All 61 diagnostic raw reconstructions match between builds; the maximum error in
uniform constitutive scaling is 1.14e-7 relative, below 7.63e-6. The global spectral radius exceeds
the nominal cap by at most 5.89e-8 relative, within the existing float32 tolerance of 3.81e-6.

All 111,234 previously invalid computed covariances become valid at each tolerance. C-1H's largest
K_T change on a previously valid observation is 0.103689, alongside the D/E changes above.
This supports the covariance mechanism, not adoption as a calibrated accuracy improvement. The
top-band divergences remain approximately 0.118 / 0.0135 / 0.00286 s⁻¹; neither more precise
stopping nor this turbulence-only limiter repairs that existing boundary behavior.

Single standard solve/field-extraction calls, including monitoring and tracing, took
5.92 / 2.32 / 93.83 s for the research D/E/C runs, versus 6.59 / 2.39 / 96.42 s installed. These
exclude preparation and the independent eigenvalue analysis. No cost increase was observed, but
these unrepeated measurements are not a qualified performance comparison.

`evidence/covariance_pilot_review_v1.json` pins the pilot implementation and verification reports;
`evidence/m_setup_audit_v4.json` records that pilot's requirement snapshot. The v1 manifest hash and masks,
all 184 record hashes, eight evaluator/source hashes, seven measurement-source hashes, baseline
fingerprint and installed native identity are verified unchanged. Shipping source hashes also match.
The pilot stopped for review, with M-setup still incomplete and no new calibration. The subsequently
authorized full qualification below retains the research limiter and extends the numerical checks
to B1 and the full direction/grid matrix while assessing boundary mass. A changed postprocessor
requires its own scientific/native identity and requalified physics fixtures for baselines and
candidates before a new calibration can be frozen.

**Full B0/B1 qualification and boundary assessment, 2026-11-17.** The protocol in
`research/momentum/full_qualification_protocol_v1.json` covers all 184 frozen specifications at
2 m and 1 m, with paired float64 stopping tolerances 1.2e-7 and 1.2e-9 and eight times the historical
iteration budget. `run_full_qualification.py` writes separate evidence and verifies the frozen
inputs before and after execution. Every required K/K_T observation, the D split-fibre vectors,
and the available table-based B1 wake products are checked on the original masks. Full-field
normalized velocity differences and required observable differences must be at most 1e-4.

The completed matrix is in `evidence/full_qualification_review_v1.json`: 184 cases, 368 solves,
all converged before their iteration budgets. Every pair passes the applicable stopping,
covariance and observation-support checks. Maximum standard-to-tight differences are 5.92e-7
U_ref over the full velocity field, 1.78e-7 in K, 2.09e-7 in K_T, 1.46e-7 in the available B1
product and 8.94e-8 in normalized split-fibre velocity components.

| Grid | Model | Passing pairs | Restored K_T values | Standard top-band maximum (s⁻¹) |
|---|---|---:|---:|---:|
| 2 m | B0 | 46 | 6 | 0.183069 |
| 2 m | B1 | 46 | 0 | 0.225790 |
| 1 m | B0 | 46 | 24 | 0.269722 |
| 1 m | B1 | 46 | 3 | 0.377256 |

All 33 K_T gaps are restored. Every required observation is finite at both tolerances: 15,352 K_T
values, 17,124 K values, 6,402 applicable B1 products and 132 split-fibre vectors. Requested and
sampled coordinates and sampling methods match the original records exactly; no frozen mask
changes. Geometry, computed support and mixing length match exactly between tolerances.
All 1,318,605,960 computed covariance cell instances at each tolerance are valid, with a positive
independent minimum eigenvalue and maximum spectral-radius/bound ratio 1.0000000594.
Uncomputed boundary cells are outside that claim.

Standard iterations span 1,863–4,794 at 2 m and 6,873–17,237 at 1 m. Tight references need at most
6,431 and 23,804 iterations. Standard solve/extraction medians are 2.56 / 3.38 s for 2 m B0/B1 and
72.46 / 86.85 s for 1 m B0/B1. The paired campaign took 3.39 hours with two four-thread qualification
workers, including independent field checks; observer diagnostics also overlapped some runs.
These unrepeated concurrent timings are not the prescribed cost qualification. The three earlier
pilot cases reproduce recorded field hashes, spectral extrema
and diagnostics exactly at both tolerances (`full_qualification_pilot_repeatability_v1.json`).

The worker conservatively checks a B1 product wherever wake arrays exist. C's measured inflow
table contains no TKE values, so its table-based product is entirely unavailable in both the
frozen and research records. `review_full_qualification.py` preserves those raw flags and applies
the prespecified **wherever available** clause from the source-table availability. It does not
remove any C observations from K/K_T checks or substitute a different inflow model. Every E B1
product remains required. This qualification is not a new accuracy score or calibration.
The raw evidence retains all 18 C B1 support flags (166 raw passes); their unavailable source
observable is explicitly documented in the review, and no replacement inflow model is used.

The separate `native/top_band_observer.patch` adds read-only diagnostics to a copied covariance
research tree. It compares completed-iterate equation residuals with conservative exported-face
fluxes over the entire native top band. The last solved row includes the multiplier in the highest
physical layer (fixed at zero), but `SolverState::face_value` leaves the upper separating w face at
its initial value. Thus the pressure equation includes a flux correction absent from the exported
field. For an open face, its implied correction is
`delta_w = 0.5*m*dz*(lambda_above-lambda_here)`; the missing contribution to exported divergence is
`-delta_w/dz`. The observer retains aperture factors and stretched spacing and evaluates the
counterfactual in arithmetic only. No solver, multiplier or exported face is changed.

| Observer case | Maximum top-band divergence (s⁻¹) | Maximum after subtracting omitted term in arithmetic (s⁻¹) |
|---|---:|---:|
| D45, B0, 2 m, standard stop | 0.117984056 | 4.68e-7 |
| D45, B0, 2 m, tight stop | 0.117983848 | 4.45e-7 |
| E-before-SSE, B0, 2 m | 0.0134890 | 3.47e-7 |
| D0, B1, 2 m | 0.202703 | 2.38e-7 |
| D0, B1, 1 m | 0.377256 | 4.85e-7 |
| E-after-WSW, B1, 2 m | 0.225790 | 3.48e-7 |

Velocity, flags, computed support, mixing length, internal k and CoEps hashes, uncapped stress
and original diagnostics match the qualification build exactly. Uniform and stretched native
covariance mechanism checks also pass on the observer build, including full-stress traced/untraced
parity. D45's maximum top-band equation residual falls from 6.61e-9 to 6.38e-11
under tighter stopping, while its exported divergence persists. This identifies a boundary
projection inconsistency rather than insufficient iterations or a consequence of covariance limiting.
The 1 m B1 D0 case is the full matrix's largest top-band maximum. Its upper-face value remains
initial across all 345,644 assessed band cells; the row-implied omitted flux explains their
divergence with maximum remaining arithmetic difference 4.85e-7 s⁻¹. Across the matrix, tightening
stopping changes the reported band maximum by at most 6.04e-7 s⁻¹, while interior maxima are
at most 1.28e-6 s⁻¹. `evidence/top_band_assessment_v1.json` collects eight observations and the
observer mechanism verification.

A separately labelled D45 sensitivity run adds four 8 m layers, moving the assessed band from
111.61–119.61 m to 143.61–151.61 m. Maximum divergence falls to 0.0281002 s⁻¹ but the mismatch
persists; required receptor K and K_T change by up to 0.003302 and 0.003216. The empty-domain
horizontal log-profile control gives exactly zero equation residual and divergence. It uses
z0=0.03 m because the measured D fit puts the empty-domain turbulence reference below its first
cell; it is not a matched-profile baseline.

The highest physical layer and lateral strips are outside the native solved-cell mass assessment.
The reported band/interior fluxes therefore do not certify complete outer-domain conservation.
Simply applying the omitted upper-face correction would pass its imbalance into the unsolved
highest layer. The next review must settle that layer's status, the pressure boundary condition
and the exported normal flux together before a research boundary repair. Coefficient construction
also matters: the current operator deliberately leaves the unsolved shell coefficients unscaled.
Increasing clearance or excluding the offending band is not sufficient qualification. M-setup
remains incomplete, and the original v1 calibration remains frozen-inconclusive.
`evidence/m_setup_audit_v5.json` records this review point. The original 184 record hashes, eight
evaluator/source hashes, seven measurement-source hashes, manifest/masks, baseline fingerprint
and installed native identity remain unchanged. That step stopped before the subsequently
authorized research boundary pilot below; no shipping adoption, accuracy score or new calibration
was created.

**Research boundary-consistency pilot, 2026-11-17.** The new isolated variant retains the research
covariance cap and float64 stopping. `research/momentum/boundary_pilot_protocol_v1.json` records
its prospective scope and thresholds. It solves the highest physical layer, scales its wall and
Poisson coefficients, and sets the pressure-correction multiplier to zero at the physical top
face at a half-cell distance. The highest upper coefficient and exported vertical correction use
that same distance. RHS, compact tables, sweeps, equation residuals, observations and final faces
agree on the layer bounds. No upper pressure cell is allocated or read. Ground conditions and
the lateral boundary-cell strips retain their previous treatment. Float32 solves and
velocity-estimate stopping are rejected in this pilot.

Four audited cases span B0/B1 and both resolutions, with eight solves at 1.2e-7 and 1.2e-9.
Every solve converges before its budget. All stopping, covariance, frozen-population support and
solved-column boundary checks pass. Full-height face diagnostics retain the previous band as
well as the newly solved highest layer:

| Case / grid / model | Previous band maximum (s⁻¹) | Same band after change (s⁻¹) | Highest layer maximum (s⁻¹) | Standard / tight iterations |
|---|---:|---:|---:|---:|
| D45 / 2 m / B0 | 0.117984 | 4.50e-7 | 4.50e-7 | 3,766 / 5,313 |
| E-after-WSW / 2 m / B1 | 0.225790 | 3.50e-7 | 3.34e-7 | 2,564 / 3,433 |
| D0 / 1 m / B1 | 0.377256 | 4.88e-7 | 4.82e-7 | 15,732 / 21,677 |
| C1H / 1 m / B0 | 0.00285835 | 4.80e-7 | 4.77e-7 | 12,983 / 19,595 |

The table uses standard-tolerance geometric face divergence. The maximum over all solved layers
and both tolerances is 9.54e-7 s⁻¹, below the prospective 1e-5 s⁻¹ limit. The maximum discrepancy
from half the pressure residual is below 9.54e-7 s⁻¹; coefficients and face output remain float32.
Materialized faces exactly match solver observations and the declared physical-top condition.
The full velocity stopping difference is at most 5.21e-7 U_ref; required-observable differences
are at most 1.45e-7, below 1e-4. At each tolerance, 365 K, 332 K_T, 179 applicable B1 products and
33 split-fibre vectors are finite, with zero invalid covariances in 33,754,821 computed cell
instances. Geometry flags, computed support, mixing length, frozen masks and original sampling
locations/methods remain exact.

The pilot does **not** qualify conservation over the entire physical domain. The unsolved lateral
strips have maximum divergence of 1.468 / 1.111 / 5.432 / 0.1424 s⁻¹ in the table's order. Net
outward flux over the actual outer faces is 1,663.82 / 16,925.12 / 26,773.33 / 102.31 m³/s.
Independent geometric cell-flux and boundary-face sums close to summation precision, so these
are actual exported-field imbalances. The changed top allows a normal correction; lateral outer
velocities remain prescribed while their multiplier values are set at boundary-cell centres.
The small solved-column residual therefore does not imply complete-domain conservation.

Read-only controls preserve the prior covariance build's recorded field hashes and diagnostics.
D45 already has 1.46758 s⁻¹ lateral divergence with zero net outer flux: the old band's defect
and strip imbalances can cancel in a global integral. Fine D0/B1 has 5.43159 s⁻¹ before and
5.43171 s⁻¹ after the change; its outer net flux changes from zero to 26,773.33 m³/s.
Neither diagnostic cropping nor silently treating these physical strips as absent is accepted.
Required K / K_T change by up to 0.003253 / 0.003169; the B1 product changes by 0.003389 and
split-vector components by 0.000513. These are sensitivity results, not measured accuracy gains.

Eight manufactured checks pass in release and ASan/UBSan builds: uniform/stretched layers,
red-black/lexicographic SOR, compact/explicit parity, nonzero top inflow, a highest solid cell,
calm flow and horizontal empty flow. LeakSanitizer is unsupported on this platform and is
disabled. An initial ideal-gradient exact-equality assertion was corrected to allow float32
coefficient roundoff without a physics change; the original log is preserved. Covariance,
traced/untraced parity and speed-scaling mechanisms pass on both fixture grids. The unchanged
installed module passes 26 acceptance tests. Research common-postprocessor identity and shipping
physics-fixture qualification remain separate work.

The paired campaign took 541.65 s with two four-thread workers. Standard iteration counts rise
0.3–7.8% versus the prior boundary; timings include full-height observations and concurrent work,
so they do not qualify performance. This variant has not undergone the full 184-case matrix.

`research/momentum/evidence/boundary_pilot_review_v1.json` and
`research/momentum/evidence/boundary_pilot_verification_v1.json` record the numerical results,
controls and preservation checks. `evidence/m_setup_audit_v6.json` is the current setup snapshot.
The frozen v1 manifest/masks, 184 original records, measurement/evaluator sources and shipping
sources/module are unchanged. The review must now settle lateral pressure and normal-velocity
conditions and the physical status of boundary-cell strips, followed by a separate research
pilot for complete-domain flux consistency. That step stopped before the separately authorized
lateral pilot below, with no new calibration, accuracy score or shipping adoption.

**Research lateral pressure/normal-velocity pilot, 2026-11-17.** The new isolated variant solves
every physical fluid cell, including boundary strips, corners and the highest layer. It places
zero pressure-correction multiplier at all four physical lateral faces, at half-cell distance,
and retains the same physical-top condition. Coefficients, RHS, pressure rows, exported normal
velocities and global monitoring use that same boundary. Ground and solid faces remain closed.
The physical domain and frozen observation population are unchanged. Initially inflowing faces
may change normal velocity; no independent fixed-inflow condition is imposed.

`research/momentum/lateral_pilot_protocol_v1.json` was recorded before the runs. All four audited
cases pass at both 1.2e-7 and 1.2e-9 float64 stopping tolerances. At each tolerance, independent
flag counts and global diagnostics account for all 34,709,365 physical fluid cell instances,
including 347,328 strip cells and 912 corner-column cells. Standard-tolerance comparisons against
the top-only pilot are:

| Case / grid / model | Previous strip maximum (s⁻¹) | New strip maximum (s⁻¹) | Previous outer net flux (m³/s) | New outer net flux (m³/s) |
|---|---:|---:|---:|---:|
| D45 / 2 m / B0 | 1.46831 | 4.54e-7 | 1,663.82 | −0.04119 |
| E-after-WSW / 2 m / B1 | 1.11063 | 3.13e-7 | 16,925.12 | −0.02463 |
| D0 / 1 m / B1 | 5.43171 | 4.87e-7 | 26,773.33 | −0.17106 |
| C1H / 1 m / B0 | 0.14236 | 4.76e-7 | 102.31 | −0.10979 |

The maximum full-domain divergence over both tolerances is 1.014e-6 s⁻¹, below the prospective
1e-5 limit. Maximum relative net outer flux is 2.10e-7, below 1e-6, using the sum of pointwise
absolute exterior flux as denominator. At the tight stop, the largest absolute net flux is
0.001993 m³/s and relative imbalance 2.45e-9. Cell-flux and exterior-face sums agree within
4.91e-10 m³/s. Materialized faces exactly match the pressure condition and solver observations;
ground flux remains zero. The maximum geometric-divergence/half-residual discrepancy is
9.84e-7 s⁻¹ with float32 coefficients and exported faces. These numerical pilot checks do not
replace the frozen acceptance gates or qualify the physical boundary choice.

Stopping differences are at most 5.55e-7 U_ref over the velocity field and 1.72e-7 in required
observables. All 365 K, 332 K_T, 179 B1 products and 33 split vectors are finite at each tolerance,
with zero invalid covariances in 33,754,821 computed cell instances. Geometry, computed turbulence
support, mixing length, frozen masks and original sampling are exact. Changes from the top-only
variant reach 0.000401 in K, 0.000384 in K_T, 0.000282 in B1 product and 0.0000727 in normalized
split-vector components; no accuracy score is computed.

Physical review remains necessary: normal-velocity corrections reach 4.965 m/s (74.5% of U_ref)
in fine D0/B1. Its west inflow decreases by 3.69%, and 880 east-face locations become local inflow,
covering 805 m², or 1.12% of that face. D45 has 62 sign changes on initially non-tangential lateral
sides. Raw flips on C/D0's initially tangential sides include floating-point near-zero normal
speeds and are retained with an explicit reporting label, not interpreted as ordinary flow
reversal. A side with maximum initial normal speed <=1e-6 U_ref is labelled near-tangential;
this changes no fields, observation masks or qualification thresholds.

Eight manufactured cases pass in release and ASan/UBSan builds, covering every boundary location,
solids touching boundaries, both SOR orders, uniform/stretched grids, independent pressure/flux
recovery and compact/explicit parity. Covariance, trace parity and speed scaling pass on both
fixture grids. A separate covariance harness avoids the original fixture's unqualified
velocity-estimate diagnostics: multiplier-change at 1e-12 is capped at 64 and both nonzero speeds
are verified to use all 64 sweeps. Original fixtures are preserved. All three mode guards and
26 acceptance tests on the unchanged installed module pass. LeakSanitizer is unavailable and
disabled; sanitizer scope is the manufactured cases.

All four cases retain compact storage using nine lateral locations and uint16 cell masks,
requiring 4.16–39.04 MB of coefficient storage. Standard/tight iterations are 3,771/5,319,
2,566/3,435, 15,738/21,687 and 13,024/19,665 in table order; standard counts rise 0.04–0.32%.
The paired campaign takes 565.03 s with two four-thread workers. Timings include full-domain
observations and concurrent work and do not qualify performance.

`research/momentum/evidence/lateral_pilot_review_v1.json` and
`research/momentum/evidence/lateral_pilot_verification_v1.json` record this step;
`evidence/m_setup_audit_v7.json` is the current setup snapshot. All 577 pinned prior files,
184 original records, the frozen v1 manifest/masks, measurement/evaluator sources and shipping
module are unchanged. Review the open-boundary inflow changes and re-entry, deciding whether
inflow/outflow and domain-clearance sensitivity checks are needed before the full 184-case
qualification. Common-postprocessor/physics identity also remains unqualified. Stop here before
any new calibration, accuracy score or shipping adoption; M-setup remains incomplete.

- **Dependency.** Add a dependency group `momentum = ["pyamg"]` to `pyproject.toml` and run `uv lock`. If
  M1b chooses numba, add it then.
- **Adapter.** `research/momentum/geometry.py` builds the E5a inputs from a dtcc-qes run; its strict
  full-grid length path now requires the isolated research build until native integration:
  - `run_inputs(args)`: `wind.run` with `turbulence=wind.Turbulence(mixing_length="wall_distance")`;
  - `grid(result)`: `mac_pressure.Grid(~isin(result.cell_flags, (0, 2)), result.resolution,
    result.resolution, result.z_faces)`;
  - `length(result)`: use `result.turbulence.mixing_length` directly (κ is already included); solid
    cells become 0, non-finite active fluid cells fail the adapter;
  - `ground_z0(profile)`: decision 5 (P2.5);
  - `plain_start(grid, profile)`: `grid.ambient(profile.evaluate)`, enforced and projected by
    `Pressure`;
  - `qes_start(grid, result)`: cell-centre velocities averaged to faces, then projected.

  The QES start is approximate on `main`. E5a used the exact native faces; the difference matters only
  for M1b's start comparison and is reported as such.
- **Tests,** replacing the 19 that were lost:
  - the projection's divergence is at most 1e-10 relative;
  - the weighted gradient/divergence adjoint identity of P2.7 holds on masked and stretched grids;
  - exported ℓ agrees with κ times wall distance near ground and a vertical wall, with no extra κ;
  - an empty domain with the ambient source keeps the profile: maximum change at most 1e-6 U_ref after
    100 steps;
  - K is unchanged between U_ref = 2 and 10 m/s (C5);
  - `Momentum.residual` falls on `empty-check`;
  - `cases.py` builds all four named cases.
- **Smoke run:** 50 steps of `dense-canopy-0` from the plain start, recording seconds per step.
- **Done when:**
  - the tests pass;
  - the smoke run completes, and its time per step is recorded here;
  - P2.11's acceptance manifest, evaluator and synthetic tests exist;
  - the frozen B1 − B0 noise half-widths and the B0/B1 baseline bounds are in the manifest.

**M0. Yardsticks**

- **M0a: an in-house full-grid reference** (after M1b, with its winning solver).
  - No budget limit. Mechanisms:
    - `dense-canopy-0`;
    - Case A;
    - `wall-0`;
    - `tower60-0`, if it fits the cell cap;
    - the small-block canopies of M2;
    - one mechanism at 1 m, for the three-layer exception (P2.4);
    - the 28 translation-test references at 1 m or finer (P2.4).
  - **Gate (C3):** converged by the P2.6 criterion, with the QES start and the plain start within
    0.01 U_ref of each other at the receptors.
  - It also calibrates the stopping rule (P2.6). This is the numerical truth for the coarse
    approximation.
  - **Cost (estimate):** at E5a's 2.3–2.6 s per step on 1.25 M cells in NumPy, 3,000 steps take about
    2 h per history; less with M1b's solver.
- **M0b: an external RANS reference** (starts now; the long pole).
  - OpenFOAM or IBOFlow (from FCC, a DTCC partner), run through the same harness and probes.
  - It covers the 11 M3 runs and Case A at 0°. Save volume velocity fields, not just probe values,
    so the common QES-Turb observation proxy can be evaluated. Verify the reference-to-QES mapping
    on an analytic shear profile before scoring; report its contribution to the uncertainty envelope.
  - E-after SW is additionally run on the QES-sized domain, paired with its guideline-domain run
    to separate domain error from closure error.
  - **Setup requirements** (`QES_PHYSICS_MODEL_EXPERIMENTS.md` §3.2):
    - a validated steady RANS with an inflow consistent with the tunnel's;
    - guideline-domain runs are the physical reference; the extra E-after SW run uses QES-sized
      boundaries for a paired domain-error comparison, not as the authoritative reference;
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
- **Gate:** every split coarse cell must be representable by component-wise unknowns (P2.4); a case
  with a split cell that is not is rejected at 4 m. There is no volume-percentage waiver either way.
  Report each case's split-cell count and volume. On 2026-11-17 Case E had 255 split cells at
  2 m → 4 m.
- **If Case E is excluded:** the fast coarse line stops. Only the full-grid enhanced mode continues
  (M1b → M0a → M3 with the full grid).

**M1b. Plain-start solver spike and kernel benchmark** (a feasibility screen, not proof; it runs on the
full fine grid, not the coarse grid)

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
- **Screen:** projected coarse stage = (steps from a plain start, scaled to Case E by cells across the
  domain) × measured seconds per step.
  - Target: ≤ 3 s.
  - Limit: ≤ 8 s as a screening allocation within the 20 s total.
  - This is an extrapolation from binary masks, not measured coarse feasibility. Record excluded
    costs: FAVOR, merging, second-order corrections, padding, hierarchy setup/rebuilds and transfer.
    M1c measures their effects and M4 alone establishes the integrated native budget.
- **If it misses:** there is no fast momentum mode. The line continues only as the enhanced mode (P2.9)
  or stops; if it stops, P3 is considered.

**M1c-hook. QES-Turb on a supplied velocity field** (research build only; before M1c)

- **Add** a research-build entry point that runs QES-Turb, with a given `Turbulence` setting, on a
  supplied cell-centre velocity field over a prepared geometry. It returns the same turbulence fields as
  `WindResult.turbulence`.
- **No shipping:** build it in a research build that never ships, so `main`'s policy identity is
  unchanged.
- **Parity test:** feed back the velocity of an ordinary `wind.run` result. The returned k and stress
  must match that run's turbulence bitwise in both precisions. Test it on `empty-check`,
  `dense-canopy-0` and one AIJ case.
- **Done when:** the parity test passes and K_T can be computed for M0a, M0b and the Python candidate.

**M1c-native. Exact face fluxes** (research build only; for arm AΔ only)

- **When:** only after A0 has passed M1c, and only if AΔ is to be tried under G11.
- **What:** expose QES's face velocities and stencil coefficients after the solve, as the reference
  patch's `_solve_experiment(export_projection=True)` and `_geometry_experiment()` did.
- **Where:** build it in a research build that never ships (no policy identity change on `main`).
- **Done when:** restricting the exported fluxes gives a coarse divergence equal to the fine residual
  to round-off in the interior coarse cells.

**M1c. A coarse prototype in Python** (in `research/momentum/`, no native change on `main`)

- **Build:**
  - the FAVOR restriction of QES's discrete fluxes;
  - per-axis subgrid drag and small-cell merging;
  - the chosen solver, with second-order advection;
  - prolongation;
  - the fixed-flux re-projection.
- **Arms:** implement and verify A0 first, then AΔ (P2.8), which needs M1c-native.
- **Topology:** component-wise unknowns for split coarse cells (P2.4), with the connectivity tests
  listed there.
- **Unit tests:**
  - (AΔ, with M1c-native) restriction is exact: the coarse divergence of R(u_diag) matches the fine
    residual to round-off in the interior coarse cells;
  - the prolongation preserves the flux identity;
  - FAVOR operators:
    - the weighted adjoint identity in P2.7, including stretched and merged cells;
    - a uniform stream parallel to a plate gets zero subgrid **form** drag (wall shear may remain);
    - a manufactured solution with fractional cells;
    - with 0/1 fractions, the new operators reproduce E5a bitwise;
  - a fully resolved building receives zero subgrid drag (T2);
  - the empty-domain discrete RHS cancels to 1e-12 relative in float64 and preserves the profile
    within 1e-6 U_ref over 100 steps; a separately supplied zero Δ passes the bitwise no-op test;
  - K is invariant to U_ref;
  - a no-op test: supplied Δ = 0 returns u_diag bitwise, with zero re-projection sweeps;
  - every linear solve's true residual is checked (T6).
- **Mechanism tests, against M0a:**
  - the three top treatments (P2.4), on `tower60-0` and Case E-after SW;
  - the 0, 1, 2, 3 m origin-shift and translation-force matrix in P2.4;
  - upwind against second-order advection, reporting ν_num / ν_t in canopy cells;
  - restricted ν_t from M0a against coarse ν_t in canopy cells;
  - the 4 m re-verification of T5: the coarse field against R(M0a) at the receptors.
- **Gates:**
  - final coarse accuracy target: receptor vector RMS difference from M0a is at most 25% of B0's
    difference from M0a, or at most 0.02 U_ref. Record this before M2 at C_d = 2.0; for cases with
    unresolved walls it is an M2 exit gate, not a prerequisite that prevents the declared drag fit.
    Wholly resolved mechanisms must pass it in M1c;
  - the origin shift changes receptor K by at most 0.02 at p95;
  - measured coarse iteration work stays within M1b's screened allocation, with all added costs
    recorded; integrated native timing remains M4's gate;
  - the P2.7 vector transfer-error and prescribed-flux gates for the relevant arm;
  - the P2.4 topology and translation-force gates, and P2.5 momentum-budget gate;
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
- **Fit:** one C_d in [0, 4]. Minimise the equal-case mean of
  J_case = 0.5 (receptor vector RMS/U_ref)^2 + 0.5 (fluid-volume-weighted plane vector RMS/U_ref)^2,
  measured against R(M0a). Sample 41 equally spaced C_d values, then bounded scalar minimisation
  between the neighbours of the best sample, tolerance 1e-3. Ties within 1e-6 in J choose smaller C_d.
  Use a common declared receptor set, fine reference and numerical tolerances for every fit.
- **Identifiability:** report the complete scalar scan. Define near-minimal coefficients by
  J ≤ J_min + max(0.01 J_min, 1e-6). If this set spans more than 1.0 in C_d, label the fit weakly
  identified; use the smallest minimiser under the tie rule and report predictions at both endpoints.
  All coarse-accuracy gates must hold at both endpoints, otherwise the fit is inconclusive.
- **Freeze** the value afterwards.
- **Gate:** one C_d serves all cases within the M1c tolerance.
- **If no single value passes:** the only fallback is
  C_d = clip(c0 + c1 λ_f + c2 f_unresolved, 0, 4), with c0 ∈ [0,4] and c1,c2 ∈ [−4,4].
  Define λ_f = (A_x,total + A_y,total)/(2 Δx Δy), using half-opposing-face projected areas over the
  whole building column; f_unresolved is the unresolved share of that same total area in the column
  (zero when there is no area). These geometry-only column values apply at every occupied height.
  This is an empirical numerical closure, not a coefficient claimed from a paper.
  Minimise the same J with bounded least squares from the fixed 27 starts
  c0 ∈ {0,2,4}, c1,c2 ∈ {−4,0,4}; choose the lowest objective, ties within 1e-6 by smallest coefficient
  norm then lexicographic order. Use ftol = xtol = gtol = 1e-6 and max_nfev = 200 for every start;
  failed solves are invalid trials, not zero residuals. Record all fits and bound hits. Define the
  near-minimal set by the same objective tolerance; test all resulting fitted parameter vectors on
  the fitting and omitted families. If any fails the accuracy gate, identifiability is inconclusive.
- **Generalisation:** leave out each geometry family in turn (large arrays, small arrays, real tiles),
  refit on the others, and require the M1c receptor-error gate on the omitted family. Repeat the
  translation-force gate after fitting. Only then fit once to the complete training set and freeze.
  If either declared law fails, stop the coarse closure line; do not add features after seeing AIJ.

**M3. AIJ screen** (Python, overnight)

- **Runs:**
  - Case E at SW, SSW, E and WSW in both states, and Case D at three directions: 11 runs (F11). These
    are the four directions whose measured K changes most between the states.
  - Cases A and B at their measured directions; B's inferred V-sign flip applies.
- **Gates:** P2.11 G1–G6 on the declared subset, with both B0 and B1 recomputed. The canonical
  observable, uncertainty protocol and fallback apply without changes. Case A/B regional evidence
  has no gate at M3; their overall non-inferiority gate is applied at M6.
- **Scope:** this four-direction E screen is conditional on directions selected using measured changes;
  it is development evidence, not independent validation. Freeze the candidate before full M6 scoring.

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
  | fails | fails | misses the tower-change gates | Apply only P2.11's defined external-reference fallback. A non-positive or uncertain RANS gap is inconclusive; it cannot pass. Other accuracy gates remain required. |

**M4. Measured native cost** (before integration)

- **Build** the coarse step kernels in C++ with OpenMP, in a separate research extension, so that
  `src/qes_core` is untouched. M1b's kernel is the starting point.
- **Measure** the integrated coarse stage, transfer and re-projection end to end, under the timing
  protocol at 4 threads. Prototype the fixed-flux native projection in the research build before
  timing; M5 exposes the tested entry point in the shipping API. Include final QES-Turb, hierarchy
  construction/rebuilds and all geometry/transfer work, without double-counting diagnostic turbulence.
- **Gate:** 12 s is the target; ≤ 20 s is the hard fast-mode limit under P2.9's cold and warm
  timing protocol. Record a target miss explicitly. Only a total above 20 s invokes enhanced mode.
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
- **External reference:** report per-direction R versus measurements alongside M0b and the plane
  vector RMS difference from M0b relative to B0 and B1. These are diagnostics; G1–G11 are the sole
  accuracy gates. Do not introduce an additional near-RANS gate here.
- **Held-out transfer set, H09:** the `perimeter_neighbourhood`, `slab_estate` and `mixed_downtown`
  benchmark geometries (`tools/urban_wind_cases.py`), each as is and with one added tower on a clear
  site recorded in advance.
  - **Runs:** 0°, 90°, 225° and 270°; 24 RANS runs generated from M0b onward.
  - **Freeze rule:** predictions are frozen before any error is viewed, and the set is consumed for that
    candidate once viewed.
  - **Gate:** G8 in P2.11, against both B0 and B1, on matched mean-vector observables.
- **AIJ qualification:** apply G1–G7 to the full matrix at each resolution separately. Do not pool 1 m
  and 2 m results. A configuration must pass at every resolution it is offered at. G9 alone governs
  default changes; experimental qualification does not change defaults.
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
| Grid-origin sensitivity | M1c origin or force-spread gate fails | Block M2; repair the geometry/operator or use the full-grid fallback. Reporting uncertainty does not waive the gate |
| The domain top distorts the tower flow | M1c: the closed top is more than 0.01 U_ref from the padded one | Open top or coarse-only padding (P2.4), counted in the budget |
| No steady state exists (shedding behind towers) | The residual plateaus and the receptors oscillate | Report the run as unconverged, with the oscillation amplitude. The coarse grid and the limiter's damping make this less likely. |
| A 4 m grid cannot represent Case E's streets | A split coarse cell cannot be given component-wise unknowns (Case E has 255 split cells at 2 m → 4 m) | Component-wise unknowns (P2.4); reject the representation only where they fail, and flag the case. Fallback: full-grid enhanced mode. |
| The re-projection changes the coarse solution | P2.7 vector transfer-error gate fails | Tested divergence-preserving prolongation extension, or full-grid enhanced mode |
| Fine Röckle detail contradicts the coarse flow | Many receptors carry the reversal flag | The damping variant, or A0 (P2.8) |
| This external reference misses tower gates | M0b fails the tower-change gates | P2.11 fallback only with positive, uncertainty-resolved reference gaps; otherwise inconclusive |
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
3. **Separate development, previously inspected validation and unseen data.**
   - **Development:** Cases D and E. **Previously inspected validation:** Case C (all heights) and
     Cases A/B, reserved from further physical selection. Historical “held out” labels describe the
     earlier experiments, not newly unseen evidence. Only frozen H09 and new measurement campaigns
     can supply new independent evidence.
   - **What counts as selection:** choosing a physical constant, a closure or a model variant by its
     agreement with AIJ measurements. Selection is allowed on the development cases only.
   - **Allowed on previously inspected validation cases:**
     - numerical choices judged by convergence, cost or agreement with a reference solution of the same
       equations, such as P2's use of Case A in M1b, M0a and M1c, or M2's upscaling, which uses no AIJ
       data;
     - mechanism tests that are reported and not tuned against.
   - **History:** earlier work reported these cases (for example the Case C row in
     `docs/tall-buildings.md`), but its records say it chose its variants on Cases D and E.
4. **What counts as an improvement.** Apply P2.11 G1–G11: significant target gains, explicit
   non-inferiority margins and the reserved Case C macro gain. A/B need non-inferiority, not a
   significant q gain. Report q together with R, slope, bias and both shipped comparators.
5. **A gain in one case with losses in others is a compensating error,** not progress.
6. **Mechanism tests come before aggregate scores:** the homogeneity test, the fetch stratum, tower ΔK,
   the D angle trend, and the A/B wake.
7. **No default changes without independent measurements:** decision 6 and G9. H09 tests transfer
   against a numerical reference; it is not a substitute for unseen measurements.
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
| 2 | P1a: the QES-Turb k check (P1a) | – | Done 2026-11-17: report and tests pass; baseline ratios and grid checks recorded in P1a | – |
| 3 | M-setup: adapter, dependencies, operator/source tests, acceptance manifest/evaluator with the noise calibration, smoke run | – | M-setup's "done when" | ~1–2 weeks |
| 4 | M0b: external RANS reference (P2.12). It needs a cluster and OpenFOAM or IBOFlow | – | 11 runs plus Case A and E-after SW (guideline domain) in the harness | weeks, external compute |
| 5 | M0c and M1a: timing re-baseline and geometry audit (P2.12) | 3 for M1a's coarse counts | Their reports, and M1a's gate | ~1 week |
| 6 | Canopy reference data for P2.11 test 3 | – | See below | ~1–2 days |
| 7 | M1b: plain-start solver spike and kernel benchmark, a feasibility screen | 3, 5 | M1b's screen met or failed; excluded costs recorded | ~1–2 weeks |
| 8 | P1b: R11 in native code, batched with M5 if the momentum line reaches it | 2 | P1b tests pass; re-qualified; version bumped | 2–4 days with re-qualification |

After task 7, P2 continues in its own order (P2.12): M0a, M1c-hook, M1c with A0, M2, M3, then M4,
M5 and M6. M1c-native and arm AΔ follow only if A0 passes M1c and AΔ is tried under G11. Each step's
gate decides whether the next one starts.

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
- **K_T** for fields produced outside a dtcc-qes solve is unavailable until M1c-hook.
- **The calibrated non-inferiority margins** come from B1 − B0 sampling noise on 2 m runs. They are
  frozen before any P2 score, and they bound sampling noise only, not model or instrument error.
- **New revision-5 thresholds** (including force spread, fetch, slope and arm selection) are
  prospective engineering acceptance choices, not measured uncertainty bounds or literature claims.
  Freeze them in the manifest; failures require reporting or a separately versioned future study.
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


## 12. Changes in revision 5: implementation contracts and gate reconciliation

Requested plan revision before implementation, 2026-11-17. Decisions 1–6 remain; the following
prospective specifications supersede conflicting wording in revision 4 and the archived momentum plan.
No P2 result or score was used to choose these changes.

- Correct the setup to request wall-distance mixing explicitly; exported ℓ already includes κ.
- Implement A0 first; require a quantified development-set advantage before adopting AΔ.
- Reject every coarse cell that joins disconnected fluid components, with no volume-percentage waiver.
- Define frontal-area counting, wall shear, force budgets, translation tests and the fitted drag laws.
- Construct ambient forcing from the empty-domain discrete residual and audit its urban momentum input.
- Specify weighted operators, vector transfer errors, boundary compatibility and measured projection cost.
- Consolidate accuracy gates in P2.11: matched primary observables, both shipped comparators, one
  bootstrap protocol, explicit non-inferiority/slope/fetch thresholds and guarded RANS-gap fallback.
- A/B require non-inferiority only at M6; C requires a macro q gain with each height protected.
  A/B/C are previously inspected validation data. New measurements still gate default changes.
- Distinguish M1b extrapolation from M4 measured feasibility and soften causal claims about fetch.
- Add the versioned acceptance manifest/evaluator to M-setup. Historical evidence tables are unchanged.

## 13. Changes in revision 6: amendments after a measured review

These come from `TRANSPORT_FIELD_PLAN_REV5_REVIEW.md` (2026-11-17), agreed by the maintainer the same
day. The review measured stored data only: no P2 result exists, and none was used.

- **R1, topology.** The rule "never join separated fluid" is kept and is met with component-wise
  unknowns for split coarse cells, in M1c. A case is rejected only where that fails.
  - Revision 5 rejected any split cell outright. Case E has 255 such cells at 2 m → 4 m (0.12 % of the
    volume below about 2 H̄), so that rule would have stopped the fast coarse line at M1a.
- **R2, non-inferiority.** G5's stated margins now apply to the point estimate. The interval must stay
  inside the larger of the stated margin and the B1 − B0 noise half-width, which M-setup measures and
  freezes before any P2 score.
  - Measured half-widths on Case E: about 0.06–0.07 in R and 0.08–0.09 in q. Revision 5's
    whole-interval rule failed even two equally scoring models.
- **R3, observables.** The absolute gates (G2, G4) use mean-vector K, for which their thresholds were
  set. The relative and non-inferiority gates (G1, G5, G7, G10, G11) must pass under both K and K_T.
  G6 stays scalar-against-scalar.
  - K_T rests on an unvalidated QES-Turb k.
  - K_T could not be computed for fields produced outside a dtcc-qes solve; M1c-hook now adds a
    research-build "QES-Turb on a supplied field" entry point with a parity test.
- **R4, order.** M1c-hook comes before M1c. The face export (M1c-native) is needed only for arm AΔ, so
  it is deferred until A0 has passed M1c and AΔ is tried under G11.
- **Smaller points:**
  - the translation test's references are at 1 m or finer (28 M0a runs, budgeted);
  - M1b is renamed the plain-start solver spike;
  - P2.0 lists A0 and M2 as needing no native change;
  - M-setup is estimated at 1–2 weeks and includes the noise calibration.
