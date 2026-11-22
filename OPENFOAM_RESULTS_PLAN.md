# OpenFOAM reference results: findings and the experiments they call for

2026-11-21. This plan analyses the first OpenFOAM reference batch (`openfoam/01`–`04`, run 2026-11-20 on OpenFOAM v2606
with 14 cores) and plans what to run next. It is the first part of M0b in `TRANSPORT_FIELD_PLAN.md`
(the external RANS reference).

**Reproduce.** Results are in `openfoam/<case>/SAVE_THIS/results/` (ignored by git). Every number below is
printed by:

```bash
.venv/bin/python openfoam/analysis/qes_case_a.py ...    # the dtcc-qes runs (commands in §6)
.venv/bin/python openfoam/analysis/analyse.py           # tables, output/report.json, output/figures/
```

The dtcc-qes runs use the validation harness's Case A setup on `main` (51c1bc3, 0.1.0b7) with fixed solver
work. "QES" means the default parameterisations (wake=2); "wake3" means `wake=3`.

**Held-out rule.** Case A is held out (`[[physics-first-no-overfit]]`, TRANSPORT_FIELD_PLAN §6). The
comparisons below diagnose mechanisms. No parameter or variant may be chosen on them. Selection
happens on development cases (D, E), on non-AIJ geometries, or on RANS-only geometries.

**Status, 2026-11-22.**
- B1 is done.
- The §4 P1b changes (the height check and the Blackadar bound) are implemented on branch
  `p1b-inflow-turbulence`, with an ambient k floor added.
- Results are in TRANSPORT_FIELD_PLAN.md (P1b revision, "Results").
- The baseline profile in D and E matched the Case A expectation in shape: k too small near the ground,
  for example at 2 m 0.31 (D) and 0.19 (E), and about 2× too large at 40 m.
- The variant brings every height to 1.00–1.04.
- O1–O3, B2–B4 and the 05 follow-up are still open.

## 1. Conclusions

1. **The reference is sound.**
   - All 23 runs finished and conserve mass.
   - The realizable k-ε runs are steady: the iterative wobble is below 4e-4 U_H in every cell.
   - The equilibrium log profile crosses the empty domain unchanged, to within 1.3 % in U and 3 % in k.
   - The 1 m mesh is converged for practical purposes: the mean |ΔK| to 2/3 m is 0.006.
   - The Case A wake length (3.1b) lies inside the published range for revised k-ε models (2.7–3.3b).
2. **The SST runs are not clean.**
   - SST L1 and L067 oscillate in a small near-ground patch of the near wake.
   - SST L2 oscillates across the domain (0.24 U_H), so it is excluded.
   - The summary flagged L1 and L067 as steady, because none of its 12 probes lies in the oscillating
     region (L2's probes did catch it). The exporter now checks the whole field.
3. **RANS is not the truth in the wake.**
   - Measured reattachment behind the building: 1.42b.
   - RANS: 3.1b (realizable k-ε) and 3.8b (SST).
   - dtcc-qes: 1.85b (QES) and 1.72b (wake3), closer to the measurement.
   - Only 40 % of the measured points lie inside the RANS band (mesh plus closure). RANS can be a target
     upwind, beside the building and above the roof, but not for recirculation length or near-wake
     recovery.
4. **On aggregate, RANS is barely better than dtcc-qes wake3 for an isolated building.**
   - RKE L067: MAE(K) 0.086, hit rate q 0.73. wake3 at 2 m: 0.098, q 0.74. Default QES: 0.113, q 0.68.
     The null model: 0.261, q 0.55.
   - RANS is twice as accurate upwind (0.037 against 0.077–0.093) and above the roof (0.081 against
     0.142–0.166).
   - RANS is no better in the wake.
   - So the case for the momentum line cannot rest on isolated buildings. It rests on Cases D and E
     (fetch and canopy), and the M0b runs for D and E remain decisive.
5. **QES-Turb k is wrong in the approach flow** (defect B10, END_TO_END_REVIEW, now quantified).
   - 90 m upstream of Case A, k/U_H² is 0.004 at 1.5 m against the tunnel's 0.019, 5 times too small.
   - At 90 m height it is 0.266 against 0.017, 16 times too large.
   - The cause is an unbounded mixing length 0.4 z. The turbulence reference is also a log fit to a
     non-log profile (`result.turbulence`: z0 = 3.2 m, u* = 0.83 m/s).
   - At the AIJ points, the dtcc-qes k error is 7 times the null model's: MAE 0.20 against 0.030.
     Above 16 m its bias is +0.30 U_H².
   - P1a checks only the 2 m level, so P1b as specified would not see this.
6. **Specific dtcc-qes mechanism errors that RANS and the data agree on:**
   - **Upwind cavity:** reverse flow reaches 5 m in front of the face, against 3 m in RANS. Four metres
     in front of the face, the flow is too slow at 8–16 m height (U/U_H 0.04–0.12 against 0.28–0.31
     measured) and too fast at 24–34 m (0.77 against 0.68 at 32 m). The cavity is also too narrow:
     U/U_H is 0.68 against 0.33 measured at y = −10 m, 2 m height.
   - **Roof:** no separation at all. K is 1.12–1.20 at 2 m above the roof against 0.28–0.62 measured.
     The two RANS closures bracket the measurement: RKE does not separate enough, SST too much.
   - **Far wake (wake=2):** the wake ends in a step at x ≈ 3H. Behind it the flow is back to the free
     stream (U/U_H 0.65 at 2 m), while RANS still shows 0.51 at 8H. wake3 recovers smoothly (0.58 at 8H).
   - **45°:**
     - QES over-predicts the corner peak, 1.07–1.11 against 0.87–0.90 for RANS.
     - Its shelter area is about 6 times smaller: 431 m² with K < 0.3 at 2 m, against 2512 m².
     - Its wake is short and narrow (`openfoam/analysis/output/figures/plane_2m_K_45deg.png`).
7. **Resolution and domain are not what limits dtcc-qes.**
   - dtcc-qes at 1 m is no better than at 2 m (MAE 0.125 against 0.113).
   - dtcc-qes on the OpenFOAM domain matches its own domain: the MAE(K) is the same to three
     decimals, and the plane differences are within 0.002.
   - RANS does gain from resolution. From 2 m to 2/3 m: the mean |ΔK| is 0.024, the peak corner
     speed-up rises from 1.18 to 1.31, and the area with K > 0.75 grows from 10 m² to 466 m². This bears
     on the momentum plan's 4 m coarse grid; `05_case_a_followup` measures it.
8. **The tunnel approach flow is not in equilibrium** with any ground roughness.
   - In the empty domain, k falls 17–24 % at 2–10 m by the building position, and U at 10 m rises 5 %.
   - The OpenFOAM building therefore sees less k than the tunnel. This explains part of RANS's k bias at
     2 m (−0.025 U_H², about half of the measured mean of 0.051).

## 2. The reference: quality and uncertainty

| Case/run | Iterations | Solver min | Max final residual | sqrt(u'u')/U_H max (all cells) | Cd | X_R/H (summary, 2 m) | Max K(2 m)/K_in |
|---|---|---|---|---|---|---|---|
| 02 RKE L067 / L1 / L2 | 4000 / 3000 / 3000 | 92 / 38 / 10 | 3e-5 | 3.5e-4 / 1.2e-4 / 1.6e-4 | 1.02 / 1.02 / 0.99 | 1.54 / 1.57 / 1.69 | 1.31 / 1.29 / 1.18 |
| 03 SST L067 / L1 / L2 | 4000 / 3000 / 3000 | 88 / 37 / 9 | 3e-4 / 7e-4 / **1e-2** | 0.068 / 0.097 / **0.24** | 0.96 / 0.95 / 0.92 | 1.90 / 1.88 / 1.57 | 1.38 / 1.35 / 1.20 |
| 04 RKE 45° L1 / L2 | 3000 | 53 / 11 | 4e-6 | 3e-5 | 0.87 / 0.89 | – | 1.38 / 1.35 |
| 01 (12 runs, 2D) | 5000 | 0–3 | ≤ 1e-5 | – | – | – | – |

- **SST oscillation.** Cells with sqrt(tr u'u') > 0.02 U_H:
  - L1: 631 cells, at x 18–45 m, z ≤ 5.5 m, y ≈ −11.5 m.
  - L067: 1226 cells in the same place.
  - L2: 18,499 cells, at x −5 to 254 m and up to 33 m.
- **Rule from here on:** SST L2 is excluded. SST L1 and L067 are used with a caveat on near-ground
  wake values.
- **Mesh bands at the AIJ points (RKE).**
  - Mean |L1 − L067| = 0.006 in K and 0.002 in k.
  - Mean |L2 − L067| = 0.024 in K, p95 0.071.
  - Celik GCI on the fine grid: median 0.006, p90 0.041. The order is monotone at 81 % of points, with a
    median observed order of 1.4.
  - SST: mean |L2 − L067| = 0.087. With L2 unconverged, that is not a band.
- **Closure band.** RKE against SST at L067: mean |ΔK| 0.105, p95 0.36. That is 17 times the L1–L067
  mesh difference. It is dominated by the wake and the roof, where SST separates more.
- **Empty domain** (change from the inlet column to the building position, ΔU % / Δk %):

  | Inflow and closure | z = 2 m | 5 m | 10 m | 32 m |
  |---|---|---|---|---|
  | AIJ table, RKE (L067) | −1.7 / −19 | +4.2 / −21 | +5.3 / −17 | +1.1 / −9 |
  | AIJ table, SST (L067) | −4.0 / −24 | +3.2 / −23 | +5.2 / −18 | +1.3 / −9 |
  | Log law, RKE (L067) | −1.0 / −0 | +0.0 / −2 | +0.2 / −2 | +0.0 / +0 |
  | Log law, SST (L067) | −0.8 / +0 | +0.0 / −2 | +0.1 / −1 | +0.0 / −0 |

  The domain, boundary conditions and wall functions hold the log law. The AIJ profile adjusts, as the
  original setup predicted: the tunnel's near-ground k is high for its shear.

## 3. dtcc-qes against RANS and the measurements (Case A, 0°)

**Scores at the 186 AIJ points.** K = |U|/U_H. The MAE of K is also given by region.

| Model | q(K) | MAE K | Bias K | r | MAE U | MAE W | MAE k | Upwind | Roof | Side | Wake |
|---|---|---|---|---|---|---|---|---|---|---|---|
| OF RKE L067 | 0.73 | 0.086 | −0.050 | 0.95 | 0.097 | 0.035 | 0.027 | 0.037 | 0.081 | 0.078 | 0.103 |
| OF RKE L2 | 0.75 | 0.099 | −0.055 | 0.93 | 0.117 | 0.037 | 0.030 | 0.036 | 0.085 | 0.113 | 0.112 |
| OF SST L067 | 0.67 | 0.121 | −0.068 | 0.88 | 0.167 | 0.054 | 0.025 | 0.038 | 0.097 | 0.059 | 0.169 |
| QES 2 m | 0.68 | 0.113 | +0.056 | 0.89 | 0.120 | 0.032 | 0.204 | 0.093 | 0.166 | 0.115 | 0.109 |
| QES 1 m | 0.66 | 0.125 | +0.070 | 0.86 | 0.133 | 0.032 | 0.212 | 0.101 | 0.168 | 0.134 | 0.121 |
| wake3 2 m | 0.74 | 0.098 | −0.041 | 0.93 | 0.101 | 0.041 | 0.233 | 0.077 | 0.142 | 0.095 | 0.097 |
| QES 2 m, OpenFOAM domain | 0.68 | 0.113 | +0.056 | 0.89 | 0.120 | 0.032 | 0.204 | 0.094 | 0.166 | 0.115 | 0.109 |
| Null (approach flow) | 0.55 | 0.261 | +0.176 | 0.50 | 0.286 | 0.057 | 0.030 | 0.237 | 0.170 | 0.204 | 0.302 |

**k by height** (MAE, in U_H²):

| Height | Measured mean | RKE | SST | QES | wake3 | Null |
|---|---|---|---|---|---|---|
| z ≤ 2 m | 0.051 | 0.025 | 0.029 | 0.045 | 0.045 | 0.032 |
| 2–16 m | – | 0.032 | 0.020 | 0.186 | 0.169 | 0.027 |
| > 16 m | – | 0.028 | 0.023 | 0.299 | 0.349 | 0.029 |

**Centreline features at y = 0.** X_F is the wake reattachment behind the leeward face.

| Model | X_F/b (2 m) | X_F/b (16 m) | U/U_H at 2 m, x = 1H | 2H | 4H | 8H behind the face |
|---|---|---|---|---|---|---|
| Experiment | 1.42 | – | – (0.05 at 0.75H, the last station) | – | – | – |
| OF RKE L067 | 3.07 | 1.89 | −0.18 | 0.12 | 0.37 | 0.51 |
| OF SST L067 | 3.80 | 3.03 | −0.41 | 0.04 | 0.36 | 0.49 |
| QES 2 m | 1.85 | 1.56 | 0.05 | 0.41 | 0.64 | 0.65 |
| wake3 2 m | 1.72 | 1.47 | 0.09 | 0.34 | 0.50 | 0.58 |

**Areas on the 2 m plane** (m², outside the building):

| Model | K < 0.3 | K < 0.5 | K > 0.75 | Max K, ≥ 1 m from the wall |
|---|---|---|---|---|
| OF RKE L067 | 2477 | 7933 | 466 | 0.86 |
| OF RKE L2 | 2608 | 9092 | 10 | 0.76 |
| OF SST L067 | 1687 | 7034 | 998 | 0.92 |
| QES 2 m | 790 | 1483 | 526 | 0.92 |
| wake3 2 m | 1079 | 4635 | 115 | 0.82 |

Figures in `openfoam/analysis/output/figures/`: `centreline_U.png`, `plane_2m_K.png`,
`plane_2m_K_45deg.png` and `empty_domain_profiles.png`.

**What the RANS band does and does not settle.**
- dtcc-qes lies outside the RANS band (mesh plus closure) at 74 % of points (wake3: 64 %).
- At 30 % of those points, dtcc-qes is closer to the measurement than RANS is.
- The band is therefore not a "no-evidence zone" for wake points. It is one where RANS is reliable:
  upwind, beside the building and above the roof.

## 4. What changes in the existing plans

- **TRANSPORT_FIELD_PLAN P1b** (inflow turbulence in native code). Its acceptance test checks only the
  2 m ratio.
  - Add a height check. Proposed: the median k_QES/k_table in undisturbed cells lies within 0.67–1.5 at
    z = 2, 5, 10, 20 and 40 m, in Cases D and E.
  - Add a bounded mixing length (Blackadar, l = κz/(1 + κz/λ)), with λ fixed from the literature before
    any run.
  - Case A is reported, not gated.
  - Without these, P1b fixes the 2 m level while leaving k 3–16 times too high at 40–90 m. That k feeds
    `scalar_speed()` near tall buildings through downwash.
- **M0b.** Case A at 0° is done. The plan still needs the 11 D/E runs and the E-after SW paired-domain run
  (§5, O2). Three Case A points change what to expect from them:
  - RANS is a reference upwind, beside the building and above the roof, but not for recirculation
    length.
  - The plan's mesh rule ("up to six refinements") can be set from evidence: Case A converged at 1 m.
  - The plan's M3 decision table stands. Case A suggests the isolated-building gain from momentum is
    small, so D/E carry the decision.
- **Momentum plan, 4 m coarse grid.** RANS at 2 m already loses 0.024 MAE(K) and most of the corner
  speed-up area. `05_case_a_followup/realizableKE_L4` gives the 4 m value. *Proposed rule:* if 4 m RANS
  loses more than half of RKE L067's advantage over wake3 near the building (upwind, roof and side MAE),
  the coarse correction can at best target fetch and canopy effects, not near-building speed-up. That is consistent
  with P2's aim, but it should be stated before M1c.
- **The paired-domain item** (E-after SW on the QES-sized domain) is moot for the diagnostic solver:
  dtcc-qes gives the same result on both domains. It matters only for a momentum solver;
  `realizableKE_L1_qesdomain` measures it on Case A.
- **Parked Röckle work.** TRANSPORT_FIELD_PLAN P2.14 parks new Röckle zones unless M3 fails. Finding 6
  gives that work a concrete, quantified list if it is revived (§5, B4).

## 5. Experiments

Status: **ready** (prepared and tested here), **to build** (needs code first), or **proposal** (needs a
decision). Thresholds marked *proposed* need your agreement before any result is seen.

### dtcc-qes experiments (local, minutes each)

**B1. QES-Turb k(z) in the approach flow.** **Done** (2026-11-22): `turbulence_check.profile_report_lines`, D and E only. It follows the P1a approach check, which covers only D and E. The Case A profile against RANS is in §1–3.
- Extend `validation/aij/turbulence_check.py` from the 2 m ratio to a profile: the median
  k_QES/k_table at z = 2, 5, 10, 20 and 40 m in the same undisturbed cells.
  - Cases D and E: development.
  - Case A: reported only.
- Expected from Case A: below 0.3 near the ground and above 5 aloft.
- No gate. It is the baseline for P1b's proposed height check (§4). Keep the reporting helper out of
  `aij/conventions.py`, so the run fingerprint does not change.

**B2. Far-wake shape against RANS.** Ready, using `analyse.py` data.
- Report the centreline deficit 1 − U/U_free at 1, 2, 4 and 8H, at 2 m and 16 m, for QES, wake3 and
  RKE L067/L1.
- This adds mechanism evidence to the wake=3 record (WAKE_UPDATE_V2); it does not tune it.
- RANS over-predicts the near wake (finding 3), so only the decay beyond 4H is informative, and only as
  a comparison between models. Case A has no measurements beyond 1.6H.

**B3. Oblique wind on development data.** Ready: a re-analysis of existing runs.
- Finding 6 says QES's wake at 45° is too small and its corner peak too high.
- Test this on Case D's measured 22.5° and 45° directions: compare the K error in the tower's lee
  (fetch stratum "behind the tower") across the three directions, under the P0 thermistor operator.
- If the lee error grows with angle, the 45° deficit is confirmed on development data, and the
  `angle_fade` and wake-geometry questions become eligible work.

**B4. Röckle mechanism list.** Proposal; parked by P2.14.
- If revived, the targets are: upwind cavity extent (lateral and vertical), roof separation
  (rooftop=2 exists), the wake=2 end step, and the 45° wake.
- Develop each on O3's block library or on D/E. Report Case A once, at the end.

### OpenFOAM batches (the 14-core run machine)

**O1. `openfoam/05_case_a_followup`.** Ready.
- **Runs:** three runs, about 2.5 h:
  - `realizableKE_L4`: 0.10 M cells.
  - `realizableKE_L1_qesdomain`: 1.0 M cells.
  - `realizableKE_L067_45deg`: 3.9 M cells.
- **Checks done:** unit tests pass, and a dry run with stub OpenFOAM commands completes.
- **Run:** `./run_simulation.sh --smoke`, then `./run_simulation.sh --np 14`, then send back the one
  `SAVE_THIS/...tar.gz`.
- **It answers:**
  - the 4 m RANS ceiling (§4);
  - the domain error for a momentum solver on the dtcc-qes domain;
  - a three-level GCI for the 45° corner peak (L2 → L1 still moved it by 0.03).
- **Analysis:** extend `analyse.py` by about 30 lines.

**O2. Cases D and E: the rest of M0b.** To build: 1–2 days of code, then about 1.5 days of compute.
- **Generator.** Generalise `openfoam/common/mesh.py` from one rectangular hole to a solid-cell mask.
  - Take the mask from dtcc-qes's own voxelisation of the harness city at the OpenFOAM core
    resolution, so that both models see the same staircase geometry. Case E's buildings are rotated
    3–5° from the grid.
  - Add the D and E inflow tables (`tables.load_inflow_d/e`) and the inflow/outflow faces for each
    direction quadrant, as case 04 does.
- **Runs.**
  - D at three directions and E at SW, SSW, E and WSW in both states, all with 2 m cells: about 2.5–3 M
    cells, about 1 h each.
  - E-after SW also on the dtcc-qes domain.
  - One 1 m mesh check each for D (0°) and E-after SW: 11–14 M cells, about 5 h each.
- **Scoring.** Against the thermistors and split fibre under the P0 operators. Then dtcc-qes against
  RANS on the receptors and planes, as `analyse.py` does for Case A.
- **Decision rule (from TRANSPORT_FIELD_PLAN, unchanged):** M0b feeds the M3 table. If D/E RANS misses
  the tower gates, only P2.11's fallback applies.

**O3. Isolated-block library.** Proposal; only if B4 is revived.
- **Runs:** non-AIJ blocks (H/b = 0.5, 1, 4 and a wide slab W/b = 4, H/b = 1) at 0° and 45°, RKE at
  1 m: 8 runs, about 6 h.
- **Build:** needs only `case.json` files: per-run `geometry` overrides already work.
- **Use:** the development set for Röckle mechanisms, scoring only the regions where RANS is reliable
  (upwind, sides, roof). The wake length is taken from literature correlations, not from RANS.

**Not proposed.**
- More SST, or a URANS rerun of SST: the closure band is already wide, and SST's extra separation does
  not match the data.
- Finer Case A meshes: L1 has converged.

### Order

1. O1 now (no code needed), and B1–B3 in parallel (local).
2. O2's generator. Run O2 as soon as it passes its tests; it is M0b's long pole.
3. ~~Decide on P1b's height check (§4) before P1b starts.~~ Done: agreed and implemented (status above). Decide on B4 and O3 only if M3 fails, or if you
   want the Röckle work earlier.

## 6. Prepared in this session

- **`openfoam/analysis/`** (new):
  - `ofresults.py`: results onto the structured grid, plus trilinear sampling that ignores building
    cells. It agrees with OpenFOAM's `cellPoint` to 1e-3 m/s.
  - `qes_case_a.py`: dtcc-qes Case A at any resolution, direction, domain or wake code, sampled at the
    same points. Runs used here, as `--resolution 1|2` with:
    - no other option (0°);
    - `--direction 225`;
    - `--wake 3 --tag ..._wake3`;
    - `--padding 160 --downstream 480 --clearance 160 --tag qes_r2_d270_ofdomain`. The same domain at
      1 m exceeds the 20 M cell cap.
  - `analyse.py`: every table in this plan.
  - `test_analysis.py`: the M0b mapping check on analytic linear and log-shear fields, including the
    building mask.
- **`openfoam/05_case_a_followup/`** (new, ready to run).
- **`openfoam/common/export.py`:** `summary.json` gains `field_unsteadiness` and the flag
  `flags.field_steady` (threshold 0.02 U_H, from `UPrime2Mean`), with a unit test. Probe-only flags
  missed the SST oscillation.
- **`openfoam/README.md`:** measured run times, case 05 and the analysis section.

Nothing in `src/` or `validation/` changed; the policy identity and run fingerprints are unaffected.
