# Along-street profile: a canopy-type slowdown inside street canyons

**Status: design and literature review, 2026-12-19. Nothing is implemented or scored.** This is the third setting that [phase 2](SKEWED_VORTEX_PHASE2_RESULTS.md) made a candidate and [phase 3](SKEWED_VORTEX_PHASE3_RESULTS.md) motivated, for the canyon package of [SKEWED_VORTEX_PLAN.md](SKEWED_VORTEX_PLAN.md). The only QES output used here is the canyon decision trace (which canyons exist and at what wind angle), not any score.

## Result of the review

**The literature does not support an along-street slowdown at the wind angles where QES applies its canyon model.** The recommendation is not to gate one.

- **The best-validated in-canyon profile** (Wang 2012, 2014, adapted to street canyons by Maison et al. 2022a against CFD) has an extra slowdown that depends on the angle φ between the wind and the street. It is strongest for wind along the street and **zero for φ ≥ 45°**. At φ ≥ 45° it reduces to a log profile from the wall roughness to the roof, which is what QES already does.
- **QES applies the canyon model only at φ ≥ 45°.** Every qualified canyon ray in Cases C and D has φ = 90° (perpendicular inflow), 65–84° (C 2H at 22.5°) or exactly 45° (D at 45°). The search runs along the wind and stops at the wake length, so streets more parallel to the wind are not detected (phase 5). The validated profile therefore leaves every AIJ canyon unchanged, including the D 45° canyons.
- **The simple exponential profile** (Masson 2000; a = 0.5 H/W) would slow the D 45° probes by 0.84×. Against the same CFD it is too slow at large φ and too fast near the ground. Adopting it would mean choosing the model that is wrong in this regime because it helps a development case.
- **dtcc-sim agrees:** it shows no in-canyon deceleration at pedestrian height (QES/dtcc-sim along-street ratio 1.05 with the signed tangent, phase 0).

So the D 45° excess (signed along-street flow 36 % too fast at 8 probes) is not explained by the along-street vertical profile. Its cause lies elsewhere, or it is a limit of the measurement comparison at those probes.

## Why this was considered

- **Phase 3.** The package (signed tangent + `closed_loop_v1`) harms nothing on AIJ but misses the benefit rule. The tangent costs it: Case D 45° loses 3–4 of 66 hits, and Case E gets slightly faster (|bias| +0.003; E is already too fast).
- **Phase 2.** At D 45° the signed along-street flow has the right pattern (r −0.14 → 0.65 over 8 probes) but is 36 % too fast.
- **The current profile.** QES sets u_along(z) = U_ref · cos(Δ) · ln(z/z0) / ln(z_ref/z0). U_ref is the speed in the reference cell just above the canyon, Δ the angle between that wind and the street, and z0 the wall roughness (`wall_roughness`, 0.001 m). At 2 m it keeps 0.78–0.82 of the roof-level speed, independent of the canyon's aspect ratio.

## Literature

| Model | In-canyon along-street speed | Constants | Evidence |
|---|---|---|---|
| **Exponential**: Masson (2000) TEB; vertical profile Lemonsu et al. (2004); directional form in MUNICH (Kim et al. 2018, eq. 9–11; Kim et al. 2022, eq. B14) | u(z) = u_H \|cos φ\| exp(a (z/H − 1)), a = 0.5 H/W | 0.5 (Kim et al. 2022, eq. B18; Maison et al. 2022a, eq. 6). Masson's mid-canyon wind (2/π) exp(−H/4W) u_top is this profile at z = H/2, averaged over street orientations | Against 2D RANS (Maison et al. 2022a, Table 4): street-average bias +17 % (H/W 0.3), +11 % (0.5), +5 % (1.0). It does not satisfy no-slip at the ground, "and the wind speed near the ground is largely overestimated". For H/W = 1 it is good near φ ≈ 30°, too fast for smaller φ and too slow for larger φ |
| **Wang / Maison (U_mw)**: Wang (2012, 2014); Maison et al. (2022a, eq. 18–28; 2022b, eq. 1–6) | u(z) = u_H \|cos φ\| [C1 I0(g) + C2 K0(g)], g = 2√(α z/H), with u(z0s) = 0 and u(H) = u_H | α = C_B (H/W) / (κ s_H); C_B = 0.31 [1 − exp(−1.6 H/W)] f_φ; f_φ = \|cos 2φ\|³ for φ ≤ 45°, 0 beyond; s_H = l_c / (l_c + κH), l_c = 0.5 W. Constants fitted to Code_Saturne RANS of three canyons, H/W 0.3–1.0 | Street-average bias within 2 % for all three canyons and all angles; satisfies no-slip; reduces to a log profile when H/W → 0 or φ ≥ 45° |
| **SIRANE**: Soulhac, Perkins & Salizzoni (2008); Soulhac et al. (2011) | Street average from a mixing-length solution with Bessel functions; δ_i = min(H, W/2) | None fitted | Good for H/W 0.3–0.5, −18 % for H/W 1.0 (Maison et al. 2022a). The vertical profile is in the 2008 paper, not available here |
| **Macdonald (2000)** | u(z) = u_H exp(a (z/H − 1)), a = 9.6 λ_f | 9.6 | Fitted to cube arrays with perpendicular wind. For flow along a long street λ_f tends to zero. Castro (2017): canopy-averaged profiles over cube arrays are not generally exponential |

Physical reading of U_mw's angle factor: when the wind runs along the street, nothing but shear at the roof drives the along-street flow, and it decays strongly with depth. When the wind crosses the street at 45° or more, the canyon vortex carries high-momentum air down, and the along-street profile stays log-like.

### What each profile would do in QES

Ratio of the new to the legacy along-street speed at z = 2 m (z0 = 0.001 m, z_ref one metre above H):

| Canyon | Exponential (a = 0.5 H/W) | U_mw, φ = 0° | φ = 22.5° | φ = 30° | φ ≥ 45° |
|---|---|---|---|---|---|
| D 45° canyons (H 10 m, W⊥ 10.6 m) | 0.84 | 0.60 | 0.82 | 0.94 | 1.01 |
| Idealized street (H 16 m, W 20 m) | 0.90 | 0.64 | 0.85 | 0.95 | 1.01 |
| Wide (H 10 m, W 30 m) | 1.07 | 0.93 | 0.98 | 1.00 | 1.01 |
| Deep (H 30 m, W 10 m) | 0.34 | 0.05 | 0.23 | 0.53 | 1.00 |

Wind-to-street angle φ in every qualified canyon ray, from the canyon decision trace (package arm, 2 m):

| Case | Inflow | Qualified rays × layers | φ |
|---|---|---|---|
| C 0H, 1H, 2H | 0° | 800, 1,200, 1,200 | 90° |
| C 2H | 22.5° | 100 | 65–84° |
| C | 45°, and 22.5° at 0H, 1H | 0 | — |
| D | 0° | 8,400 | 90° |
| D | 22.5° | 0 | — |
| D | 45° | 8,640 | 45° (f_φ < 0.001 everywhere) |

Case E's trace failed on a building-index error in the merged city (`Invalid or duplicate canyon trace actor`). Phase 5 found canyons at only 2–5 of its 80 probes. The demo gaps get canyons only at 247.5° and 270°, near-perpendicular to the gaps.

## Options

1. **Stop the slowdown track (recommended).** No along-street setting is gated. The phase 3 decision stands as it was: keep legacy as the default, or declare a rule for direction-only corrections from the next change on.
2. **Park U_mw in phase 5.** It is the physically better along-street profile, but it is a no-op while canyons are detected only at φ ≥ 45°. Phase 5 would extend detection to more oblique winds, where it starts to act. It needs Bessel I0 and K0 (not in Apple's libc++, so a short series implementation), three published constants and no new ones: z0s is the existing `wall_roughness`. Gate it with phase 5, not now.
3. **Diagnose the D 45° excess elsewhere.** Bounded and on development data: compare U_ref (the reference cell above the far end of the canyon, near the 100 m tower) with the approach flow, and the in-canyon cross-street part, at the 8 probes. This would explain the excess, not select a model.

The exponential profile is not offered as an option: it contradicts the validated profile in exactly the regime where it would act.

## If U_mw is built later (phase 5)

- **Setting:** `Parameterizations(along_street_profile = "legacy" | "mw_v1")`, native code 0/1, default `legacy`. Unqualified under the adaptive pedestrian policy; added to the research canyon contract.
- **Native:** in `StreetCanyon.cpp`, at the `along_vel_mag` line:
  - φ is the angle between canyon_dir and along_dir, folded into [0°, 90°];
  - H = z_face[k_ref], the canyon top `closed_loop_v1` already uses;
  - W⊥ = s · |cos(upwind_dir − facenormal_dir)|, floored at one grid spacing (the search measures s along the wind). *Superseded 2026-12-19 by the phase 5 mechanism check: W and H come from the geometry, the wall-to-wall distance normal to the face and the lower roof ([implementation](SKEWED_VORTEX_PHASE5_IMPLEMENTATION.md)).*
  - z0s = `wall_roughness`, and κ = 0.41.

  When f_φ = 0 the factor is ln(z/z0s) / ln(H/z0s). This differs from legacy only in normalizing at H instead of z_ref, so legacy keeps its own path.
- **Tests:**
  - legacy stays bit-identical;
  - the factor matches the formula on the idealized street at φ = 0°, 22.5° and 45° (traced);
  - the street average reproduces Maison et al. (2022a) Table 4 for their three canyons with z0s = 0.10 m;
  - Python round trip and policy.
- **Gate:** the phase 5 gate (dtcc-sim held-out cases and AIJ against the phase 4 default). The constants are not revised on the results.

## References

- Castro, I.P. (2017). Are urban-canopy velocity profiles exponential? *Boundary-Layer Meteorology* 164, 337–351.
- Kim, Y., Wu, Y., Seigneur, C., Roustan, Y. (2018). Multi-scale modeling of urban air pollution: development and application of a Street-in-Grid model (v1.0) by coupling MUNICH (v1.0) and Polair3D (v1.8.1). *Geoscientific Model Development* 11, 611–629. `papers/kim2018_munich_gmd.pdf`.
- Kim, Y., Lugon, L., Maison, A. et al. (2022). MUNICH v2.0: a street-network model coupled with SSH-aerosol (v1.2) for multi-pollutant modelling. *Geoscientific Model Development* 15, 7371–7396. `papers/kim2022_munich2_gmd.pdf`.
- Lemonsu, A., Grimmond, C.S.B., Masson, V. (2004). Modeling the surface energy balance of the core of an old Mediterranean city: Marseille. *Journal of Applied Meteorology* 43, 312–327.
- Macdonald, R.W. (2000). Modelling the mean velocity profile in the urban canopy layer. *Boundary-Layer Meteorology* 97, 25–45.
- Maison, A., Flageul, C., Carissimo, B., Tuzet, A., Sartelet, K. (2022a). Parametrization of horizontal and vertical transfers for the street-network model MUNICH using the CFD model Code_Saturne. *Atmosphere* 13, 527. `papers/maison2022a_munich_transfers_atmosphere.pdf`.
- Maison, A. et al. (2022b). Parameterizing the aerodynamic effect of trees in street canyons for the street network model MUNICH using the CFD model Code_Saturne. *Atmospheric Chemistry and Physics* 22, 9369–9388. `papers/maison2022_munich_trees_acp.pdf`.
- Masson, V. (2000). A physically-based scheme for the urban energy budget in atmospheric models. *Boundary-Layer Meteorology* 94, 357–397.
- Soulhac, L., Perkins, R.J., Salizzoni, P. (2008). Flow in a street canyon for any external wind direction. *Boundary-Layer Meteorology* 126, 365–388.
- Wang, W. (2012). An analytical model for mean wind profiles in sparse canopies. *Boundary-Layer Meteorology* 142, 383–399. Not read here; used through Maison et al. (2022a).
- Wang, W. (2014). Analytically modelling mean wind and stress profiles in canopies. *Boundary-Layer Meteorology* 151, 239–256. Not read here; used through Maison et al. (2022a).
