# Review of SKEWED_VORTEX_PLAN.md

**Reviewed 2026-12-16 against `b9b45ac`** (the plan's target, and the current head of `main` and `dev/dtcc-sim-comparison`). I checked the plan against the source, the experiment write-ups in `dtcc-sim-comparison/` and the saved CSVs in `dtcc-sim-comparison/output/smooth-vortex/`. I did not run any solves.

**Applied 2026-12-17** in revision 2 of the plan, with one change: dtcc-sim is now trusted for direction more than for exact speed, so F2 and F3 are handled by a direction-first reference check (plan phase 0) rather than by distrusting the demo outright.

## Verdict

The numbers and code references in the plan are correct, and the engineering of the integration is sound. The closed loop, the 1× limiter, the insertion point, the "write zero, don't skip" rule and the trace-before-optimise sequence all follow from the prototype and are the right choices.

I disagree with how the plan weighs its evidence. Most of the reported gain comes from the signed along-street projection, judged against a single unverified CFD field on the same demo that was used to choose the profile and amplitude. The vortex replacement has the better independent support. That includes a held-out Case C result that the plan does not mention, while the signed projection lowers the AIJ score. The plan treats the two changes as one package for the southeast gaps. I would split them: integrate the vortex as the candidate for a future default, and keep the signed projection as a research flag until its magnitude problem and the reference field have been checked.

## What I verified

| Plan claim | Status |
|---|---|
| Refinement peaks 3.66/7.48/14.99 raw, 2.73/2.68/2.64 at 2×, 1.37/1.34/1.32 at 1× | Matches SMOOTH_VORTEX.md and `grid.csv` |
| 16,212 of 102,620 potentials limited, RMS horizontal increment −2.3 % | Matches |
| Face exceedances 1,098 → 13 → 3; solved cells 1,055 → 10 → 2; peak 2.93 → 2.10 m/s | Matches |
| Total \|w\| > 2 m/s: 22,585 production, 10,710 original skew 1×, 10,070 signed skew 1×, 9,967 signed off | Matches `solved-w.csv` |
| Demo table and the 61 % / 9 % reductions | Correct (0.903/2.345 → −61.5 %; 1.357/1.498 → −9.4 %) |
| "Smoothing cost about 0.4 %" | 0.903/0.900 is +0.3 %. Minor |
| AIJ: 784 solves, +0.260 [0.000, 0.547] original, −0.427 [−1.267, +0.339] signed | Matches |
| Case D probe angles 5, 15, 16 and the 15-of-33 hits | Matches |
| Reversal at H/√3 | Correct: u ∝ −∂ψ/∂z ∝ 1 − 3η² |
| Slope bounds 4Mg/s and 2M/H | Correct: max \|d(4r(1−r))/dr\| = 4 at the walls; max \|d(η(1−η²))/dη\| = 2 at the roof. 1× therefore never cuts the profile's own roof or wall closure |
| Legacy tangent is reversed | Confirmed in code. With θ = `downwind_rel_dir`, `cos(canyon_dir − along_dir)` = −\|sin θ\| on both branches (`StreetCanyon.cpp:436–438`), and `abs()` at line 490 discards that sign |
| Flag 2 is taken | True natively (`streetCanyonModified`, `WINDSGeneralData.cpp:586`). Python and `model_inputs.cpp:209` cap the flag at 1, so it cannot be reached |
| Insertion after `applyParametrizations` (`wind_runner.cpp:539`) | Correct, and that is the only caller. Wake packaging and layer extraction follow it directly |
| Canyon stage order is deterministic | True. The building loop in `streetCanyon` is serial, so "last write wins" is reproducible. Only the rooftop stage runs in parallel |
| All linked files and anchors exist | Yes |

## Findings

### F1. The two changes have very different independent support, and the plan leads with the weaker one (major)

The CSVs separate the two changes cleanly.

- **Vortex replacement, original tangent.** AIJ development +0.260 [0.000, +0.547] vs production. All 15 Case D direction hits retained on both grids. In **held-out Case C** at 1H, 151 vs 130 of 360 hits, +5.8 pp [+3.6, +8.1]. At 0H it is +2.5 pp [+1.1, +4.2]. These results are identical for raw, 2× and 1×, and for either tangent. This is the only interval in the campaign that clearly excludes zero on a case not used for selection. The plan does not report it.
- **Signed tangent.** Its whole AIJ cost sits at Case D 45° and appears in **signed Legacy and signed Off as well** (thermistor hits 0.439 → 0.394 at 2 m, R 0.57 → 0.51, bias −0.049 → −0.024). So the loss comes from the tangent and has nothing to do with the vortex. Its only support is the dtcc-sim demo at one wind direction.
- **The legacy vortex is the main defect.** Off already beats production on AIJ development (+0.365 [+0.077, +0.703]), on the demo (1.842 vs 2.345 with the original tangent) and on the |w| tail (10,598 vs 22,585 cells). Skew 1× improves on Off in Case D directions (+3 hits) and in C at 1H (0.419 vs 0.381), with speed about level on D/E (−0.10 [−0.23, +0.03]).

The plan should present the vortex as the change that independent data supports. It should present the signed tangent as a geometric correction whose effect on measurements is so far negative.

Also missing: skew 1× lowers Case D split-fibre **speed** hits at 0° from 10 to 8 of 33 at 2 m. The plan reports only the direction results for those probes.

### F2. The reference field used to choose and score the model is unverified (major)

dtcc-sim in this comparison is stationary Navier–Stokes with a mixing-length closure, rough log-law walls and "demo stabilization settings". It uses a **12.5 m maximum tetrahedron size** in 20 m gaps, and only one wind direction was run. The README describes a `--mesh-size 6.25` sensitivity run, but none exists in `output/`. A 12.5 m mesh is unlikely to resolve the canyon vortex at 1.75 m and 5 m, which are the heights where the plan reports its largest gain.

The same demo was also used to select the profile (skew over loop25/loop50), the amplitude (0.25) and the tangent. The 0.903 m/s and the 9.7° median are therefore selection-set results. The plan says the demo "assesses agreement between models", but its Decision and its acceptance table ("Reproduce all three demo planes…") still rely on it. Under the physics-first rule (predeclared constants, held-out tests), the demo should serve as a parity check for the integration and stop being evidence for the model.

### F3. The signed projection fixes the direction and leaves the magnitude untreated (major for the SE-gap goal)

With the correct sign, the along-street component is about 70 % too high: 1.545 vs 0.903 m/s southward at 10 m. Only 8.9 % of gap samples move west, against 19.2 % in dtcc-sim, and 21 % against 57 % in the west gap. The legacy magnitude is the roof wind times a log-height factor built from the domain z0 (`StreetCanyon.cpp:490`, already marked "WILL NOT WORK OVER TERRAIN"). It has no in-canyon deceleration from wall friction. The reversed sign probably hid this error, and the D 45° pattern loss (R falls while the bias shrinks) fits too strong an along-street jet. The plan's "Decision 3" covers direction only. If the goal is the southeast gaps, along-street attenuation inside the canyon is the next physical term to address. It should be a canopy-type decay with a literature constant declared before scoring. Shipping the sign alone fixes the direction but exposes the magnitude error.

### F4. The 1× rationale is mis-stated (minor, but it matters for defending the choice)

Decision 2 calls grid consistency "the strongest reason to choose 1× over 2×". The refinement table shows that 2× is equally grid-independent (2.73/2.68/2.64). Refinement justifies having a limiter at all. It does not decide between 1× and 2×, and on every AIJ and demo score the two are indistinguishable. The stronger argument is physical and free of tuning: at 1×, a cut-off street end can close the circulation no faster than the profile already closes at a real wall or at the roof. **The street end acts as a virtual wall.** The plan should state this and drop 2× from the decision.

### F5. The profile constants are not physically anchored (moderate)

a = 0.25 and g(η) = η(1 − η²) were chosen from three candidates by demo agreement. With s ≥ H they give a ground return flow of 0.25 U_cross at street centre, a roof-level forward increment of 0.5 U_cross and reversal at 0.577H. Neither the plan nor MASS_VORTEX.md compares these with a published canyon profile or with a resolved simulation of a uniform canyon. The skew and symmetric profiles also differ in amplitude, so the profile choice is confounded, as the plan admits. Before integration, one ideal-canyon comparison would turn the constants from fitted to checked. It needs a 2-D canyon at H/W ≈ 1, perpendicular inflow and no street ends. The existing `openfoam/` RKE pipeline already converges at 1 m and would serve.

### F6. Scope limits are incomplete (moderate)

- **Terrain.** H is `z_face[k_ref]` and η is `z_face[k]/H`, both absolute heights. On terrain both are wrong. The plan says flat ground but proposes no native guard. With the terrain MVP in progress, the plan should add an explicit rejection whenever terrain is present, and note that η has to become height above local ground.
- **Deep canyons.** The search admits a street only when H/s ≥ 0.65 (`StreetCanyon.cpp:318`), which suits a single skimming vortex. For H/W above roughly 1.5–2 the real flow develops stacked counter-rotating vortices, and a single loop with min(H, s) is the wrong structure. Either cap the aspect ratio for the new model or record it as an untested regime.
- **"Standard wake-2 package" is ambiguous.** The prototype traces use the `tall_buildings` frame as their base, so the experiments ran with the current Python package (tall zone, edge diffusion keep, district background). The plan should name that package and say whether the reference model (`REFERENCE_PARAMETERIZATIONS`) is supported or rejected.

### F7. The plan has no route to a default (moderate)

On 2026-12-04 you decided that end users make no model choices: treatments reach users only as self-selecting defaults. An opt-in flag that never becomes the default delivers nothing to the comfort product, and two independent enum fields add exactly the choices that policy avoids. The plan should state the default criteria now and put the vortex on that path (see the revised sequence below). Three product checks are missing:

- **Linearity in U.** Comfort statistics rely on one solve per direction scaled by speed. ψ and every slope bound scale with |U|, so the limiter preserves degree-one homogeneity. That should be a named test.
- **Comfort maps.** Earlier step changes in w produced comfort streaks and gust rims. Add a visual and statistical check of the demo comfort map for rims at street ends.
- **Gust gradient.** `fixed_8m` and the mixing-length turbulence respond to the changed gradients. Report them under the turbulence-sensitive gates, not only speed.

### F8. Minor

- Name a model version instead of a tuning label: `canyon_vortex="closed_loop_v1"` rather than `skewed_1x`. Record a = 0.25, g and the 1× bound in the docstring with their provenance.
- The repo re-qualification tool is `check_policy_compatibility.py` (on develop). Name it in step 5.
- "Smoothing cost about 0.4 %" should read 0.3 %.
- Add JoinedV1 (`research_aligned_canyon`) and `wake=3` to the explicit rejections, next to `canyon_end_fade`.

## What to keep

- A closed, divergence-free loop added after all writers and immediately before projection. Projection is linear, so the increment survives exactly (0.000023 m/s at 1 m). This is the most valuable mechanical property here, and the legacy model lacks it.
- The shortest-path limiter. It is a weighted distance transform from the boundary of the active set, which is the distance taper MASS_VORTEX.md recommended. It stays sign-preserving, never increases magnitudes, and its bounds scale with metres rather than cells.
- Writing zero on the eligible legacy w faces instead of skipping them, and filtering whole loops against the immutable mask and the prepared stencil.
- Collection inside the existing search with the legacy branch untouched, deterministic sparse storage, rounding once per face, and the trace frame before projection.
- Keeping raw, 2× and Off as harness controls, and pinning the comparison build to its original revision.

## Recommended revised sequence

0. **Fix the reference before using it.** Run dtcc-sim at 6.25 m on the demo, plus one second wind direction (for example 240°), and report how the gap statistics move. Add the ideal 2-D canyon from F5 and, if possible, a two-block case at 0°/30°/45° in the OpenFOAM pipeline. That case targets the evidence gap the plan itself names: the vertical profile at an oblique street end. Declare the metrics before running.
1. **Integrate the vortex alone** (`canyon_vortex = closed_loop_v1`, legacy tangent), following the plan's steps 1–4 unchanged, with the guards from F6 and the tests from F7. Parity targets: original skew 1× on the ideal street, the AIJ records and the demo.
2. **Gate the vortex for the default** on the current package. Repeat A–E at 1 m and 2 m, apply the repository gates, and report held-out C, Case D speed and direction per probe, and comfort-map rims. The case for a default rests here, on independent data.
3. **Treat the tangent as a separate study.** Land `along_street_projection = signed` behind a research flag together with a predeclared in-canyon attenuation of the along-street magnitude (F3). Judge it on D 45° (hits and R), the refined dtcc-sim field at both directions, and the two-block CFD. Bundle it with the vortex only if it passes independently.
4. Fold whichever parts pass into the default package in one campaign, then re-qualify the policy.

This order gets the well-supported change to users sooner. It keeps the one change that currently lowers AIJ scores out of the default path until its magnitude error is understood, and it stops the selection demo from serving as acceptance evidence.
