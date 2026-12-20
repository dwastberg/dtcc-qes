# Street canyon: closed-loop vortex and signed along-street tangent

**Status: proposal, revision 3 (2026-12-18).** Targets the CPU solver at `b9b45ac`. No solver behaviour changes yet. Revision 2 applied [the review](SKEWED_VORTEX_PLAN_REVIEW.md) and adopted a rule for using dtcc-sim: **trust its flow direction more than its exact speed.** Revision 3 applies the [phase 0 results](SKEWED_VORTEX_PHASE0_RESULTS.md). The changes are listed at the end. Numbers come from the isolated experiments in `dtcc-sim-comparison/` unless marked otherwise.

## Decision

The work delivers **one package of two settings**, integrated together and gated together:

1. **`canyon_vortex = legacy | closed_loop_v1`.** Replace the street-canyon circulation with a closed, divergence-free loop using the skewed profile and the 1× slope limit.
2. **`along_street_projection = legacy | signed`.** Correct the sign of the along-street projection. The current code reverses it in every canyon. That is a geometric defect, confirmed in the source and now by phase 0.

The candidate default is **signed + closed_loop_v1**. Phase 0 settled the order of the two changes:

- **The signed tangent is the dominant correction.** It is robustly better than the original in 296 region–height–metric cells and worse in 7, all under 3 pp. At 1.75 m, the median direction error in the idealized street core falls from 129° to 8°, and in the demo-270 gaps from 61° to 12°.
- **The circulation must not ship without the tangent.** With the original tangent, `closed_loop_v1` moves QES directions further from dtcc-sim than production in every canyon case. For example, at 1.75 m the demo-270 gaps go from 61° to 72° and the street core from 129° to 137°. It is never a default candidate on its own. Its AIJ support (held-out Case C, Case D directions) is evidence for the package. That evidence is not enough to justify a partial release.
- **With the tangent, the circulation corrects the upper canyon,** where the legacy vortex keeps return flow up to the roof. At 10 m in the demo gaps the error drops from 42° to 9°. Near the ground the result is mixed (phase 0, section 4.2 of the results). The AIJ gate decides.

One known gap stays outside the package. **QES applies no canyon at larger obliquities.** The canyon search reaches only as far as the upwind building's wake length, measured along the wind. That fixes the street +45° case and the demo gaps at 225° and 292.5°. Phase 5 treats this as its own track, because it changes which cells receive any canyon model.

Three things were decided separately in the prototype, and they remain separate here.

- **Circulation model.** A closed loop drives return flow near the ground and forward flow higher up, adding no local divergence. The projection is linear and the loop is divergence-free, so the increment passes through the mass-conservation solve unchanged (0.000023 m/s at 1 m). The legacy model lacks this property.
- **How quickly circulation may end.** At 1×, a cut-off street end can close the circulation no faster than the profile already closes at a real wall or at the roof. The street end behaves as a **virtual wall**. No parameter is tuned. Grid refinement shows that some limit is needed. It does not choose between 1× and 2×, which give the same scores everywhere.
- **Along-street direction.** The slope limit cannot repair a reversed tangent. That is why the two settings travel together.

You decided on 2026-12-04 that users make no model choices. An opt-in that never becomes the default reaches no one. The settings are research selections until phase 4 makes the package the default.

## How dtcc-sim is used

dtcc-sim in this comparison is stationary Navier–Stokes with a mixing-length closure and rough log-law walls.

- **Primary measures are directional:** median and 90th-percentile absolute direction difference, the share of reversed vectors (more than 90° off), and sign agreement of the along-street, cross-street and vertical components where dtcc-sim's component is clearly nonzero.
- **Speed is information only:** median speed ratio and component means. Vector RMSE mixes speed and direction, so it does not rank variants.
- **A dtcc-sim direction counts only where it is stable** under mesh refinement and, for the idealized street, under mirrored inflow. Phase 0 found it stable in every region tested.
- **dtcc-sim is not a tuning target.** It resolves a 20 m gap with 3–5 cells. Its speeds and its exact reversal height are recorded, but no constant is fitted to them.
- **The cases already scored are development data.** These are demo 225°, 270° and 292.5°, and street 0°, ±15°, ±30° and 45°. A change selected or revised using them is confirmed on held-out dtcc-sim cases (phase 5) and on the AIJ cases.

### Thresholds for every later dtcc-sim comparison (declared 2026-12-18)

The phase 0 thresholds still apply: calm 0.5 m/s, component 0.25 m/s (w 0.2 m/s), at least 20 points, mesh change ≤ 15°, mesh sign agreement ≥ 85 %, mirror ≤ 15°.

One addition takes effect from now on. **A robust difference must also be at least 2° in a direction metric or 2 pp in a percentage metric.** dtcc-sim's own mesh change is often near zero, so without a floor the phase 0 counts included many negligible differences.

## Evidence

### Phase 0: dtcc-sim direction reference (2026-12-18)

The full analysis is in the [results](SKEWED_VORTEX_PHASE0_RESULTS.md).

**The reference.** Twelve dtcc-sim runs, all converged:

- demo 225°, 270° and 292.5° on 12.5 and 6.25 m meshes;
- idealized street ±30° on 6.25 and 4.4 m meshes;
- street 0°, +15° and +45° on 6.25 m.

Directions change by at most 1.2° (median) between the street meshes and 4.9° between the demo meshes. The mirrored street pair agrees within 1.1°.

**What dtcc-sim shows.**

- The near-ground cross-street flow returns at −0.75 to −1.0 m/s for 0–45°, and reverses at 0.62–0.69 H.
- Inside the canyon, the along-street flow follows the sign of the wind's along-street component at every height and angle. In the demo gaps, 94–100 % of points agree.
- At pedestrian height the along-street flow does not slow inside the canyon (speed, information only).

**Median direction error at 1.75 m, in degrees (finest mesh):**

| Case, region | Production | Original + closed loop | Signed + legacy | **Signed + closed loop** |
|---|---:|---:|---:|---:|
| demo-270 gaps | 61 | 72 | 12 | **11** |
| demo-270 gap 1 / 2 / 3 | 38 / 46 / 68 | 61 / 58 / 78 | 28 / 8 / 12 | **36 / 16 / 7** |
| street ±30° core | 129 | 137 | 8 | **3** |
| street +30° upstream / downstream end | 25 / 101 | 26 / 110 | 7 / 12 | **7 / 22** |
| demo-270 gaps, 10 m | 120 | 171 | 42 | **9** |

**Predeclared rules.**

| Rule | Outcome |
|---|---|
| Signed tangent | **Met** in demo-270 and in the street ±30° core and both ends, at every height. The demo-225 clause was not testable, because QES applies no canyon in those gaps. **You decided on 2026-12-18 to accept the mirrored street −30° in its place.** It tests the opposite along-street sign, and it passes. |
| Circulation (skew 1× vs Off, cross-street sign at 1.75 and 5 m) | **Met** wherever the canyon is applied, with either tangent (+2 to +99 pp). There is no w loss at the street ends. |
| Profile shape (reversal height) | dtcc-sim 0.62–0.69 H, skew 1× 0.53–0.56 H, symmetric 1× 0.47 H, legacy none. Recorded; skew is closest. |

**Residuals of the package.** These are not acted on until the AIJ gate or the literature supports a change.

- **Near-ground return in the demo gaps:** 20–40 % weaker than dtcc-sim's. The legacy vortex is 30–60 % too strong in gaps 2–3.
- **Downstream street end:** every variant has forward cross-street flow (+1.0 to +1.4 m/s), where dtcc-sim has a weak return (−0.2 m/s). The 1× virtual wall closes the loop before the end, and the package is 10° worse than signed + legacy there.
- **Reversal height:** about 2 m lower than dtcc-sim's.

Symmetric 1× (amplitude 0.50) did not beat skew: 38 robust gains against 53 losses.

### AIJ evidence (before phase 0)

| | Circulation: skew 1×, original tangent | Tangent: signed |
|---|---|---|
| AIJ development speed, vs production | +0.260 [0.000, +0.547] pp | −0.427 [−1.267, +0.339] pp for signed skew 1× |
| Held-out C at 1H | **151 vs 130 of 360**, +5.8 [+3.6, +8.1] pp, either tangent | No change: C is identical for both tangents |
| Held-out C at 0H / 2H | +2.5 [+1.1, +4.2] / +1.4 [−0.8, +3.6] pp | No change |
| Case D directions, 0°, 33 probes | 15 hits retained on both grids; Off keeps 12 | Same 15. Little along-street flow at 0° |
| Case D thermistors, 45°, 2 m | 0.439 hit rate, unchanged | **0.394, R 0.57 → 0.51.** The same loss appears with signed legacy and signed Off, so it comes from the tangent alone |
| Case D split-fibre speed, 0°, 2 m | 10 → **8** of 33 | Same |

- **The legacy circulation is the main defect** on AIJ. Off already beats production on AIJ development (+0.365 [+0.077, +0.703]) and roughly halves the |w| > 2 m/s cells (10,598 vs 22,585).
- **The loop beats Off on direction, not on speed.** It gains three Case D direction hits and improves C at 1H (0.419 vs 0.381), while D/E speed is level (−0.10 [−0.23, +0.03]).
- **The Case D 45° loss is unexplained.** Phase 2 investigates it before the package gate. Phase 0 removes the hypothesis's main support: dtcc-sim shows no in-canyon deceleration of the along-street flow at pedestrian height. With the signed tangent the QES/dtcc-sim ratio is 1.05 in the street core and 0.8–1.3 in the demo gaps (information only). The loss may instead sit where canyon detection switches on and off, which is marginal near 30–45°.

### End closure under refinement

In the idealized street (16 m blocks 20 m apart, 30° inflow), the raw loop's ψ falls to zero in one cell where the active canyon ends. Its updraft therefore doubles each time the grid spacing halves. Peak absolute vertical increments before projection, in m/s:

| Grid spacing | Raw skew | 2× | 1× |
|---|---:|---:|---:|
| 2 m | 3.66 | 2.73 | 1.37 |
| 1 m | 7.48 | 2.68 | 1.34 |
| 0.5 m | 14.99 | 2.64 | 1.32 |

Under perpendicular inflow the peak stayed at 1.69 m/s. This shows lower grid sensitivity, not the correct updraft strength. See the [refinement measurements](../dtcc-sim-comparison/SMOOTH_VORTEX.md#why-the-peak-grew-on-finer-grids).

In the flat LOD1 demo, the 1× limit changed 16,212 of 102,620 edge potentials. Vertical faces with an added |w| above 2 m/s fell from 1,098 (raw) to 13 (2×) to 3 (1×). Solved cells differing from the matching Off run by more than 2 m/s fell from 1,055 to 10 to 2. The domain maximum stays near 9.21 m/s even with circulation disabled. That peak needs a separate attribution.

## Phase 1: integrate both settings

**Status 2026-12-18:** integrated; bit-identical to the prototype on the street, the phase 0 cases and AIJ. Comfort product check done (no rims or streaks; 6.7 % class change, mostly calmer). Memory +240–340 MiB per worker on 1 m grids; serial and OpenMP bit-identical. Cancellation inside the module is deferred until it is shown to be needed. Phase 1 is closed. See [SKEWED_VORTEX_PHASE1_RESULTS.md](SKEWED_VORTEX_PHASE1_RESULTS.md).

Integrate `canyon_vortex` and `along_street_projection` together. Both default to `legacy`. Every combination is built and tested, because the gate compares them.

The primary parity target is **signed skew 1×**. The secondary targets are original skew 1× and signed legacy. Each is checked on:

- the ideal street;
- the AIJ records;
- the demo;
- the phase 0 reference cases (section 4).

### 1. Preserve the reference and define the interface

Freeze the control and candidate outputs before changing the source:

- Keep the comparison build pinned to its original revision, so the temporary source patches never run on an already integrated solver.
- Retain the case identifier, grid, profile, compiler, solver settings, masks, face traces and AIJ probe IDs.
- Keep small deterministic fixtures in the test suite and the large fields in the comparison workspace. That includes the phase 0 `qes.npz` files and dtcc-sim samples.

Add two optional named selections to [Parameterizations](../src/dtcc_qes/parameterizations.py). Both default to `legacy`, including for older payloads.

- **`canyon_vortex`:** `legacy` or `closed_loop_v1`. Record the amplitude 0.25, g(η) = η(1 − η²) and the 1× bound in its docstring, with their provenance in the comparison study.
- **`along_street_projection`:** `legacy` or `signed`. For a unit tangent **t**, reference vector **U** and positive height factor f, `signed` writes f(**U**·**t**)**t**. The current code takes `abs()` of a quantity that is always −|sin θ| (`StreetCanyon.cpp:490`), so `legacy` reverses the flow. Flipping the tangent basis must leave the vector unchanged, as in the [mirrored sign tests](../dtcc-sim-comparison/SIGN_CHECK.md). Keep the height factor and the reference magnitude unchanged: phase 0 gives no reason to attenuate them.

Keep raw, 2× and Off as controls in the validation harness. Disabling the whole canyon also removes the tangent, so it cannot stand in for Off.

Keep `street_canyon=1` as the existing canyon search. Native flag 2 is taken by `streetCanyonModified`, although Python and `model_inputs.cpp` cap the flag at 1. Supported combinations for the first release:

- flat ground, stair-step solids, uniform or stretched layers;
- the current Python package on wake=2: tall zone, edge diffusion keep and district background. This is what the prototype ran with (its traces use the `tall_buildings` frame as base). Also the reference model `REFERENCE_PARAMETERIZATIONS`, which the AIJ controls use;
- no `wake_blend`.

Reject the following explicitly, with the same messages in Python and native code:

- **`canyon_end_fade`.** It blends horizontal velocities with the earlier field, which means something different from limiting ψ.
- **Research canyon models:** JoinedV1 and `research_aligned_canyon`.
- **`wake=3`.**
- **Any terrain.** H = `z_face[k_ref]` and η = `z_face[k]/H` are absolute heights. Over terrain they must become heights above local ground before the model can be supported.

Both selections apply only inside canyons the existing search finds, so the obliquity limit of phase 5 applies to both. Also record canyons with H/W above 2 as an untested regime. The search admits streets with H/s ≥ 0.65 (`StreetCanyon.cpp:318`). That suits a single skimming vortex, but deep canyons develop stacked vortices.

Carry both selections through:

- Python validation, serialization, `_apply` and `_from_model`;
- the [bindings](../src/cpp/bindings.cpp), [ModelSettings](../src/qes_core/dtcc/api/wind_config.h), [input conversion](../src/qes_core/dtcc/model_inputs.cpp) and [native flags](../src/qes_core/winds/WindModelInputs.h);
- the [result metadata](../src/dtcc_qes/_assembly.py) and benchmark identities, together with the model revision.

Use typed settings on prepared models. Remove the prototype's environment variables, temporary headers and audit files.

### 2. Collect potential during the existing canyon search

Keep the current [street search and face selection](../src/qes_core/winds/StreetCanyon.cpp#L488), including roof sampling, reversals, coverage, flags and building order. The building loop is serial, so collection is deterministic. Preserve the legacy branches of both selections exactly.

The tangent selection changes only the along-street magnitude's sign. It applies to the legacy writes and to the new vortex alike.

For the new vortex, write only the tangent on the selected horizontal faces. **Write zero on the eligible legacy vertical faces** instead of skipping them, because skipping would leave earlier wake or cavity velocities in place. Keep all cell labels and solid guards. Record a candidate on each horizontal face's lower edge, keyed by component and face index. The last qualifying write wins, including zero values.

Use the [tested definitions](../dtcc-sim-comparison/mass_vortex.py):

- H: the height of the lower face of the roof reference cell;
- s: the street width;
- r: the fractional distance across the gap;
- η: the edge height divided by H;
- U: the signed x or y component of the existing cross-street reference vector. Take that vector from the current cross-wind magnitude and oriented cross direction before the legacy writes are suppressed.

For each horizontal component,

**ψ = 0.25 U min(H, s) max(0, 4r(1 − r)) η(1 − η²)**.

ψ has units of m²/s, and its vertical difference gives the horizontal increment. In a continuous uniform street the horizontal increment reverses at H/√3 ≈ 0.577H. Validate finite inputs, positive lengths and valid edge heights before collecting candidates.

### 3. Complete the loops after the other building models

Add a small native circulation module to [qeswindscore](../src/qes_core/CMakeLists.txt). Keep scratch data local to the current condition and worker. Pass the collector through the canyon stage and clear it on success, exception or cancellation. Never cache wind-dependent potentials in the shared Poisson operator.

Call the module once in [wind_runner.cpp](../src/qes_core/dtcc/wind_runner.cpp#L539), the only caller of `applyParametrizations`. Place it immediately after that call, before layer extraction, wake packaging and projection. The [current sequence](../src/qes_core/winds/WINDSGeneralData.cpp#L568) runs from canyon through sidewall, rooftop, solid masking, edge diffusion and tall buildings. An earlier insertion risks a later stage overwriting one face of a closed loop, and a later one would bypass solver diagnostics.

1. **Filter first.** Require:
   - the paired lower and upper horizontal writes;
   - four fluid cells, with every connecting face open in the prepared stencil;
   - the ghost and outer-boundary exclusions of the [reference curl](../dtcc-sim-comparison/experimental_curl.h).

   Use the immutable geometry mask, and drop an invalid loop as a whole.
2. **Limit the potential.** With M = 0.25 |U| min(H, s) and g = η(1 − η²), the horizontal slope bound is 4Mg/s and the vertical bound 2M/H. These are the profile's own largest slopes, at the walls and at the roof, so 1× never cuts the profile itself. Follow the [reference limiter](../dtcc-sim-comparison/smooth_edges.h) independently in the x–z and y–z planes:
   - A missing neighbour imposes zero one step away.
   - Opposing signs impose zero halfway.
   - Same-sign neighbours use the larger local bound times the physical distance.

   Propagate the upper bounds by multi-source shortest paths, which amounts to a weighted distance transform from the edge of the active set. Preserve signs, never increase a magnitude, and use the actual layer thicknesses. The two components can add on the same vertical face, so 1× does not cap the total vertical speed.
3. **Add the discrete curl.** For each surviving loop:
   - on the horizontal faces, apply +ψ/Δz below and −ψ/Δz above;
   - on the vertical pair, apply −ψ/Δx on the low-index side and +ψ/Δx on the high side (Δy for a y–z loop).

   Accumulate shared-face contributions in double precision in a deterministic order and round once per face. Do not clip velocities after assembly.
4. **Project normally.** Run the existing full-domain solve for both volume and plane requests. Leave the Poisson coefficients, stopping rules, turbulence and output interpolation unchanged.

### 4. Verify integration before optimizing

Add an opt-in trace frame between the final building stage and projection. Check the stored increments against the [mass diagnostic stencil](../src/qes_core/solver/mass_diagnostics.h). Record eligible and limited loop counts, affected faces, peak and high-percentile increments, exceedance counts and maximum incremental divergence. Track the total solved wind separately.

| Check | Acceptance evidence |
|---|---|
| Compatibility | Old payloads and omitted fields keep legacy physics. Legacy fields, flags and probes match on the same deterministic build. Unaffected A and B do not change. Invalid combinations, including terrain, are rejected consistently in Python and native code |
| Tangent | Mirrored street pairs give mirrored fields. Flipping the face order leaves the along-street vector unchanged. At 0° obliquity the two tangent settings match |
| Local conservation | A single loop, overlapping loops, holes, sign changes, masked faces and uneven layers. No solid or exterior flux. Below 10⁻⁵ s⁻¹ on the tested grids |
| Ideal street | ±30° and 0° at 1 m, and the refinement series at 2, 1 and 0.5 m. Matches centre profiles, roof and floor closure, and the 1× peaks. Solved minus Off matches the injected increment within 0.001 m/s |
| Phase 0 parity | `reference_check.py` on the integrated build, for each of the four settings combinations, reproduces the prototype's median directions within 1° in every region and height, and the same robust verdicts |
| Linearity in U | Every ψ, every slope bound and the signed tangent scale with \|U\|, so the solved field must scale with the inflow speed. Comfort statistics rely on one solve per direction |
| Real geometry | The demo planes match the prototype on the original masks: direction measures first, then westward fractions and wall-relative components. Report any new maxima outside the gaps |
| Comfort product | Demo comfort map and gust gradient (`fixed_8m`), legacy against the package. Look for rims or streaks at street ends, as in the wake-edge investigation |
| Solver lifecycle | Repeated and reversed direction order on a prepared model, cloned workers, failure followed by retry, serial and OpenMP, plane and volume output, each precision and solver path, turbulence on and off. No carry-over and no change to the shared stencil |
| Cost | Time and peak memory per worker on the demo, D at 1 m and dense E. Collection, graph limiting and accumulation timed separately. Cancellation during long traversals. No new grid-sized allocation on the legacy path |

## Phase 2: explain the Case D 45° loss

**Status 2026-12-18: done, mostly (a).** The loss sits in 8 probes in two detected street canyons (buildings 41/32 and 42/34), where the signed tangent reverses the legacy along-street flow. It reproduces the pattern across these probes (r −0.14 → 0.65) but is 36 % too fast. Four of the five changed hits and about 80 % of the correlation drop come from them. No evidence for (b). The canyons sit 1–1.5 m inside the search reach, but the phase 5 rule would keep them. An along-street attenuation is now a candidate third setting with a literature constant; it is not part of the package. Phase 3 proceeds. See [SKEWED_VORTEX_PHASE2_RESULTS.md](SKEWED_VORTEX_PHASE2_RESULTS.md).

This phase can run in parallel with phase 1 on the prototype build. It must finish before phase 3 interprets the gate.

The signed tangent lowers the Case D 45° thermistor score: hit rate 0.439 → 0.394, R 0.57 → 0.51. The loss appears with every circulation, so it comes from the tangent.

1. **Map the canyons per probe.** For each Case D 45° probe, record whether a canyon cell covers it, with which tangent sign, and how close that canyon is to the detection limit. Use the canyon decision trace (`_solve_trace` with `canyon_buildings`): its incident event gives Lr, and the search events give the distance to the facing wall. Phase 0 found detection marginal near 30°: Lr 23.7 m against 23.1 m in the ideal street.
2. **Classify each probe that changed.** Use the measured direction where the data has one, otherwise the measured speed change.
   - **(a) Inside a detected canyon, measured direction agrees with signed:** the loss is a speed effect.
   - **(b) Inside a detected canyon, measured direction agrees with legacy:** evidence against the tangent at that geometry.
   - **(c) On the detection boundary, or outside canyons and affected only through the solve:** a detection or coverage effect.
3. **Decide before phase 3.**
   - **Mostly (a):** an along-street attenuation becomes a candidate, as a third setting with its own gate. It uses a canopy-type profile whose constant is taken from the literature and declared before scoring. It is not part of this package.
   - **Mostly (b):** stop. Report the result, and revise this plan before any gate.
   - **Mostly (c):** carry the finding into phase 5, and continue to phase 3.

Publish the per-probe table with the results.

## Phase 3: gate the package for the default

**Status 2026-12-19: done, the package fails.** No arm harms any gated score at either spacing, but the package shows no benefit: mean development Δq −0.004 [−0.012, +0.003] at 2 m and −0.011 [−0.020, −0.002] at 1 m. The signed tangent costs the benefit (D 45°, and E slightly faster); the circulation improves held-out C (1H q +0.06, R +0.04 at both spacings) but is never a candidate alone. Signed + legacy fails the same rule, so the fallback does not apply. The default stays legacy; phase 4 does not start. The next step is your decision. See [SKEWED_VORTEX_PHASE3_RESULTS.md](SKEWED_VORTEX_PHASE3_RESULTS.md).

**Along-street slowdown, reviewed 2026-12-19:** not supported where QES applies canyons. The CFD-validated in-canyon profile (Wang / Maison et al. 2022) adds no slowdown for wind 45° or more from the street axis, and every detected AIJ canyon is at 45° or more (D 45° exactly). The simple exponential (a = 0.5 H/W) would help D 45° but is wrong in that regime. Recommendation: no third setting now; the better profile is parked for phase 5. See [ALONG_STREET_PROFILE_PLAN.md](ALONG_STREET_PROFILE_PLAN.md).

**D 45° excess diagnosed 2026-12-19:** the loss is mostly made by the thermistor operator's constant floor (0.0667 U_H², local values −0.01 to 0.19, about 0 at the narrow-street probes), which lifts production's near-zero, wrong-direction speeds (mean 0.126) to hits. On raw mean speed the package would pass the benefit at both spacings (Δq +0.014 / +0.012); on √(|U|² + 2k) it is level. The declared verdict stands. The real defect at these probes is the missing slowdown in streets nearly parallel to the wind (QES 2.2× at 0°, 1.6× at 22.5°, no canyon detected), which belongs to phase 5. See [CASE_D45_EXCESS_DIAGNOSIS.md](CASE_D45_EXCESS_DIAGNOSIS.md).

Repeat the converged AIJ campaign on the integrated build. Expand A–E to **both** 1 m and 2 m, with all 16 directions in both E states. Run four arms:

- production (legacy, legacy);
- **the package (signed, closed_loop_v1);**
- signed + legacy;
- original + closed_loop_v1.

Apply the [repository gates](validation.md#acceptance-gates-for-model-changes) to speed, turbulence-sensitive quantities and windy tails.

- **A default requires the package to show no gated harm and a development benefit interval above zero at each resolution.**
- Publish held-out C, Case D angles and component signs per probe (including probe 15, the 0° split-fibre speed loss and the phase 2 table), the integrated phase 0 verdicts, comfort-map rims, runtime and memory.
- The two partial arms attribute any harm. If the package fails because of the circulation, signed + legacy may become a default candidate in its own right, after its own full gate. Original + closed_loop_v1 is never a default candidate (phase 0).

### Campaign declared 2026-12-19, before any run

- **Build and settings.** The integrated build (native identity `457d79f0…`) on the current default model (tall zone, district background, edge diffusion with keep, fixed_8m turbulence). Converged settings as in phases 1 and 2: velocity stop rule, grid relaxation, cap 20,000 iterations. Per arm and spacing: A, B, C (3 heights × 3 directions), D (3 angles) and E (16 directions in each state), 46 runs. Four arms at 2 m and 1 m: 368 runs. A run that does not converge stops the campaign; it is not scored.
- **Control:** production (legacy, legacy). Each arm is judged against it at each spacing with the [revised gates](validation.md#acceptance-gates-for-model-changes) (`validation/aij/gates.py`), margins unchanged: paired bootstrap over probes, 2,000 resamples, fixed seed; harm only where the interval excludes zero in the harmful direction and the change exceeds the margin.
- **Gated rows.**
  - Mean speed: every K row as its instrument reads it (thermistor rows through H(|U|)): A, B, C at 3 heights, D thermistor, D split fibre, E before and after. Scores q, R, |bias|.
  - Turbulence-sensitive: the √(|U|² + 2k) rows of C, D and E, and k for A and B. Scores q, R, |bias|.
  - Windy tails: D thermistor and E before and after, both the instrument K row and the √(|U|² + 2k) row. Scores: underprediction and the share more than 20 % too slow.
  - Held-out A, B and C: harm only. D and E: harm, plus the benefit at each spacing: the mean Δq over D thermistor, E before and E after (instrument K rows) has an interval above zero, and the mean Δ|bias| is not harm.
  - A score whose interval is wider than its margin is reported, not gated. Significant ones are flagged.
- **Reported, not gated:**
  - Case D 0° split-fibre direction per probe (a hit is an angle error of at most 30°), and the sign of u and v per probe where the measured component is at least 0.05 U_H.
  - Case D hits per angle; held-out C per height.
  - Comparisons bitwise identical to production (A and B have no canyons and should not change).
  - Run time and peak memory per run.
- **Decision.** The package goes to phase 4 if it shows no harm and passes the benefit at both spacings. Otherwise the partial arms, scored by the same rules, attribute the harm. No constant is chosen on these results. The along-street attenuation from phase 2 is not part of this campaign.
- Script: `dtcc-sim-comparison/package_gate.py`. Output: `dtcc-sim-comparison/output/package-gate/`.

## Phase 4: default package and re-qualification

Fold whatever passes into the default package in one campaign. Mark the new settings unqualified under the [adaptive pedestrian policy](../src/qes_core/dtcc/pedestrian_policy.cpp) until then, and protect the [research canyon contract](../src/qes_core/dtcc/api/canyon_contract.h).

The [build identity](../CMakeLists.txt) hashes native sources, so re-qualify with `check_policy_compatibility.py` on develop rather than replacing the expected hash. If any integration check fails, keep `legacy` and use the first trace stage that differs to locate the regression.

## Phase 5: canyon detection independent of the wake length

This is a separate track. It changes which cells receive any canyon model, so it starts from the phase 4 default and has its own gate. Step 1 needs only QES and can run at any time.

**The defect.** `PolyBuilding::streetCanyon` searches for the facing wall only up to the upwind building's wake length Lr ([`PolygonWake.cpp:87`](../src/qes_core/winds/PolygonWake.cpp#L87)), measured along the wind.

- For long blocks, Lr falls with obliquity, while the distance to the wall along the wind grows as W/cos θ. Detection therefore switches off abruptly: just above 30° for the ideal street (Lr 14.8 m against 28.3 m at 45°).
- In the demo, the three southeast gaps get no canyon at 225° or 292.5°, but they do at 270°. Adjacent comfort-map directions thus get different physics in the same street.
- Where detection fails, dtcc-sim still shows canyon flow. QES has a median direction error of 21–32° at pedestrian height there, 64–82 % along-street sign agreement, and almost no return flow.

The steps:

1. **Measure coverage.** For the demo's 16 directions, record per gap whether a canyon is applied, with Lr and the along-wind distance to the facing wall. Do the same for the AIJ cases. Also check how the street width s that enters ψ and r is measured at obliquity: the search measures it along the wind. **Done 2026-12-18:** see the [coverage results](CANYON_COVERAGE_RESULTS.md). The demo gaps get a canyon in only 2 of 16 directions. A second along-wind threshold, the shorter-downstream rule (z/s < 0.65), also switches canyons off, so step 2 must cover both rules. Case D has canyons at 0° and 45° but not at 22.5°.
2. **Declare the search limit before scoring.** The preferred option adds no constant. Compare the facing wall's distance measured **perpendicular to the face** with the wake length **evaluated for perpendicular incidence**. That leaves perpendicular cases unchanged, including the AIJ geometry validated so far, and removes only the obliquity dependence. The alternative is a regime bound on H/W from the literature (Oke 1988), declared with its source. Choose one and record it in this plan before any run.
3. **Add held-out dtcc-sim cases** before scoring: demo 247.5° and 202.5°, and street +37.5° (just past the current limit), each on two meshes. Development cases are street +45° and the demo at 225° and 292.5°.
4. **Score and gate.**
   - **dtcc-sim:** robust direction gains in the newly covered gaps with no robust loss elsewhere, on the development and the held-out cases, using the thresholds declared above.
   - **AIJ:** the phase 3 gates, against the phase 4 default.

### Phase 5 declared 2026-12-19, before any run

Phase 3 failed, so there is no phase 4 default; the control is production. The [Case D 45° diagnosis](CASE_D45_EXCESS_DIAGNOSIS.md) widened the scope. QES's largest canyon error on the AIJ data is in streets **nearly parallel** to the wind (D 0°: 2.2× the thermistors, D 22.5°: 1.6×), where no canyon is detected. The step 2 rule above cannot reach those streets: the search starts only from faces turned away from the wind and marches along the wind, which never meets the facing wall when the wind runs along the street. Phase 5 therefore replaces the search geometry and adds the along-street profile, as one package.

**Settings** (opt-in; defaults `legacy`; unqualified under the adaptive pedestrian policy; added to the research canyon contract):

- `Parameterizations(canyon_search = "legacy" | "street_axis_v1")`;
- `Parameterizations(along_street_profile = "legacy" | "mw_v1")`, as specified in [ALONG_STREET_PROFILE_PLAN.md](ALONG_STREET_PROFILE_PLAN.md#if-u_mw-is-built-later-phase-5), with W⊥ taken directly from the search below.

**`street_axis_v1`, the search** (step 2, the preferred option above, extended to parallel wind):

1. **Faces:** every face whose outward normal n is at most 90° from the wind (legacy: strictly less than 90°). Faces exactly parallel to the wind qualify from both sides of the street.
2. **Search line:** along n, not along the wind, sampled along the face as now.
3. **Reach:** the wake length for perpendicular incidence on that face, Lr⊥: the existing `wakeLength` formula, clamps and tall-building branch, with the face length as width and the building's depth along n as length. No new constant. On a rectangular block with the wind normal to the face, Lr⊥ equals the legacy Lr.
4. **Width:** W⊥, the distance along n to the facing wall; the facing-face match and its angle tolerance are unchanged. The shorter-downstream rule (z/s < 0.65) uses W⊥. The cell height z in that rule is kept as written; whether it should be the building height stays open (coverage results).
5. **Projection:** the along-street component is signed (the phase 1 `signed` projection is implied). The legacy reversal comes from the along-wind search and has no meaning here.
6. **Cells written:** the street footprint in front of the face, from the first fluid cell to the facing wall along n. The reference cell is the midpoint of that line, one cell above the canyon top, as now.
7. **Perpendicular wind:** canyon flags are identical to legacy and velocities agree to float rounding on rectangular blocks (test, street case at 0°).
8. **Parallel wind:** cells reached from both walls receive the same along-street value, and the cross-street part is zero. Building order decides the last writer, and the result does not depend on it.

**Mechanism checks, before any score:**

- Coverage per gap and direction on the demo (16 directions) and per probe on the AIJ cases, as in step 1. Expected: the demo's three gaps covered in every direction where a facing wall lies within Lr⊥; D covered at 0°, 22.5° and 45°.
- A trace at the 8 Case D probes of φ, W⊥, H, U_H and the profile factor at 0°, 22.5° and 45°, against the along-street speeds the diagnosis computed (0.31, 0.40, 0.39 U_H). A difference larger than 0.02 U_H is a bug to explain before any campaign.
- Legacy stays bit-identical with both settings at `legacy` (CTest and the phase 1 fixtures).

**Arms**, each against production on the same probes:

| Arm | `canyon_search` | `along_street_profile` | Role |
|---|---|---|---|
| production | legacy | legacy | control |
| **phase 5 package** | street_axis_v1 | mw_v1 | default candidate |
| search only | street_axis_v1 | legacy | attribution |
| profile only | legacy | mw_v1 | attribution; never a default (it changes almost nothing; every detected AIJ canyon has φ ≥ 45°) |

All arms keep `canyon_vortex = legacy`, since the circulation did not pass phase 3.

**dtcc-sim** (direction trusted, speed reported):

- Development: street 0°, +15°, ±30°, +45°; demo 225°, 270°, 292.5°.
- Held out: demo 247.5°, 202.5° and 337.5° on 12.5 m and 6.25 m meshes; street +37.5° and +67.5° on 6.25 m and 4.4 m. These are now in `reference_cases.py` and need dtcc-sim runs. Demo 337.5° and street +67.5° are nearly parallel to the street; the step 2 rule could not have covered them.
- The rule: robust direction gains in newly covered gaps and no robust direction loss anywhere, by the phase 0 thresholds (including the 2° / 2 pp minimum effect), on development and held-out cases.

**AIJ:** the phase 3 campaign as declared there (368 runs, 2 m and 1 m, converged settings), with these arms. Gates are unchanged, plus the operator check declared on 2026-12-19 (`gates.operator_check`). An operator-dependent verdict is referred with both views. The package is a default candidate if it shows no harm and passes the benefit at both spacings, and the dtcc-sim rule holds. Also reported:

- D per angle and the 8 narrow-street probes per angle;
- held-out C per height;
- E per direction;
- coverage, cost and memory.

No constant is chosen or revised on any of these results.

**Status 2026-12-19: implemented, mechanism checks pass, nothing scored.** Native identity `b4e6779b`.
- Legacy is bit-identical.
- With the wind normal to the street, the new search equals the legacy search: identical flags, velocities within 2.2e-5 m/s.
- The profile matches the formula to 2e-8.
- At the 8 Case D probes it writes 0.310 / 0.407 / 0.392 U_H, against 0.308 / 0.404 / 0.389 from the diagnosis.
- Coverage: D at all angles, C at all angles, and the demo gaps in all 16 directions.

Two points were settled by the checks, before any score:
- The profile takes W and H from the building geometry (the wall-to-wall distance normal to the face and the lower roof), not from the search's s and the rasterized canyon top, which gave 8 m and 11 m for D's 10 m × 10 m street.
- Faces within 0.01° of normal incidence keep the wind frame, which makes the identity exact.

See [SKEWED_VORTEX_PHASE5_IMPLEMENTATION.md](SKEWED_VORTEX_PHASE5_IMPLEMENTATION.md). Next: the held-out dtcc-sim runs, then the AIJ campaign.

**AIJ campaign 2026-12-19: the package fails.** All 368 runs converged.
- Harm on held-out C (0H |bias|, both spacings).
- The development benefit fails: Δq −0.010 at 2 m, −0.021 [−0.039, −0.003] at 1 m. The operator check finds the verdicts consistent.
- The search causes it. Canyon flow at oblique and parallel angles overwrites slower wake flow, so E and C get faster.
- The profile takes back part of that. D 0° narrow streets: 0.654 → 0.483 U_H, against about 0.3 measured.

Production stays the default; the settings stay opt-in. The dtcc-sim held-out runs are not needed for this decision. See [SKEWED_VORTEX_PHASE5_RESULTS.md](SKEWED_VORTEX_PHASE5_RESULTS.md).

## Phase 5b: the along-street profile as an upper bound

### Declared 2026-12-20, before any implementation or run

**Why.** Phase 5 failed because its canyon model *replaced* the field in the new canyons it found. At oblique and parallel angles the wake model had written slower, sheltered flow there, and the canyon formula wrote faster flow over it (E: +0.056 U_H at newly covered probes; C faster across the array; see [results](SKEWED_VORTEX_PHASE5_RESULTS.md)). Phase 5b keeps the street-axis search but lets it only **slow** the along-street flow that is already there. This design was conceived after seeing phase 5's results, including held-out C. That is why it gets a new held-out source.

**Setting.** `along_street_profile = "mw_cap_v1"` (native code 2). It requires `canyon_search = "street_axis_v1"`, has the same other restrictions as phase 5, is unqualified under the adaptive policy and is outside the research contract.

**Rule.** The canyon stage runs in two passes over all buildings.

1. **Legacy pass.** The legacy search with the legacy profile and the user's `along_street_projection` and `canyon_vortex`, exactly as production. Every face it writes is marked.
2. **Bound pass.** The `street_axis_v1` search, with the same faces, reach, frames and geometric W and H as phase 5. On every horizontal face in a qualified street footprint that the legacy pass did not write, it:
   - takes the field as it stood after the legacy pass (a snapshot, so the result does not depend on building order). On a u face the v component is the mean of the four neighbouring v faces, and the reverse on a v face;
   - splits it into along-street a and cross-street c parts, with t the street axis;
   - writes a' = sign(a) · min(|a|, B), where B = U_ref · |cos φ| · F_mw(z; H, W, φ), and keeps c. U_ref, φ, H, W and F_mw are as in phase 5;
   - where two search lines cover the same face, keeps the smaller |a'|.

   It writes no w, no vortex and no cell flag.

**Properties, checked before any score:**

- Production is unchanged wherever the legacy search applies, and bit-identical where the bound pass changes nothing: the idealized street at 0°, and A and B.
- The bound pass never raises the speed at a face, judged on the face's vector (its own component plus the averaged transverse one): after ≤ before at every candidate, traced. On a street aligned with the grid the stored component itself never grows. On an oblique street it can, because only the vector is bounded. (Clarified 2026-12-20, during implementation and before any run.)
- At the 8 Case D narrow-street probes at 0°, where legacy finds no canyon, the written along-street speed is at most the phase 5 values (0.31 U_H at 2 m). At 45° the field there is production's.
- Legacy and phase 5 settings stay bit-identical (fixtures, CTest).

**Held-out sources:**

| Source | Role | Status |
|---|---|---|
| **CEDVAL-LES Michelstadt** (Hamburg EWTL wind tunnel, 1:225; an idealized central-European city of block buildings with courtyards, roofs 15–24 m; velocities in street canyons and near the ground) | **Primary held-out:** speed and direction, never used for design | Needs the data (password from the lab, and the COST ES1006 Data Policy Agreement for the Michelstadt set) and a harness. See the [harness plan](MICHELSTADT_HARNESS_PLAN.md). |
| dtcc-sim held-out cases (demo 247.5°, 202.5°, 337.5°; street +37.5°, +67.5°; two meshes each) | Held out for direction (phase 0 rule) | Need your runs |
| AIJ C | Harm only, with this caveat: phase 5 showed C's response to canyon flow at oblique angles before this design was made | Ready |
| AIJ A, B | Harm only (no canyons: expected identical) | Ready |
| AIJ D, E | Development: harm and benefit | Ready |

**Arms** (AIJ, the phase 3 campaign: 2 m and 1 m, converged):

- production (control);
- **bound** (`street_axis_v1` + `mw_cap_v1`, the candidate).

The phase 5 package is not rerun; its records stand.

**Decision.** The bound is a default candidate only if all of the following hold:

- AIJ: no harm on A–E; the development benefit passes at both spacings; operator-dependent verdicts are referred.
- dtcc-sim held out: no robust direction loss.
- Michelstadt: no harm on speed (q, R, |bias| with the AIJ margins, paired bootstrap over points) and no loss of direction hits (≤ 30°).

If the Michelstadt data cannot be obtained, the bound can be offered only as an opt-in setting, not as a default. No constant is chosen or revised on any of these results.

**Status 2026-12-20: implemented, mechanism checks pass, nothing scored.**
- The bound is bit-identical to production with the wind normal to the street.
- With the wind along the street it equals phase 5.
- On Case D the face-vector speed never rises, beyond float rounding.
- D 0° narrow streets: 0.575 → 0.310 U_H (written).
- Cost is about +3 %.

See [SKEWED_VORTEX_PHASE5B_IMPLEMENTATION.md](SKEWED_VORTEX_PHASE5B_IMPLEMENTATION.md) and the [Michelstadt harness plan](MICHELSTADT_HARNESS_PLAN.md).

**AIJ campaign 2026-12-20: FAIL under the declared rules.** All 184 runs converged.
- Harm: held-out C-2H pooled |bias|, +0.038 at both spacings.
- Benefit: fails at 2 m; at 1 m it is operator-dependent.
- What improved:
  - C 0° over-speed: 2H +0.148 → +0.041.
  - C q and R at every height (R 2H +0.076).
  - D 0°: 30 → 34 hits; narrow streets 0.654 → 0.508.
  - E unchanged.
- Cause of the harm: the pooled |bias| rewards production's cancellation between 0° over-speed and 45° under-speed. Per angle, C's mean |bias| improves at every height.
- Production stays the default.
- Gate change, decided 2026-12-20 and forward only: future gates judge |bias| per direction, with the pooled view referred. Under that gate, these runs show no harm, but the benefit still fails at 2 m.

See [SKEWED_VORTEX_PHASE5B_RESULTS.md](SKEWED_VORTEX_PHASE5B_RESULTS.md).

## Phase 5c: the signed tangent with the bound

### Declared 2026-12-20, before any run

**Why.** The dtcc-sim rerun ([DTCC_SIM_RERUN_RESULTS.md](DTCC_SIM_RERUN_RESULTS.md)) shows:

- the signed tangent fixes the reversed along-street flow in the canyons production finds;
- the phase 5b bound caps the along-street over-speed in the streets production does not treat, without turning the flow.

The bound's first pass keeps the user's `along_street_projection`, so the two can run together. This combination was chosen after seeing the AIJ results of phases 3, 5 and 5b and the dtcc-sim rerun. None of those cases is held out for it.

**Settings.** `along_street_projection="signed"`, `canyon_search="street_axis_v1"`, `along_street_profile="mw_cap_v1"`, `canyon_vortex="legacy"`. There is no new code and no new constant.

**Mechanism checks, before any score:**

- With the wind normal to the street (idealized street, 270°) the combination is bit-identical to `signed` alone. The bound finds nothing to cap there.
- With the wind along the street (180°) it is bit-identical to the bound alone. No legacy canyon exists there, so the signed tangent has nothing to act on.

**Arms.** All runs use the converged settings, at 2 m and 1 m.

**AIJ arms** (the phase 3 campaign, with the gates as they stand now: |bias| per direction with the pooled view referred, and the operator check):

- production (control);
- **signed + bound** (the candidate);
- signed alone (attribution only; phase 3 judged it on an older build and the old gate).

**dtcc-sim:**

- the 8 cases of the rerun, for direction, as development;
- the 10 held-out cases once they have been run.

**Decision.** Signed + bound is a default candidate only if all of these hold:

1. AIJ shows no harm on A–E under the current gate.
2. The development benefit passes at both spacings. Operator-dependent and bias-view-dependent verdicts are referred.
3. The direction on the 8 dtcc-sim cases has no robust loss against production in more than 5 % of the resolved cells.
4. The 10 held-out dtcc-sim cases show no robust direction loss.
5. Michelstadt shows no harm.

Items 4 and 5 are open until their data exists. Without them, the combination can be offered only as opt-in. No constant is chosen or revised on these results.

**Result 2026-12-20: not a default candidate.**
- Item 1 passes: no AIJ harm.
- Item 2 fails: development Δq −0.002 at 2 m, −0.006 at 1 m.
- Item 3 passes: dtcc-sim 264 better, 2 worse.
- Items 4 and 5 are open.

It stays opt-in. See [SKEWED_VORTEX_PHASE5C_RESULTS.md](SKEWED_VORTEX_PHASE5C_RESULTS.md).

## Changes from revision 3 (2026-12-19)

- Added phase 5c (2026-12-20): the signed tangent with the phase 5b bound, declared before any run.

- Added phase 5b (2026-12-20): the along-street profile as an upper bound on the existing field, with CEDVAL-LES Michelstadt as the primary held-out source. Declared before implementation.

- Recorded phase 3: no harm, no benefit; production stays the default.
- Reviewed the along-street slowdown against the literature and parked the Wang / Maison profile for phase 5.
- Diagnosed the D 45° loss as a thermistor-floor effect on top of a parallel-street over-speed. Added the operator check to the gates.
- Widened phase 5 to detection at all wind angles (`street_axis_v1`) plus the along-street profile (`mw_v1`). Declared its search, arms, mechanism checks and held-out dtcc-sim cases before any run.

## Changes from revision 2

- Ran phase 0 and recorded the results. The signed tangent passed wherever the canyon is applied.
- You accepted the mirrored street −30° in place of the untestable demo-225 clause (2026-12-18).
- Made the tangent a co-candidate. Both settings are integrated in phase 1 and gated together as one package in phase 3. The circulation with the original tangent is no longer a default candidate, because it moves directions further from dtcc-sim than production in every canyon case.
- Moved the Case D 45° investigation before the gate (phase 2) and changed its first hypothesis. dtcc-sim shows no in-canyon deceleration near the ground, so the loss may come from canyon detection instead. The along-street attenuation is no longer planned. It returns only as its own setting if the probes call for it.
- Added phase 0 parity on the integrated build and a tangent check to phase 1.
- Added phase 5 for the canyon detection limit, with held-out dtcc-sim cases.
- Added a minimum effect of 2° or 2 pp to the robust verdict, and declared the scored dtcc-sim cases development data.
- Removed the 270° demo vector-RMSE table. Phase 0 supersedes it.
- Moved the phase 0 case matrix and thresholds to the [results](SKEWED_VORTEX_PHASE0_RESULTS.md) and the [case file](../dtcc-sim-comparison/reference_cases.py).

## Changes from revision 1

- Split the tangent from the circulation and added phase 0, the dtcc-sim reference check, with predeclared thresholds and decision rules. dtcc-sim judges direction, not speed. The 270° demo became a parity check instead of acceptance evidence.
- Added the held-out C result, the attribution of the D 45° loss to the tangent, the 0° split-fibre speed loss, and the finding that the legacy circulation is the main defect.
- Restated the case for 1× as a virtual wall without tuned parameters. Refinement alone does not separate 1× from 2×.
- Added guards for terrain, research canyon models and wake=3, a note on deep canyons, a named supported package, and tests for linearity, comfort maps and gust gradient.
- Renamed the setting `closed_loop_v1`.
