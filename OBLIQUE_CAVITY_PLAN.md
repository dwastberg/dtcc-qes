# Oblique lee cavity: plan

Revision 3, 2026-12-21. Approach D1 of [WIND_QUALITY_INVESTIGATION.md](WIND_QUALITY_INVESTIGATION.md).
Status: **revision 3, written 2026-12-21 at the user's request after the phase 2 re-score. Phase R1 is done (2026-12-21, committed 2202441; [docs/OBLIQUE_CAVITY_PHASE_R1_RESULTS.md](docs/OBLIQUE_CAVITY_PHASE_R1_RESULTS.md)) and every check passes, except that the cost budget still needs a timing on a quiet machine. Phase R2 was run on 2026-12-21; its results are appended to docs/OBLIQUE_CAVITY_PHASE2_RESULTS.md.
- E3 and E4 hold.
- E1 and E2 fail only through favourable projection coupling: demo 292.5°, 31 weak points, and two clean p90 tails.
- On the taller-neighbour stratum, gated is worse than both legacy and reflected_v1 (pooled 56° → 64–66°). Near a taller building the face angle does not predict the right direction, and the development faces sit at 21–24°, at the boundary.
- As information, phase 2's condition 3 fails for gated.
Phase 3a's 10 held-out runs were made, and phase 3 was scored on 2026-12-22 ([docs/OBLIQUE_CAVITY_PHASE3_RESULTS.md](docs/OBLIQUE_CAVITY_PHASE3_RESULTS.md)). The R1 cost was re-timed on a quiet machine first: −1 %, so it passes.
- The candidate passes all four conditions on both canyon settings. The clean-stratum median is robustly better in every held-out case.
- The gate test is INCONCLUSIVE: 129 weak points, below the floor of 300. So the gate rests on phase 2 alone. The thin held-out weak stratum favours `reflected_v1` (+19° pooled).
The user chose to run both settings on AIJ. Phase 4 was run on 2026-12-22 ([docs/OBLIQUE_CAVITY_PHASE4_RESULTS.md](docs/OBLIQUE_CAVITY_PHASE4_RESULTS.md)).
- Neither arm harms any gated row, and neither passes the AIJ benefit test.
- Gated has 5 flagged rows, reflected 8. Reflected's extra flags are held-out C-2H and D at 22.5°.
- Both lower D's 45° R from 0.57 to 0.46.
The D 45° loss was diagnosed on 2026-12-22 at the user's request ([docs/OBLIQUE_CAVITY_D45_DIAGNOSIS.md](docs/OBLIQUE_CAVITY_D45_DIAGNOSIS.md)).
- There is no bug.
- The loss is spread in roughly equal shares over four groups: the taller-neighbour stratum (5 probes, consistent with dtcc-sim), the rear-corner diagonals where the two lee faces' reflected flows collide at symmetric 45° (4), the clean stratum (2), and probes outside the cavity moved by the solve (6).
- No single fix recovers it.
On 2026-12-22 the user accepted the D 45° cost and made `reflected_gated_v1` the default. Phase 5 is in progress (see phase 5 below):
- the Python default package resolves `lee_cavity` to `reflected_gated_v1` with `wake=2`;
- the CHANGELOG, docs/validation.md and the validation reference and product definitions are updated;
- `reflected_v1` stays opt-in.
The comfort demo was regenerated (pinned window) and the original dtcc-sim comparison rerun with its figures ([docs/OBLIQUE_CAVITY_PHASE5_RESULTS.md](docs/OBLIQUE_CAVITY_PHASE5_RESULTS.md)).
Open: `pedestrian-v1` re-qualification. It needs a new numerical qualification and a native change to the policy's model scope, so it waits for the user's decision on scope.**

What is done:
- Phases 0, 0d, 1 and 2 are closed.
- `reflected_v1` is committed as an opt-in option (990cf24).
- Phase 2's declared verdict is PASS, but its weak-stratum condition passes only by pooling weight
  ([docs/OBLIQUE_CAVITY_PHASE2_RESULTS.md](docs/OBLIQUE_CAVITY_PHASE2_RESULTS.md)).

Revision 3 adds the candidate `reflected_gated_v1`: legacy on lee faces at ≤ 22.5°, reflected above. Phase 3 (held-out dtcc-sim) becomes its first real test. Everything new in revision 3 is declared before any gated code exists and before any held-out dtcc-sim run has been made. The changes are listed at the end.

## 1. Problem

The lee cavity is where QES's direction is most wrong:
- Wake cavities are 6–11 % of points but 19–40 % of the direction error against dtcc-sim (median 45–62°, p90 131–167°).
- Close to the wall the cavity's shape over height is wrong:

| Cavity points ≤ 12 m from a wall | Flow toward the wall: dtcc-sim | Flow toward the wall: QES | Flow along the wall: dtcc-sim | Flow along the wall: QES |
|---|---|---|---|---|
| 1.75 m | 41–46 % | 37–46 % | 40–53 % | 37–46 % |
| 5 m | 25–34 % | 32–43 % | 49–67 % | 37–47 % |
| 10 m | 7–15 % | 21–37 % | 33–72 % | 38–51 % |

**Speed.** AIJ Case D measures block cavities about twice as sheltered in the model as in reality, at every angle (CASE_D_PLAN.md, H2/H4). This plan does not address it (§7).

**What phase 0 established.** Phase 0 compared two cavity directions against dtcc-sim's stable flow direction, at QES cavity points within 12 m of an oblique lee face:
- the legacy direction: the reversed wind, −d;
- the reflected direction: −(d·n)n + (d·t)t.

| Regime (1.75 m and 5 m) | Share of stable points | Median direction error: legacy | Median direction error: reflected |
|---|---|---|---|
| No neighbour more than 1.5 × taller within 30 m, face angle > 22.5° | about 80 % | 78–90° | **18–29°** |
| No taller neighbour, face angle ≤ 22.5° | about 7 % | 50–57° | 53–60° (tie) |
| A neighbour more than 1.5 × taller within 30 m | about 13 % | 66–127° | 82–92° (both poor) |

**What phase 2 established** (after the solve, all seven development cases mesh-paired):

- **Clean stratum (face angle > 22.5°).** Reflection is right, and the projection keeps it:
  - pooled median 128° → 23°;
  - street +45°: 156° → 17°;
  - dtcc-sim runs along the wall in the wind's sense at 91–99 % of clean points.
- **Weak stratum (≤ 22.5°).** No development case has flow that the reflection reproduces:
  - **Demo 225° b2 and b10, and demo 270° b5's 28 m face.** dtcc-sim runs *against* the wind's along-face sense. Reflected is 50–80° worse there. Per case, the weak stratum is robustly worse at demo 225° (−27°) and demo 270° (−11°).
  - **Street +15°.** A cross-street vortex: toward the wall at 1.75–5 m, away from it at 10–14 m. Where flow runs along the face, it runs against the wind's sense slightly more often (17 %) than with it (6–12 %). Reflected is 11° less wrong, but both models are 55–75° off.
  - **The pooled pass came from street +15°'s weight**, 76 % of the pool. It did not come from the mechanism.
- **Taller-neighbour stratum.** Mixed: worse at demo 225° (−22°), better at demo 270° and 292.5°. Not robustly worse pooled.

**Literature.** Nelson et al. reproduce Snyder's (2005) wind-tunnel vectors for a wide building at 45°: the flow runs along the lee face toward the trailing corner, close to the reflected wind. They also note that the Röckle cavity is "far too large for wide buildings under oblique winds". No source gives a threshold in angle or face length. The 22.5° boundary below is therefore not from the literature. It is the stratum boundary that phase 0 chose from its data, which revision 2 fixed before phase 2 (§4).

## 2. What the code does now

`PolyBuilding::applyWake` (`src/qes_core/winds/PolygonWake.cpp`), `wake=2`:

- **Extent.** For each lee face, the cavity length is L_r cos θ_f (`:313`).
  - θ_f = |`upwind_rel_dir[id]`| is the angle between the face normal and the wind.
  - L_r is Fackrell's (1984) length (`fackrellLength`).
  - The cavity is half an ellipsoid with semi-axes dn(y, z), measured from the face along the wind.
- **Velocity.** Under `lee_cavity="legacy"`, every cavity face gets **the reversed incident wind**: `u0 = −u0_h · t² · √(1 − |y/y_norm|)`, and likewise for v, with t = 1 − x/(c·dn).
  - (u0_h, v0_h) is the roof-height incident wind, scaled by the district-background shelter (`WINDSGeneralData.cpp:743`).
  - Under `lee_cavity="reflected_v1"` (990cf24), faces that are not perpendicular get the reflected vector. Perpendicular means `is_perp`, within 0.01°. The flag is `reflect` (`:503`).
- **Order.** Wakes are written before street canyons (`WINDSGeneralData.cpp:559`, then `:598`/`:605`), so canyon cells overwrite cavity cells.
- **Other paths.** `wake=3` (spreading) and `wake_blend` (`PolygonBlendedWake.cpp`) write cavities by other routes, and are out of scope (§7).

## 3. Model (declared form, no fitted constants)

Use the lee face's frame. For the face that writes a cell:
- n is the face's outward normal, pointing downwind;
- t is the unit tangent;
- U = (u0_h, v0_h);
- S = t² √(1 − |y/y_norm|) is the existing cavity shape, unchanged;
- θ_f is the face angle (§2).

| Setting | Cavity velocity | Free constants | Status |
|---|---|---|---|
| `legacy` | −U · S | none | default |
| `reflected_v1` | (−(U·n) n + (U·t) t) · S on every lee face | none | opt-in, committed 990cf24, unchanged by revision 3 |
| **`reflected_gated_v1`** | `legacy` on faces with θ_f ≤ 22.5°; `reflected_v1` on faces with θ_f > 22.5° | none: 22.5° is the declared stratum boundary (§4) | candidate, new in revision 3 |

**The gate.**
- **Test.** A face is reflected only if θ_f > 22.5° + 0.01°. A face at 22.5° to within 0.01° therefore keeps legacy, and so do perpendicular faces (`is_perp`).
- **Why the tolerance matters.** The 16 wind directions are 22.5° apart. In a district aligned with the grid, faces meet the wind at exactly 0°, 22.5°, 45° or 67.5°, so many real faces sit on the boundary. Without a tolerance, rounding would decide them.
- **Why one step and not a ramp.** A ramp from 22.5° to some upper angle would add a second constant, and no source supports one. The step has none beyond the declared boundary.
- **What is gated.** The gate acts per face, on angle only.
  - The taller-neighbour stratum is not gated. Both directions are poor there, and no per-face rule detects that regime (§7).
  - The gate does not use face length. Phase 2's weak faces range from 10 m to 120 m, and the reflection reproduces dtcc-sim's flow at none of them.

**Unchanged:**
- the cavity's extent and strength;
- the far wake;
- the w writes of the tall form;
- the upwind cavity, rooftop and sidewall zones;
- the `legacy` and `reflected_v1` fields, which must stay bitwise identical to 990cf24.

**Option.** `lee_cavity = "legacy" | "reflected_v1" | "reflected_gated_v1"`, experimental, default `"legacy"`. It has the same validation as `reflected_v1`:
- it requires `wake=2` with `wake_blend=0`;
- it is recorded in the parameterization fingerprint.

## 4. Declared strata (used in phases 2–4)

Every scored point that QES flags as a cavity (flag 4) is assigned, at its plane height, to its nearest lee face. As in phase 0, the face is taken from the footprint polygons of buildings taller than the plane, corner points are excluded, and the face must be turned more than 10° from the wind. The point then falls into exactly one stratum:

1. **Taller neighbour:** another building whose footprint lies within 30 m of the point is more than 1.5 times as tall as the face's building.
2. **Weak obliquity:** not 1, and the face angle is ≤ 22.5°.
3. **Clean:** neither.

These definitions come from the phase 0 re-evaluation, which chose them after seeing the data. They are fixed here and are not revised in later phases.

**Revision 3 changes only how the boundary is computed.** "≤ 22.5°" is read as ≤ 22.5° + 0.01°, the same tolerance as the gate (§3). This matters only for faces that sit on the boundary, which no development case has. Phase R2 confirms that it moves no development point.

From revision 3 on, the weak-obliquity boundary is also the model's gate. So in the gated arm, the strata are no longer independent reporting groups: the weak stratum is expected to match legacy by construction. The independent tests are phase 3's held-out cases and phase 4's AIJ gate.

## 5. Phases

### Closed phases (0, 0d, 1, 2)

- **Phase 0** (mechanism and literature). The declared count failed: 4 of the 5 required cases. The user decided to continue on the strength of the re-evaluation (§1). `layered_v1` was dropped. Results: [docs/OBLIQUE_CAVITY_PHASE0_RESULTS.md](docs/OBLIQUE_CAVITY_PHASE0_RESULTS.md).
- **Phase 0d.** Street +15° and +45° got their 4.4 m dtcc-sim meshes (1.9 h and 1.3 h), so all seven development cases are mesh-paired.
- **Phase 1.** `reflected_v1` was implemented and committed as 990cf24. Results: [docs/OBLIQUE_CAVITY_PHASE1_RESULTS.md](docs/OBLIQUE_CAVITY_PHASE1_RESULTS.md).
  - Legacy is bitwise identical, checked on 509 cases with both backends.
  - Corner overlap: 0.4 % of faces have a jump above 45°, so no nearest-face rule was needed.
  - Cost is unchanged.
  - Native identity `ca93ef4e…`.
- **Phase 2** (development scoring). Declared verdict PASS on both canyon settings. Condition 3 passes only by pooling weight; see §1 and [docs/OBLIQUE_CAVITY_PHASE2_RESULTS.md](docs/OBLIQUE_CAVITY_PHASE2_RESULTS.md).

Scripts are in `dtcc-sim-comparison/oblique_cavity_*.py`.

### Phase 3a: held-out dtcc-sim runs (the user runs them, in parallel with R1)

The phase 5 held-out cases of SKEWED_VORTEX_PLAN.md are listed in `reference_cases.RUNS` and `PHASE5_HELD_OUT`, but they were never run. Phase 5 of that plan was decided on AIJ before they were needed. No QES variant has been scored against them, so they are still held out.

- **Command.** On the dtcc-sim machine, whose `reference_cases.py` must hold the phase 5 block, as the copy made for phase 0d does:
  `python run_reference.py --only demo-202.5 demo-247.5 demo-337.5 street+37.5 street+67.5`
- **Runs.** That is 10 runs: the demo cases at 12.5 m and 6.25 m, the streets at 6.25 m and 4.4 m. Expect about 5 h in total. Most of that is the two 4.4 m street runs, at 1.3–1.9 h each.
- **Copying back.** Copy each `<case>/<mesh>/` folder back into `dtcc-sim-comparison/output/reference/`.
- **No looks before scoring.** Nobody inspects these fields before phase 3 is scored. In particular, no plot or direction summary is made of them, and no QES field is compared with them before the phase 3 script runs. The phase 3 script may only check that the files load and carry the expected grid.

Expected stratum content, from geometry alone:
- **Street +37.5°.** The street walls are clean (37.5°).
- **Street +67.5°.** The walls are clean (67.5°). The short end faces sit at exactly 22.5°, on the boundary, so they are weak and gated.
- **Demo cases.** Their content is unknown until phase 3 runs.

### Phase R1: implement `reflected_gated_v1`

On `feature/oblique-cavity`.

1. **Parameterization.** Add the value `"reflected_gated_v1"` to `lee_cavity`: `parameterizations.py`, `_assembly.py`, `wind_config.h`, `canyon_contract.h` and `bindings.cpp`, with the same validation as `reflected_v1`.
2. **Native.** In `applyWake`, set `reflect` per face:
   - under `reflected_v1`: `!is_perp`, as now;
   - under `reflected_gated_v1`: `|upwind_rel_dir[id]| > (22.5° + 0.01°)`, in radians.

   Name the constants once (`kLeeCavityGateDeg = 22.5`, `kLeeCavityGateTolDeg = 0.01`). They are not exposed as parameters. Nothing else in the cavity write changes.
3. **Scoring code.** Apply the §4 tolerance in `oblique_cavity_phase2.py` (`face_angle <= WEAK + 0.01`). Share the two constants with the phase 3 script.
4. **Tests** (`tests/test_lee_cavity.py`). The cavity checks are pre-solve, on fully written cells, as in phase 1:
   - a box face at 15°, and one at exactly 22.5° (a wind of 22.5° on an axis-aligned box), equals legacy;
   - a box face at 30° and one at 45° equals `reflected_v1`;
   - a rotated box whose two lee faces sit at 20° and 70°: the cells of the 20° face equal legacy, and the cells of the 70° face equal `reflected_v1`;
   - a mirrored building and wind give a mirrored field;
   - option validation, defaults, payloads and metadata, with the fingerprint distinct from the other two settings;
   - the canyon still overwrites cavity cells;
   - a converged solve;
   - the phase 1 fuzz (random districts × 16 directions) extended to the new setting: all runs converge, and the flags are identical across settings.
5. **Bitwise checks.**
   - Under `legacy`: `tools/compare_native_builds.py --baseline 990cf24 --backends openmp serial`. The tool needs to learn the added value of the default.
   - Under `reflected_v1`: re-solve the seven development cases and the control, on both canyon settings. Compare each with phase 2's cached fields (`output/oblique-cavity/phase2/*.npz`). They must be bitwise equal.
6. **Gate check against the strata.** For the seven development cases and the control, count the cavity cells that the native gate reflects. Count them by face angle and by the stratum of §4.
   - The native gate acts on the face that writes a cell. The stratum uses the nearest lee face. At corners these can differ.
   - The check is reported, not gated, with one exception: if more than 5 % of weak-stratum points lie in reflected cells, the gate and the strata do not select the same faces. That is investigated before phase 3, without changing the 22.5° boundary.
7. **Coverage.** Re-run `oblique_cavity_coverage.py` for the gated setting: the D probe-directions and E probe shares that it reaches, beside phase 0's figures for `reflected_v1`.
8. **Identity and cost.**
   - The native edit changes the policy identity: update the CHANGELOG's Unreleased identity.
   - The declared cost budget is unchanged: < 2 % per direction.

Output: `docs/OBLIQUE_CAVITY_PHASE_R1_RESULTS.md`.

### Phase R2: development consistency check (not evidence)

Re-run the phase 2 script with `reflected_gated_v1` as a third arm, on both canyon settings. These are the cases from which the gate was chosen, so the run is a mechanical check, not a score. Expected results:

- **Weak stratum.** Per case, the gated arm is not robustly different from legacy under the robust rule.
- **Clean stratum.** Per case, it is not robustly different from `reflected_v1`.
- **Control.** Street 0° equals legacy exactly.
- **Strata.** The §4 tolerance moves no development point (the stratum counts are as in phase 2).

**If an expectation fails.** The gate is not acting as declared: either the faces differ (R1 step 6), or the projection couples weak and clean faces. That is reported and diagnosed. Neither the boundary nor the tolerance is changed on these numbers.

Phase 2's four conditions are also reported for the gated arm, as information.

Output: a section appended to `docs/OBLIQUE_CAVITY_PHASE2_RESULTS.md`.

### Phase 3: held-out dtcc-sim (the first test of the gate)

- **Cases.** demo 202.5°, 247.5° and 337.5°; street +37.5° and +67.5°. All are mesh-paired by phase 3a.
- **Arms.** `legacy`, `reflected_v1` and `reflected_gated_v1`, each on production and on the phase 3 canyon package.
- **Method.** The same metrics, strata, mask and robust rule as phase 2.
- **Script.** `oblique_cavity_phase3.py`, reusing phase 2's code. Its interpretations are written into its docstring before its first run, as in phase 2.

**Candidate pass: `reflected_gated_v1` against `legacy`.** Each condition must hold on each canyon setting:

1. **No overall harm.** All-point p90 is not robustly worse in any held-out case.
2. **Benefit.** The pooled cavity-point p90 is robustly better.
3. **Survives the solve.** The pooled clean-stratum median gains at least 5°, as in phase 2's condition 4.
4. **No stratum harm, per case.** In every held-out case with at least 100 fine-mesh points in a stratum, the weak and taller-neighbour strata are not robustly worse. The same holds pooled.
   - The per-case form is new. Phase 2 showed that a pooled test can be passed by one heavy case.
   - The 100-point floor keeps the test away from strata too small to read. Phase 2's demo 292.5° weak stratum had 31.

**Gate test: `reflected_gated_v1` against `reflected_v1`.** Pool the held-out weak stratum.

- **Gate not supported.** If `reflected_v1` is robustly better than the gated arm in that pool, *and* in a majority of the held-out cases that have at least 100 fine-mesh weak points, the held-out data do not support the gate. The results say so, and the choice between the two settings goes back to the user. The boundary is not moved.
- **Inconclusive.** If the pooled held-out weak stratum has fewer than 300 fine-mesh points, the gate test cannot be read. The results say so. The gate then rests on phase 2's evidence alone, and that is recorded.
- **Gate stands.** In every other case, the gate stands.

`reflected_v1` is also scored against `legacy` with the candidate's four conditions, as information. This shows whether the held-out data repeat phase 2's weak-stratum loss.

**Michelstadt.** If the user grants access to the Michelstadt data, it becomes a second, independent held-out set with measured direction (harness plan: `docs/MICHELSTADT_HARNESS_PLAN.md`).

Output: `docs/OBLIQUE_CAVITY_PHASE3_RESULTS.md`.

### Phase 4: AIJ gate

The candidate is the setting that phase 3 leaves standing: `reflected_gated_v1` unless the gate test fails. The campaign follows the phase 3/5 pattern (`package_gate.py`, new phase key `cavity`), declared in this file before any run:
- A–E at 2 m and 1 m, all 16 E directions in both states, converged settings;
- the control and the candidate, on the default model in force at the time;
- the revised gates (`validation/aij/gates.py`), margins unchanged.

**Declared 2026-12-22, after phase 3 and before any phase 4 run.** Phase 3's gate test was inconclusive, and its thin weak stratum favoured `reflected_v1`. So the user decided to run **both** settings on AIJ.
- **Arms.**
  - `production`: the control, the default model with `lee_cavity="legacy"`.
  - `gated`: `lee_cavity="reflected_gated_v1"`.
  - `reflected`: `lee_cavity="reflected_v1"`.

  The canyon settings stay at the default (production). Output goes to `dtcc-sim-comparison/output/cavity-gate/`.
- **How each arm is read.** Against `production`, separately, with the script's verdict machinery unchanged:
  - **harm**: any gated row in harm, at either spacing, including held-out A, B and C and the windy tails;
  - **benefit**: the development benefit test, the operator check and the bias-view check, reported at each spacing.

  The proposed default rule below (no harm, a dtcc-sim direction benefit, no AIJ speed benefit required) has not been adopted. So the results report harm and benefit separately, and the default decision stays with the user.
- **Comparing the two arms.** Neither arm is preferred on AIJ point estimates alone. If exactly one arm shows harm, that is reported as evidence between them. Without harm in either arm, the choice rests on the direction evidence of phases 2 and 3 and on the user.
- **The arms differ only on faces at 10–22.5°.** Gated and reflected agree everywhere else. Case D at 22.5° and the E directions that put faces within 22.5° are where the two can differ. These are reported per angle and per direction.

**Decision needed from the user before this phase: what does a default require?**

Direction is judged on dtcc-sim (phases 2–3) and speed on AIJ. The proposed rule is:
- **no gated AIJ harm**, including the windy tails and held-out A, B and C;
- **a robust dtcc-sim direction benefit** from phases 2–3;
- **no AIJ speed benefit required**, because the change leaves the cavity's speed magnitude untouched by design.

This is the same question as D2 (the signed tangent). It should be decided once for both.

**Reported, not gated:**
- Case D per angle. Under the gate, D's faces at 22.5° incidence keep legacy; R1's coverage run shows how many of its probe-directions remain.
- D's split-fibre direction at 0°, which must be unchanged (a built-in control);
- E probes in each §4 stratum;
- A and B (single buildings at 0°), which must be identical;
- runtime.

### Phase 5: default and re-qualification

**User decision, 2026-12-22.** Accept the D 45° cost and make `reflected_gated_v1` the default. This adopts the proposed rule of phase 4 for this setting: no AIJ harm, plus a robust dtcc-sim direction benefit, with no AIJ speed benefit required. Whether the same rule applies to D2 (the signed tangent) was not decided.

Done on 2026-12-22:
- `lee_cavity` is part of the default package. It resolves to `"reflected_gated_v1"` with `wake=2` without `wake_blend`, and to `"legacy"` otherwise.
- The native default and the reference model stay `legacy`. An old payload reads as `legacy`.
- `reflected_v1` stays opt-in; it was not removed.
- Updated: the CHANGELOG, `docs/validation.md`, the tests (an explicit legacy baseline in `test_lee_cavity.py`, the reference-model fixture), and the validation definitions on `develop`'s side (`REFERENCE_PARAMETERIZATIONS` gets `lee_cavity="legacy"`, `PRODUCT` gets `"reflected_gated_v1"`).

The original checklist:
- change the Python default;
- decide whether `reflected_v1` stays as an opt-in setting or is removed;
- re-qualify the model package (`pedestrian-v1` is already unqualified since the default-package change);
- update the CHANGELOG;
- regenerate the comfort demo with pinned climate dates (the demo rolls its climate window monthly).

## 6. Risks

- **The gate was chosen on the development data.** The boundary was fixed in revision 2 as a reporting stratum, before phase 2. But revision 3 gates on it *because* phase 2 lost there. That is why phase 3's held-out cases, the gate test and the AIJ gate are the evidence, and R2 is only a mechanical check.
- **The held-out set may hold few weak faces.** Both held-out streets are clean, apart from street +67.5°'s short end faces, so the weak points come mainly from three demo directions. The 300-point floor makes a thin set read as inconclusive, not as support for the gate.
- **A step in angle is a step in the field.** Across wind directions, a face that crosses 22.5° switches its along-face sense.
  - With 16 fixed directions, a face never moves continuously. In each direction, it is on one side of the boundary or the other.
  - In a district aligned with the grid, faces at exactly 22.5° all keep legacy, because of the tolerance.
  - Within one field, two adjacent lee faces at 20° and 25° now write opposite along-face senses. R1's overlap count reports how often such cells meet.
- **The weak regime is still unmodelled.** The gate keeps legacy there because legacy is less wrong, not because it is right: at street +15° both settings are 55–75° off. A model of that regime (where the wake axis meets the face, or the cross-street vortex) would need its own published basis (§7).
- **The projection couples faces.** A gated face beside a reflected one may take part of its neighbour's along-face flow after the solve. R2 checks the per-stratum expectations for this.
- **Interaction with the canyon package.** The canyon overwrites cavity cells, so the change acts only outside canyons. Phases 2–3 score both canyon settings.
- **dtcc-sim is a coarse RANS.** Its exact directions are not targets. Only robust differences under mesh refinement count.

## 7. Related problems, outside this plan

- **Flow beside a much taller neighbour.** About 13 % of the cavity points sit where the along-face flow follows a much taller neighbour's pressure field: toward its low-pressure side or lee, whatever the wind direction. No per-face cavity represents this. It belongs with the tall-building zone or the momentum plan (MOMENTUM_PLAN.md), and phases 2–3 report it as its own stratum.
- **Flow at weakly oblique faces.** Phase 2 found two flow patterns at faces of 22.5° or less, neither of which a per-face direction captures:
  - the lee flow splits around where the wake axis meets the face, so part of the face runs against the wind's sense (demo);
  - a cross-street vortex (street +15°).

  A model needs a published basis, and is not part of this plan.
- **Cavity strength and extent for oblique faces.** Case D's cavities are too sheltered at every angle, and the tower cavity is wrong in kind. Nelson's split cavity, and phase 0's finding that at 10–14 m dtcc-sim has little reversed flow inside QES's cavity, need a **published** rule for:
  - cavity speed or extent versus incidence and aspect ratio;
  - array sheltering (Huang et al. 2026, approach S1).

  That will be a separate plan, gated on AIJ speed and kept apart from the direction change, so that each change's effect can be attributed.
- **Out of scope:**
  - `wake=3` and `wake_blend`;
  - the upwind cavity, rooftop and sidewall zones;
  - interpolation between directions, or more than 16 directions.

## Changes from revision 2 (2026-12-21)

- **New candidate `reflected_gated_v1`** (§3). Legacy on faces at ≤ 22.5° + 0.01°, reflected above. `reflected_v1` stays as committed, opt-in and bitwise unchanged.
- **The basis for the gate** is phase 2's re-score (§1). The weak-stratum pass came from pooling weight. On the demo weak faces dtcc-sim runs against the wind's along-face sense. Street +15° is a cross-street vortex, not reflection-like flow.
- **The boundary gets a 0.01° tolerance** in both the strata and the gate, because a grid-aligned district under 16 directions puts faces exactly on 22.5° (§4).
- **Phases R1** (implementation) and **R2** (development consistency, not evidence) are added.
- **Phase 3a is added:** the held-out dtcc-sim runs were never made, and must be run before phase 3 is scored.
- **Phase 3 is rewritten:**
  - three arms;
  - candidate conditions now include the clean ≥ 5° gain and a per-case stratum no-harm with a 100-point floor;
  - a declared gate test against `reflected_v1`, with a 300-point floor below which it is inconclusive.
- **Phase 4's candidate** is whichever setting phase 3 leaves standing. Case D's 22.5° faces are noted as gated.
- **Risks and §7** cover the gate's origin, the step in angle and the unmodelled weak regime.

## Changes from revision 1 (2026-12-21)

- **Phase 0 closed.** Its declared condition failed. The user decided to continue on the strength of the re-evaluation. Revision 1's phase 0 text, including the clarifications made before the run, is kept in the results file and in this file's history.
- **`layered_v1` removed.** It is unsupported by the literature, and in dtcc-sim reflected is also better at 1.75 m.
- **Strata declared (§4)** from the phase 0 re-evaluation, with no-harm conditions on the weak-obliquity and taller-neighbour strata.
- **Phase 0d added:** the 4.4 m dtcc-sim meshes for street +15° and +45°.
- **Phase 2 conditions rewritten:**
  - the benefit is required in two thirds of the mesh-paired cases rather than a fixed 5 of 7;
  - stratum no-harm added;
  - the "survives the solve" stop is raised from a 2° cavity p90 change to a 5° clean-stratum median gain;
  - street 0° added as an exact control.
- **Tests:** layered tests removed; a test added that the cavity speed is unchanged.
- **Taller-neighbour flow** recorded as a separate problem (§7).
