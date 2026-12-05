# Wind simulation quality improvement plan

Improve spatial wind patterns, building-intervention predictions and conservation
by addressing wake/cavity composition and its interaction with mass projection.
Keep the original initialization, unit variational weights and omega 1.78 as
the comparison parent while these changes are developed. Complete the independent
E5a momentum screen before choosing a larger solver investment.

This plan separates changes supported by reproducibility evidence from physical
models that still require reference data. It supplements the
[governing experiment plan](../QES_PHYSICS_MODEL_EXPERIMENTS.md); it does not
reset its candidate or reference-job budgets. Implementation should proceed in
small, reviewable changes with a frozen numerical and physical validation record.

The [completed AIJ regression rerun](../validation/AIJ_REGRESSION_REPORT.md)
confirms exact baseline probe/plane accuracy and passing runtime checks on its
archived measured native build (`ecdd4a78…`), before SE1 development. It is not
qualification of later native builds. Its strict paired-memory gate remains failed because of
two RSS outliers; the follow-up did not reproduce the increases. These results
support preserving the comparison parent while physical development continues.

## Evidence and priorities

| Finding | Development implication |
| --- | --- |
| E1a reduced E-before MAE by 39.2%, but weakened spatial correlations, decrease recall and application decisions, and failed seven city flux comparisons. | Optimize spatial and intervention skill alongside mean error. Keep this canopy model out of defaults. |
| All four E1b columns failed the top-band guard on all eight canopies. Isotropic support also changed upstream approach flow excessively. | Close the tested column family. Investigate integration and boundaries before considering another canopy prior. |
| E2 wake/cavity operations created most of the negative mean intervention change; projection worsened the fixed spurious-decrease subset while helping the pooled mean. | Prioritize wake/cavity attribution, proposal composition and local projection effects. |
| The paired near/far capture assigns about 75% of the spurious group's negative wake increment to near-cavity writes, chiefly the added tower and two 18 m buildings. Direct repeated-attenuation/overwrite contributions largely cancel between states at the receptors. | Test one physical-support/exposure composition candidate without assuming an overlap fix alone will improve intervention accuracy. Preserve genuine decreases and investigate full-field/projection effects. |
| SE1 removes the tested WSW whole-field order dependence but leaves paired preprojection receptor changes unchanged; intervention MAE is 0.18243 versus 0.18236. It fails the development accuracy targets. Its mechanism source epoch is flagged by the completion audit. | Close SE1 full-matrix/refinement expansion. Use matching independent isolated A/B profiles for physical diagnosis before considering the single allowed model revision; retain missing array-reference and smooth-composition requirements. |
| Equal-height permutations changed one localized final field by 0.07624 Uref despite almost unchanged receptor scores. The difference first appeared in wake/cavity processing. | Include whole fields and near-ground sections in regressions. Remove dependence on arbitrary IDs through a validated composition model. |
| Neither existing high-rise/upwind switch qualified; both non-unit variational-weight arms failed mechanism guards. | Keep these axes closed. Additional switch or weight tuning has weak support. |
| Completed reuse comparisons saved 55–68%, but one required fresh sweep exceeded its memory cap. Higher SOR factors show numerical promise with incomplete 1 m qualification. | Recover runtime through bounded reuse and numerical qualification without presenting speed as better physics. |
| E5a's MAC identities and checkpoint recovery pass their numerical tests. The canopy QES start reached 2,000 steps without credible convergence; the plain start hit its 5,400 s cap and the wall histories remain unattempted. All eleven city domains exceed the initial cell cap. | Account for the bounded mechanism/review set. Passing mass alone does not establish momentum convergence, city accuracy, warm-start benefit or native cost. |

Sources: [E0 findings](../experiments/E0_REPORT.md),
[E1a findings](../experiments/E1A_REPORT.md),
[E1b findings](../experiments/E1B_REPORT.md),
[E2 attribution](../experiments/E2_ATTRIBUTION_REPORT.md), and
[E5a interim evidence](../experiments/E5A_REPORT.md). Stage increments identify where
changes occur; they are not independent causal effects or reference truth.

## First establish a reproducible quality baseline

Consolidate the existing diagnostics into one assessment covering receptor
coverage, vector and speed errors, before/after change, conservation, application
decisions, elapsed time and memory. Reuse the canonical AIJ sampler and frozen
comparison masks. Keep measurement, numerical-reference and analysis identities
distinct; an archived pass applies to its measured build.

Track the original 89 spurious-decrease pairs, including the 31 covered by the
eleven-case development subset. Retain errors on measured decreases and both
sign recalls so eliminating all predicted decreases cannot appear successful.
Report interior, edge, approach, roof and recovery strata separately.

Extend targeted regressions with the E-after WSW equal-height case and world
location (201, 59, 0.5) m. Cover the surrounding field as well as that location,
since a defect can move away from a fixed probe. Preserve the original
order-sensitive result as evidence; test a proposed replacement against its
declared invariance contract. Reversing height priority is a separate model
experiment, because the current height ordering is intentional.

Implementation belongs in `experiments/tools/stage_sampling.py`,
`experiments/tools/development.py`, the existing AIJ metrics, and targeted native
regressions. Keep diagnostic storage bounded and disabled in ordinary runs.

**Exit gate:** canonical stage samples reproduce final samples, paired stage
increments telescope on common masks, baseline scores reproduce their frozen
records, and numerical checks distinguish interior, top-band, geometric exterior
and native effective-area fluxes. Infrastructure failures stop the campaign.

## Make wake and cavity interactions explicit

The observational first step is implemented in `PolygonWake.cpp` and the
private research bridge: [near-cavity/far-wake attribution](WAKE_ATTRIBUTION.md)
records ordered sampled writes, incident/proposal inputs, building and face
IDs, local support coordinates and actual commits. Its replay distinguishes
intervening overwrites while preserving bitwise wind/turbulence parity.
This covers accepted writes, not rejected proposals or complete influence
volumes. It supplies sequential vector attribution, not independent causal
effects or improved physical accuracy. The completed AIJ rerun also preserves
the original default outputs.

The [completed paired Case E capture](../experiments/E2_NEAR_FAR_REPORT.md)
adds ordered scalar-speed increments and stable source-building attribution.
Its 320-pair masks retain all 64 measured decreases. Near-cavity contributions
dominate the fixed 31-pair deficit, while direct overlap diagnostic increments
largely cancel between states. This narrows the working hypothesis: a new
composition is a bounded model test, not a demonstrated cure for the deficit.

Then develop one private composition candidate. Evaluate proposals against a
declared incident/background field and combine competing contributions using
physical region and exposure. Preserve recirculation, signed vector directions,
solid exclusion and recovery. Use stable geometric ordering for reproducible
accumulation; sorting by itself does not solve overlap physics. Avoid repeated
attenuation of an already attenuated field and duplicate old/new contributions.

The main implementation sites are `PolygonWake.cpp`, `UpwindCavity.cpp`,
`StreetCanyon.cpp`, `Sidewall.cpp` and `WINDSGeneralData.cpp`. Introduce a shared
proposal representation only where the tested combination requires it. Begin
with bounded supports or streamed accumulation rather than allocating one full
city field per building.

Use the existing canopy/tower/podium mechanisms and the localized order case.
Obtain eligible independent vector/profile sections before choosing a physical
replacement. Retain the existing reference-job ceiling and record which jobs
are reused; missing references stop physical selection.

**Exit gate:** arbitrary input-ID permutations agree within a frozen numerical
tolerance across full common-fluid fields; conservation, approach flow, roof
transition and wake recovery pass; reference vector errors improve. Determinism
alone earns no physical promotion. If the sole composition candidate fails,
allow only the governing plan's one documented model revision, then close it.

Add a tower circulation term only if those references identify a remaining
circulation deficit. In that case retain E2B's existing/new composition ×
existing/new tower comparison, with amplitudes 0.10/0.20 on mechanisms only.
Freeze one strength before city screening. Attribution does not justify adding
a positive roll simply to offset excessive negative changes.

## Resolve conservation and boundary sensitivity separately

Audit how imposed lateral velocities, the highest physical layer, obstacle
faces and native diagnostic regions interact with the initialized field.
Compare geometric boundary flux, effective-area flux and full physical-volume
divergence on the same saved fields. Use manufactured pressure fields, stretched
grids, closed components and prescribed inflow/outflow fixtures to isolate
operator and boundary behavior.

The likely code locations are `src/qes_core/solver/solver.cpp`,
`solver.h` and `src/qes_core/dtcc/wind_runner.cpp`. The current evidence shows
sensitivity and failed comparisons; it does not identify a proven boundary
implementation defect. A physical boundary change therefore needs its own
private candidate and matched domain study. Do not silently change domains or
thresholds inside an existing experiment to rescue its result.

Keep two acceptance questions separate: agreement with a tighter solve of the
same operator, and conservation relative to the physical parent. P0 validates
reproduction of QES; it does not validate momentum boundary conditions. For any
replacement pressure operator, derive pressure correction from its actual
discrete divergence/gradient pair and handle sealed components explicitly.

**Exit gate:** preserve solid impermeability and probe coverage; satisfy the
frozen interior, top and integrated-flux guards on every eligible mechanism and
city condition. Field agreement or a small iterative residual cannot substitute
for these guards. Stop after one diagnosed candidate if it cannot pass.
For the existing empirical-model comparisons, retain the parent-relative
interior RMS/max and top-max allowances, including their 1e-6/1e-4 floors;
absolute net imbalance must stay within max(1.1 times parent magnitude,
1e-6 Uref times open-boundary area). The new E5a operator instead has its own
absolute dimensionless RMS/max divergence limits of 1e-6/1e-4 and relative
integrated flux limit of 1e-6. Do not exchange these different operator gates.

## Complete the independent momentum decision

Finish E5a under its [existing bounded protocol](../experiments/E5A_PLAN.md).
Regenerate the exploratory domain preflight with the final vertical-grid rule.
Keep complete city geometry and justified clearances; exceeding the cell budget
closes city execution rather than authorizing a smaller interaction domain.

For each admissible dense-canopy and isolated-wall mechanism, run QES and plain
starts with identical operators, closure and boundaries. Charge QES initialization
to its total cost and preserve the projection-only control. Save steps 200/800,
continue to at most 2,000, and apply the declared credible early-stop rule.
Require both full updated momentum residuals and probe stability, alongside
every pressure/mass check.

The original ceiling is four primary histories and at most two follow-up histories
after one documented numerical/model review, 5,400 s per history and 8 GiB.
The [checkpoint continuation protocol](../experiments/E5A_CONTINUATION.md)
accounts for the canopy history interrupted for AIJ validation. It preserves
six total worker attempts by reducing the remaining review allowance to one
follow-up history. The saved prefix is charged against the continued history's
original deadline; discarded work remains in the attempt ledger.
An iteration or deadline exit is not convergence. Mechanism convergence and
agreement between starts are numerical evidence; physical improvement requires
independent references or the planned city comparisons.

If the city-domain gate stays closed, finish with explicit numerical/feasibility
conclusions. A larger budget, new boundary policy or coarser model would require
a separately specified experiment. Do not infer production cost from Python
iteration counts or assumed native work per cell.

**Architecture decision:** retain the fast empirical solver as the shipping
model while qualifying composition improvements. Prioritize a native momentum
mode only after stable physical gains and measured kernel/setup/output costs
support it. Close this closure prototype after its allowed review if it fails.

## Qualify numerical and workflow improvements

Build on the implemented workspace-release, ownership and progress diagnostics
described in [CORE_RELIABILITY.md](CORE_RELIABILITY.md). Preserve their numerical
parity. Attribute the remaining resident memory before claiming a leak fix;
tracked buffer release does not account for the entire heap or allocator.

Qualify one-domain preparation reuse through complete before/after direction
sweeps, three isolated repetitions, stale-state checks and cache invalidation
for all geometry/grid/profile/model changes. Require the original ≥40% median
workflow saving, ≤10% relative peak-memory increase and absolute memory cap.
Release per-direction results promptly and include output/cache costs.

For SOR, finish bounded full-work 1 m checks of the shortlisted 1.95/1.97 factors
under controlled host conditions before choosing one global policy. Record
paging and host load alongside phase progress. Require field, mass and deadline
checks across mechanisms and city cases. A shortened order replay cannot
replace the missing long-work confirmation. Keep omega 1.78 until qualification.

Evaluate AMG further only if measured projection time remains a budget threat;
its current low iteration counts did not establish a speed advantage. Retain
one implementation and measure actual hierarchy reuse and native kernels.

These tasks support affordable validation and later physics. They do not claim
improved physical accuracy at an unchanged numerical solution.

## Validate observation and geometry limits

Keep D's independent mean-vector assessment separate from E's scalar thermistor
comparison. Run the planned small E4a observation screen when its prerequisites
are satisfied; freeze its inputs before judging city results. An assumed scalar
correction or unvalidated turbulence field must not supply a missing physical
gain. Complete-rose application tests remain necessary for user decisions.

Continue actual-path geometry regressions for concave buildings, self-occlusion,
equivalent footprint partitions, podium holes, narrow passages and voxel roof
heights. Preserve the corrected self-occlusion and contact-aware adaptation.
Use the later E3 edge/near-wall experiments only on a frozen parent, with their
own reference checks. A cut-cell rewrite, additional environmental physics or
city-trained surrogate would be a separate project.

## Physical promotion and release

After mechanism/reference gates, use the eleven-condition development subset
to eliminate a failing fixed candidate before completing all 35 city conditions.
Compute its own matched-parent baseline; subset balanced accuracy is 0.73177,
whereas the reproduced full-matrix baseline is approximately 0.768. Freeze
coefficients before expansion, and preserve failed attempts and unattempted slots.

For the E2 fast-model candidate, retain the governing full-matrix targets:

- At least 20% lower paired E change MAE, absolute change bias ≤0.05, balanced
  sign accuracy ≥0.82 and strongest-speed-up recall improvement ≥0.10.
- Neither sign recall falls by more than 0.02; measured-decrease error worsens
  by no more than 5%; the fixed spurious-decrease stratum improves by ≥20%.
- Tower mechanism vector RMSE improves by ≥20%, with reference-consistent
  windward and ground-jet directions. Preserve D and non-target family guards.

E5a uses its own matched-subset screen: ≥15% lower change MAE, ≥10% lower D
vector RMSE, absolute change bias ≤0.075, state-speed MAE regressions ≤5% and
sign/ balanced-accuracy losses ≤0.02. A subset pass opens further validation;
it does not inherit the full E2 targets as an already achieved result.

Confirm principal gains at 1 m, including near-ground fields, vertical sections,
boundary sensitivity and numerical uncertainty. Apply complete-rose application
guards and the governing independent-family transfer gate before changing
defaults. Missing risk denominators remain unassessed. Bootstrap development
intervals cannot replace independent transfer.

Freeze predictions for the new AIJ regular-array case C and the three planned
families: `perimeter_neighbourhood`, `slab_estate` and `mixed_downtown`.
The latter require baseline/added-tower pairs in four directions, giving 24
reference runs; keep the perimeter family entirely outside development.
The governing total remains 45 new RANS runs: 15 mechanisms, 24 transfer runs
and six preselected refinements. Maintain one shared ledger across workstreams.
Reference uncertainty comparable to a gain makes the comparison inconclusive.
Near-wall physical claims additionally need eligible mesh/wall treatment and
matched experimental or independently validated numerical evidence.

Apply common guards separately to each non-target comparison and transfer
family: primary MAE/RMSE regression ≤5% and R/ρ loss ≤0.03, unless a tighter
experiment gate applies. Publish paired spatial/direction intervals and
leave-one-direction-out sensitivity, retaining the 33 independent D vectors
as the actual vector evidence count.

Use four native threads and sequential timing workers. Retain E1b/E2 pilot
answer limits of 20 s for D and 60 s for E/mechanisms at 2 m with 2 GiB, and
separate 900 s numerical-reference watchdogs. Later product qualification uses
its governing fast/enhanced tier requirements, including 60/180 s and 8 GiB
where applicable. E5a's 5,400 s research allowance never qualifies product
latency. Record all failed attempts against the applicable campaign ceiling.

Release a passing model first as an explicit versioned opt-in with complete
settings, evidence and fallback to the retained parent. Re-run current-build
native parity, public contracts, relevant repository/validation tests, symbol
checks and complete workflow qualification. A default change requires the
full physical and application record, not only passing software tests.

## Implementation sequence and deliverables

| Order | Reviewable change | Required result |
| --- | --- | --- |
| 1 | Quality baseline and observational near-cavity/far-wake attribution | Reproduced scores, canonical sampling and unchanged legacy fields. |
| 2 | Boundary/operator audit and completion of bounded E5a mechanisms, independently | A diagnosed conservation issue or closed audit; an explicit momentum feasibility decision. |
| 3 | One private wake/cavity composition candidate with eligible references | Full-field invariance plus demonstrated vector/recovery/conservation benefit. |
| 4 | Conditional tower term, observation screen and edge work on frozen parents | A specific residual error is improved without hiding regressions elsewhere. |
| 5 | Fixed city candidate, 1 m confirmation and independent transfer | Full physical, intervention and application gates pass. |
| 6 | Qualified reuse/numerical policy and versioned model release | Measured complete-workflow time/memory and reproducible model selection. |

Reuse/memory diagnosis and reference acquisition can proceed independently of
physical model development; timed benchmarks stay serial. Every implementation
change produces a short report stating what changed, the comparison parent,
evidence, cost, failed gates and next decision. Keep the original defaults if
no candidate qualifies. The immediate deliverables are finer wake attribution,
a boundary audit and the completed E5a report, rather than another canopy or
global-parameter sweep.
