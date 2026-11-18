# Momentum correction: research code (P2 of `TRANSPORT_FIELD_PLAN.md`)

The plan to follow is `TRANSPORT_FIELD_PLAN.md`, §4 P2 and §9, at the repository root. This folder holds
the code it starts from. Nothing in `src/` uses it, and it is not packaged: the sdist includes only
`research/unified_v2`. Outputs go to `output/`, which is git-ignored.

| File | What it is | State |
|---|---|---|
| `mac_pressure.py` | E5a's MAC grid and AMG pressure projection, with shared boundary masks and physical face dual volumes for weighted adjoint checks | `pyamg` is now locked in the `momentum` dependency group |
| `mac_momentum.py` | E5a's steady RANS step with conservative advection, symmetric eddy-viscosity stress ν = 1.5e-5 + ℓ²\|S\| and log-law walls. The ambient source now uses the separate empty-domain discrete residual | Global Δt, first-order advection and binary mask only; later phases add the specified solver and coarse operators |
| `geometry.py` | Public-API adapter, explicit wall-distance turbulence, roughness selection and projected plain/approximate QES starts | Strict full-grid length path works with the isolated research extension; the installed module still lacks shell values |
| `native/full_domain_mixing.patch`, `native/build_research.py`, `native/verify_research.py` | Research-only native completion of lateral/top wall-distance lengths, isolated build and installed-versus-research parity/timing comparison | Four cases pass; shipping `src/` and installed extension unchanged |
| `run_m_setup_mechanisms.py` | Uses the isolated extension through the strict adapter for separate empty-source, blocked-case speed-scaling and dense-canopy smoke checks | Checks recorded in `evidence/m_setup_audit_v2.json`; acceptance calibration remains inconclusive |
| `tests/` | Restored operator and adapter checks | Run explicitly; passing rejection tests do not establish full-grid adapter feasibility |
| `acceptance_rules_v1.json` | Prospective P2.11 G1–G11 rules, observables, bootstrap and thresholds | Frozen with the calibration before any P2 prediction is scored |
| `acceptance_statistics.py`, `acceptance.py`, `acceptance_external.py` | Fixed-population grouped bootstrap, gate rows, H09 and the restricted external-reference fallback | Missing predictions, uncertainty or reference evidence remain inconclusive |
| `acceptance_data.py`, `prepare_baselines.py`, `calibrate_acceptance.py`, `evaluate_acceptance.py` | Fingerprinted baseline runs, mask/calibration freezing, checksummed candidate evaluation | Historical convergence failures and K_T coverage gaps are preserved |
| `audit_baselines.py` | Read-only inventory of all frozen baseline records and isolated precision/work/stress-trace diagnostics | New evidence paths only; never replaces baseline records or changes observation masks |
| `covariance_pilot_protocol_v1.json`, `run_covariance_pilot.py` | Prespecified float64 stopping comparison and covariance-cap pilot on D45, E-SSE and C1H | Separate installed/research workers; frozen populations and original records preserved |
| `native/consistent_covariance_cap.patch`, `native/verify_covariance.py` | Uniform constitutive covariance limiting and independent mechanism checks | Isolated native variant; shipping physics and its fixtures unchanged |
| `full_qualification_protocol_v1.json`, `run_full_qualification.py`, `review_full_qualification.py` | Paired float64 stopping and covariance qualification of all 184 frozen B0/B1 specifications | Separate evidence; no replacement baseline or calibration |
| `native/top_band_observer.patch`, `native/build_top_band_observer.py`, `audit_top_band.py`, `review_top_band.py` | Read-only pressure/face consistency observations and explicit upper-domain sensitivity controls | Copied research build; no solver or exported-face modification |
| `boundary_pilot_protocol_v1.json`, `run_boundary_pilot.py`, `review_boundary_pilot.py` | Four-case float64 stopping, covariance and full-height boundary pilot | Separate evidence; no calibration or shipping adoption |
| `native/boundary_consistency.patch`, `native/build_boundary_pilot.py`, `native/check_boundary_pilot.cpp` | Solve the highest physical layer with zero multiplier at the physical top face and matching coefficients/flux | Eight manufactured checks pass in release and ASan/UBSan builds |
| `native/boundary_observer.patch`, `native/build_boundary_control.py`, `audit_boundary_control.py` | Observe materialized faces over every layer, including lateral strips and outer flux | Prior-boundary control preserves recorded field hashes and diagnostics |
| `lateral_pilot_protocol_v1.json`, `run_lateral_pilot.py`, `review_lateral_pilot.py` | Full-domain lateral pressure/normal-velocity pilot on the same four cases | Includes strips and corners; no calibration or shipping adoption |
| `native/lateral_consistency.patch`, `native/lateral_observer.patch`, `native/lateral_observer.h`, `native/build_lateral_pilot.py` | Physical-face pressure conditions, matching normal corrections and complete exterior-flux observations | Isolated copy of the top-only research variant |
| `native/check_lateral_pilot.cpp`, `native/verify_lateral_covariance.py` | Manufactured full-domain checks and covariance/trace/speed controls | Original fixtures preserved; separate research harness |
| `cases.py` | The E5a mechanism cases, self-contained: `dense-canopy-0`, `tower60-0`, `wall-0`, `empty-check`, plus the canopy and tower matrices they come from | Checked identical to the archive's definitions on 2026-11-17 |
| `reference/native-export-attempt-007.patch` | The unmerged native exports E5a used: `_geometry_experiment` (flags, z_faces, mixing length) and the final-face export of `_solve_experiment` | Reference only; does not apply to `main` |
| `reference/MOMENTUM_PLAN_rev2.md` | `MOMENTUM_PLAN.md` revision 2 (branch `research/unified-wind-turbulence`, commit `29eacae`), verbatim | Superseded by `TRANSPORT_FIELD_PLAN.md` §4 P2 |

**Not preserved.** The E5a report (`experiments/E5A_REPORT.md`, git-ignored) mentions 19 operator tests,
but those original tests do not exist. M-setup is restoring the required checks in `tests/`.

```sh
uv sync --frozen --inexact --group dev --group validate --group momentum
uv run --frozen --no-sync pytest research/momentum/tests -q
```

Acceptance calibration and scoring, from the repository root:

```sh
# 46 baseline runs per model at each resolution; fingerprint-current runs are reused.
uv run --frozen --no-sync python research/momentum/prepare_baselines.py
# Writes acceptance_manifest_v1.json exclusively; never overwrites a frozen manifest.
uv run --frozen --no-sync python research/momentum/calibrate_acceptance.py
# Candidates must name that file's SHA-256. Exit 2 means fail or inconclusive.
uv run --frozen --no-sync python research/momentum/evaluate_acceptance.py candidate.json --output research/momentum/output/acceptance.json
```

The manifest stores measurement masks and source groups, tower-zone probe IDs, both baseline
predictions with their run provenance, B1–B0 noise half-widths, absolute-gate bounds and the paired
instrument-floor interval. It freezes the M3 E subset (SW, SSW, E, WSW) and the full M6 population,
separately at 2 m and 1 m. Every bootstrap uses 2,000 draws and seed 20261115 from the shared scheme.
A mask is never narrowed to accommodate an invalid prediction. Missing baseline K_T leaves its
noise calibration unavailable. An unconverged baseline retains its flag and makes affected
comparisons inconclusive, even when a numeric sampling interval can be described.

The current `acceptance_manifest_v1.json` is **frozen-inconclusive**: all 184 historical fixed-work
records report unconverged, and 56 of its 176 noise-width entries are unavailable because of K_T
coverage. Its source hashes and baseline-record hashes have been verified. The current setup audit is in
`evidence/m_setup_audit_v7.json`; M-setup remains incomplete. Resolving baseline inputs requires a
separately versioned calibration, preserving this v1 evidence.

The baseline audit is recorded in `evidence/baseline_audit_v1.json`, with the exhaustive inventory in
`evidence/baseline_inventory_v1.json` and separate D45, E-SSE and C1H diagnostic reports. All 184 records
use float32, an absolute multiplier-change tolerance of 1.2e-7, and caps of 2,000 iterations at 2 m or
6,000 at 1 m. All hit their cap. The historical helper is named `fixed_work`, but its stop rule is
`multiplier_change`; the acceptance evaluator correctly preserves the resulting false convergence
flags. More iterations and higher precision are compared on the same prepared geometry and physical
settings, with exact reproduction of stored receptor K and full-stress parity under read-only tracing.
Quadrupling float32 work still fails on all three targets. Float64 converges at the same tolerance
after 3,616 / 1,946 / 12,943 iterations for D45 / E-SSE / C1H, with maximum receptor ΔK from the
frozen baseline of 1.17e-5 / 2.64e-6 / 4.98e-5. Thus adequate precision and budget both matter.
These three B0 cases establish numerical stability at the sampled probes, not full-matrix qualification
or improved accuracy against measurements. Their one / one / seven missing K_T values persist.

There are 33 missing K_T observation values, which affect 56 repeated calibration entries across
stages and metrics. All 33 have computed, geometric support and finite mean-wind K, but an invalid
source covariance. In 26 cases the interpolated tensor itself is valid. The contributor validity rule
therefore explains the missingness; these are not missing mixing-length shell exports. Stage traces
test the constitutive, anisotropy and final magnitude-limit calculations separately. Their reconstructed
uncapped tensor is diagnostic evidence only, not an adopted turbulence model or replacement prediction.
All nine invalid source cells traced across the three cases become indefinite after k is capped
independently of ν_t; the subsequent anisotropy and magnitude limit leave a negative eigenvalue.
The remaining 24 missing observation values have not had their construction paths traced individually.
The subsequent research pilot tests numerical qualification and covariance limiting on these same
three cases; it does not replace this frozen audit or produce a new calibration.

To repeat the inventory or a targeted diagnostic, choose a new output path:

```sh
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 .venv/bin/python research/momentum/audit_baselines.py --output NEW_INVENTORY.json
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 .venv/bin/python research/momentum/audit_baselines.py --target D45 --output NEW_D45_AUDIT.json
```

Targets are `D45`, `E-SSE`, `E-WSW` and `C1H`. Reruns use the installed native module and the original
height-based baseline turbulence settings. Recorded baseline reproduction time includes an additional
trace solve, so the reports are not a paired performance benchmark. No baseline has been replaced,
no v2 calibration has been created, and no P2 candidate has been scored.

The covariance pilot's specification is `covariance_pilot_protocol_v1.json`, recorded before its
runs. It compares float64 multiplier stopping at 1.2e-7 with a 100-times tighter 1.2e-9 reference,
with budgets eight times the original caps and unchanged relaxation 1.78. Pilot limits are 1e-4
for maximum normalized full-field velocity change and receptor K/K_T change, with identical K_T
support between tolerances. These test stopping stability on three B0 cases; the native top-band
mass limitation is recorded separately and does not disappear when multiplier stopping passes.

The isolated cap uses alpha = min(1, k_bound/k_raw) and scales both k and nu_t by alpha before
assembling the constitutive tensor. Thus R_capped = alpha R_raw, up to roundoff. The anisotropy,
final spectral magnitude bound and stress-validity rules are unchanged. This is a covariance
limiter: after limiting, it does not retain the uncapped relation k = (nu_t/(cPope*ell))². It cannot
repair a raw tensor that was already indefinite. The trace patch preserves the original pre-cap
viscosity for the explicitly diagnostic uncapped reconstruction.

```sh
.venv/bin/python research/momentum/native/build_research.py --variant covariance
# Use the new root printed by the build; choose new evidence destinations.
.venv/bin/python research/momentum/run_covariance_pilot.py --research-root RESEARCH_ROOT --evidence NEW_EVIDENCE_DIRECTORY
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 .venv/bin/python research/momentum/native/verify_covariance.py --research-root RESEARCH_ROOT --output NEW_MECHANISM_EVIDENCE.json
```

This covariance build is separate from the full-domain wall-distance export build. The pilot uses
the unchanged height-based baseline settings. Large comparison arrays live in a temporary directory;
JSON reports retain field hashes, probe values, exact masks, mass diagnostics, tensor traces and
module identities. Research metadata/fixtures are not a shipping qualification: in the exploratory
regression run, eight frozen physics checks rejected the new native identity and two checks required
invalid tensors that the cap removes (69 other checks passed). The original viscosity-identity trace
test is superseded for this research variant by independent raw-gradient reconstruction and exact
traced/untraced field parity in `native/verify_covariance.py`. No shipping test or fixture was rewritten.
The unchanged installed module passes all 130 tracing, turbulence and momentum tests; the independent
research mechanism checks pass on uniform and stretched grids, including calm wind and speed scaling.
See `evidence/covariance_verification_v1.json` for that verification scope.

The completed pilot is in `evidence/covariance_pilot_v1/summary.json`, with a review snapshot in
`evidence/covariance_pilot_review_v1.json`. All three cases pass at both tolerances. The worst
standard-versus-tight change is 5.54e-7 U_ref over the full velocity field, 1.35e-7 in receptor K and
1.43e-7 in K_T, below the prespecified 1e-4 limits. The cap restores the same nine missing values
(D45: one, E-SSE: one, C1H: seven); all 266 required observations are covered. All 16,914,003 computed
cells have valid covariances at both tolerances, with no enlargement of computed support.

Mean velocity, flags, lengths, computed support, internal k, CoEps, solver/mass diagnostics and
sampling coordinates match exactly between builds. Uncapped-cell stress is unchanged. Previously
valid K_T changes by up to 0.119611 / 0.012784 / 0.103689 for D/E/C, respectively; these model changes
have not been evaluated against observations. The original top-band divergence remains unchanged.
Single research standard solve/extraction calls take 5.92 / 2.32 / 93.83 s with monitoring and tracing,
versus 6.59 / 2.39 / 96.42 s installed; these unrepeated timings exclude preparation and do not
establish a performance improvement.

This pilot stopped for review before the subsequently authorized full B0/B1 qualification below.
The v1 manifest, observation masks and all 184 original baseline records remain unchanged.

The full qualification uses the same covariance build and paired float64 tolerances, with the
original geometry, directions and frozen populations. `full_qualification_protocol_v1.json` was
recorded before the runs. Reproduce into a new directory with:

```sh
.venv/bin/python research/momentum/run_full_qualification.py --research-root COVARIANCE_ROOT --evidence NEW_DIRECTORY --jobs 2
.venv/bin/python research/momentum/review_full_qualification.py --evidence NEW_DIRECTORY --output NEW_REVIEW.json
```

`evidence/full_qualification_review_v1.json` records the completed 184-case matrix: **all 368
solves converge before their budgets**, and all 184 pairs pass stopping, covariance and applicable
observation-support checks. Maximum standard-to-tight differences are 5.92e-7 U_ref over the full
velocity field, 1.78e-7 in K, 2.09e-7 in K_T, 1.46e-7 in the available B1 product, and 8.94e-8 in
normalized split-fibre velocity components; the prespecified limit is 1e-4.

| Grid | Model | Passing pairs | Restored K_T values | Maximum ΔU/U_ref | Standard top-band maximum (s⁻¹) |
|---|---|---:|---:|---:|---:|
| 2 m | B0 | 46 | 6 | 5.55e-7 | 0.183069 |
| 2 m | B1 | 46 | 0 | 5.56e-7 | 0.225790 |
| 1 m | B0 | 46 | 24 | 5.92e-7 | 0.269722 |
| 1 m | B1 | 46 | 3 | 5.92e-7 | 0.377256 |

All 33 missing K_T values are restored. The 15,352 required K_T predictions, 17,124 K predictions,
6,402 applicable B1 products and 132 split-fibre vectors are finite at both tolerances. Original
requested/sampled locations and sampling methods match exactly, as do the frozen masks. Geometry,
computed support and mixing length are identical between tolerances. Across the 184 cases there
are 1,318,605,960 computed covariance cell instances **at each tolerance**, with zero invalid
covariances; the independent minimum eigenvalue is positive, and the largest spectral-radius/bound
ratio is 1.0000000594. These counts do not include uncomputed boundary cells.

Standard iterations range from 1,863–4,794 at 2 m and 6,873–17,237 at 1 m; the tight references
need at most 6,431 and 23,804 iterations, respectively. Median standard solve/extraction calls are
2.56 / 3.38 s for 2 m B0/B1 and 72.46 / 86.85 s for 1 m B0/B1. These are unrepeated calls with
monitoring and concurrent workers, excluding preparation and independent field analysis; they
are not qualified performance benchmarks. The paired campaign took 3.39 hours with two four-thread
qualification workers; observer diagnostics also overlapped some runs. All three earlier pilot
cases reproduce their recorded field hashes, spectral extrema and diagnostics exactly at both
tolerances in this campaign.

The worker retains conservative raw flags for C's table-based B1 wake product: wake arrays exist,
but the C inflow table has no TKE measurements, so that product is unavailable in both the original
and research records. The review implements the protocol's **wherever available** clause using
that absent source data. It preserves the raw flags, does not substitute fitted inflow TKE, and
retains every frozen observation in the required K and K_T checks. All 18 C B1 case flags remain in
the raw evidence (166 raw passes); the review identifies their unavailable source observable
explicitly. The B1 product remains required where the inflow table supplies TKE, including every
E case.

The top-band observer exposes a pressure/face inconsistency. The last solved cell row includes
the upper-neighbour multiplier, which remains zero in the highest physical layer. However,
`SolverState::face_value` excludes the separating upper w face from projection and exports its
initial value. The row-implied omitted correction accounts for the measured top-band divergence.
The observer only evaluates that term in arithmetic: it does not alter the pressure solve or faces.
Exact field hashes and diagnostics against the qualification build check that observation is inert.

For D45 at 2 m, tightening the stopping tolerance by 100 changes top-band maximum divergence only
from 0.117984056 to 0.117983848 s⁻¹. The completed top-band equation residual falls from 6.61e-9
to 6.38e-11, while subtracting the omitted term in arithmetic leaves at most 4.68e-7 s⁻¹.
E-before-SSE and B1 D0 show the same mechanism, with top-band maxima of 0.0134890 and 0.202703 s⁻¹.
The full matrix's worst case is B1 D0 at 1 m: 0.377256 s⁻¹. The same omitted term accounts for
all 345,644 assessed band cells to within 4.85e-7 s⁻¹, with exact recorded field-hash and diagnostic
parity. The complete matrix's interior maximum is 1.28e-6 s⁻¹, and tighter stopping changes the
reported top-band maximum by at most 6.04e-7 s⁻¹. `evidence/top_band_assessment_v1.json` collects
the eight observations and observer verification; `evidence/full_qualification_verification_v1.json`
records the preservation and verification scope.

This separates the boundary inconsistency from incomplete iterative convergence and covariance
limiting. The highest physical layer and lateral strips are excluded from native solved-cell mass
assessment; the reported flux is not a complete outer-domain conservation certificate.

Adding four 8 m upper layers to D45 moves the assessed band from 111.61–119.61 m to
143.61–151.61 m and reduces its maximum divergence to 0.0281002 s⁻¹ without removing the mechanism.
It changes required receptor K by up to 0.003302 and K_T by 0.003216. This is a separately labelled
domain-sensitivity experiment, not a replacement baseline. An empty-domain horizontal log-profile
control has exactly zero residual and divergence; it uses z0=0.03 m because the measured D fit puts
the empty-domain turbulence reference below the first cell, and is not a matched-profile control.

A boundary repair must define the highest physical layer, pressure condition and exported normal
flux together. It also needs correctly scaled coefficients for that layer: the current operator
deliberately leaves its unsolved shell coefficients unscaled. Applying the missing face correction
alone would transfer imbalance into the unsolved layer. Cropping the diagnostic band or silently
increasing the domain is not a validated repair. That review point preceded the separately
authorized boundary-consistency pilot below.

The **boundary-consistency pilot** uses a new isolated copy of the covariance-cap build. Its
prespecified contract solves every physical vertical layer on the existing lateral-interior
footprint. The multiplier is zero at the physical top face, at distance dz/2 from the highest cell
centre. The highest upper coefficient is `m = open_fraction/(dz*(dz/2))`, and the exported top
velocity is `w0_top - 0.5*m*dz*lambda_highest`. Wall eligibility, coefficient scaling, compact
tables, RHS, iteration bounds, completed residuals and face projection all follow that contract.
There is no allocated upper ghost cell or out-of-bounds upper-neighbour access. Ground treatment
and the existing lateral boundary-cell strips are retained; those strips are explicitly observed.
This is a zero **pressure-correction multiplier**, not a validated physical pressure measurement.
Float32 solves and velocity-estimate stopping are rejected in this research variant.

`boundary_pilot_protocol_v1.json` was recorded before the runs. Reproduction uses new output paths:

```sh
.venv/bin/python research/momentum/native/build_boundary_pilot.py --covariance-root COVARIANCE_ROOT
BOUNDARY_ROOT/build/check_boundary_pilot
.venv/bin/python research/momentum/run_boundary_pilot.py --research-root BOUNDARY_ROOT --evidence NEW_DIRECTORY
```

`evidence/boundary_pilot_review_v1.json` records four cases and eight converged solves, at the same
1.2e-7 / 1.2e-9 float64 stopping tolerances. All four pairs pass stopping, covariance, required
support and solved-column boundary checks. The former top band and the newly solved highest layer
are both retained in the evidence, preventing a diagnostic-layer relabelling from hiding the defect.

| Case / grid / model | Previous band maximum (s⁻¹) | Same band after change (s⁻¹) | Highest layer maximum (s⁻¹) | Standard / tight iterations |
|---|---:|---:|---:|---:|
| D45 / 2 m / B0 | 0.117984 | 4.50e-7 | 4.50e-7 | 3,766 / 5,313 |
| E-after-WSW / 2 m / B1 | 0.225790 | 3.50e-7 | 3.34e-7 | 2,564 / 3,433 |
| D0 / 1 m / B1 | 0.377256 | 4.88e-7 | 4.82e-7 | 15,732 / 21,677 |
| C1H / 1 m / B0 | 0.00285835 | 4.80e-7 | 4.77e-7 | 12,983 / 19,595 |

The table uses standard-tolerance geometric face divergence. Across both tolerances and all solved
layers, the maximum is 9.54e-7 s⁻¹, below the prespecified 1e-5 s⁻¹ limit; the discrepancy from half
the completed pressure residual is also below 9.54e-7 s⁻¹, consistent with float32 coefficients and
exported faces. Materialized faces exactly match solver observations, and the exported physical-top
velocity exactly matches the declared condition. Independent sums of cell flux and outer-face flux
agree to floating-point summation precision.

Maximum standard-to-tight changes are 5.21e-7 U_ref over the full velocity field and 1.45e-7 in
required observables, below 1e-4. At each tolerance, all 365 required K, 332 K_T, 179 applicable B1
products and 33 split-fibre vectors are finite. All 33,754,821 computed covariance cells are valid
at each tolerance. Geometry flags, computed support and mixing length exactly match the previous
covariance qualification; frozen masks and requested/sampled locations and methods also match.
This does not establish improved wind accuracy. The new boundary changes required K / K_T by up to
0.003253 / 0.003169, the available B1 product by 0.003389, and split-vector components by 0.000513.
Those changes are recorded without scoring against measurements.

The **complete outer domain still fails to conserve mass**. The retained lateral strips are
unsolved: their maximum divergence is 1.468 / 1.111 / 5.432 / 0.1424 s⁻¹ for the table's four cases.
Outward net flux over all physical outer faces is respectively 1,663.82 / 16,925.12 / 26,773.33 /
102.31 m³/s at the standard tolerance. These totals include the highest layer and lateral strips;
they are not the small solved-column flux residual. The new physical-top correction allows flow
through the top, while lateral outer faces retain prescribed velocities and the lateral pressure
values are imposed at boundary-cell centres. Consequently, removing the top mismatch alone does
not provide a consistent full-domain boundary treatment. No strip is cropped or removed from
the review.

Read-only controls on the prior covariance build observe these same outer faces and verify exact
recorded velocity/geometry/turbulence-property hashes, uncapped-stress hashes and solver diagnostics.
D45 already has 1.46758 s⁻¹ lateral divergence before the change, despite zero net outer flux.
That zero integral does not establish local conservation: the old top-band defect and strip
imbalances can cancel. The fine D0/B1 control likewise has 5.43159 s⁻¹ lateral divergence before
the change versus 5.43171 s⁻¹ afterward, while net outer flux changes from zero to 26,773.33 m³/s.

Eight independent manufactured pressure/flux checks cover uniform and stretched grids, both SOR
orders, compact/explicit coefficient parity, a solid highest cell, nonzero top vertical inflow,
calm flow and a horizontal empty field. All eight pass in both release and ASan/UBSan builds;
LeakSanitizer is unavailable on this platform and was disabled. The initial test's exact comparison
with ideal coefficients was corrected to allow 2e-8 for stored float32 coefficients, with no physics
change. The preserved logs document that correction. Covariance reconstruction, traced/untraced
field parity, calm flow and speed scaling also pass on both fixture grids. The unchanged installed
module passes all 26 frozen-acceptance tests. These checks do not qualify the research cap's separate
shipping physics fixtures or common-postprocessor identity.

The paired four-case campaign took 541.65 s with two four-thread workers. Standard iteration counts
increase by 0.3–7.8% against the previous boundary. Solve/extraction times include full-height
diagnostics and overlap other work, so they are not performance benchmarks. The 184-case matrix
has not been rerun with this boundary variant.

`evidence/boundary_pilot_verification_v1.json` pins the checks and preservation evidence;
`evidence/m_setup_audit_v6.json` records the new review point. The frozen v1 manifest/masks,
all original records, measurement/evaluator sources, and shipping sources/module are unchanged.
The next review must settle lateral pressure and normal-velocity conditions, including whether
the boundary-cell strips are physical solved cells or explicitly prescribed reservoirs. A further
research pilot should establish complete-domain flux consistency before another full qualification
or a separately versioned calibration. That step stopped before the separately authorized lateral
pilot below; no new calibration, accuracy score or shipping adoption was created.

The **lateral pressure/normal-velocity pilot** solves every physical fluid cell, including all
boundary-cell strips, corners and the highest layer. Zero pressure-correction multiplier is
specified at each of the four physical lateral faces, retaining the same top-face condition.
Boundary coefficient distances are dx/2 or dy/2; the exported normal correction uses that same
distance. No multiplier is read outside the cell array. The ground remains impermeable and solid
faces remain closed. The physical domain, observation coordinates and masks are unchanged.

This is an open correction boundary: initially inflowing lateral faces can change normal velocity.
It does not independently impose fixed inflow or choose inlet/outlet types from the initial wind.
The observer records the signed and pointwise absolute flux on every exterior face, changes in
normal velocity, initially/finally inflowing area and local sign reversals. Global mass monitoring
now includes the same complete physical cell population; strips are also reported separately.

Compact storage represents nine horizontal locations (interior/low/high on each axis), with the
six open-face masks for each. The per-cell lookup becomes uint16 instead of uint8, retaining
compact coefficients at the physical boundaries. Independent manufactured checks compare this
path with explicit coefficients. Float64 is required; velocity-estimate stopping and diagnostics
remain rejected because they are outside this pilot's qualification.

`lateral_pilot_protocol_v1.json` records the contract and limits before any runs. Reproduce with
new output paths:

```sh
.venv/bin/python research/momentum/native/build_lateral_pilot.py --boundary-root TOP_ONLY_ROOT
LATERAL_ROOT/build/check_lateral_pilot
.venv/bin/python research/momentum/run_lateral_pilot.py --research-root LATERAL_ROOT --evidence NEW_DIRECTORY
.venv/bin/python research/momentum/review_lateral_pilot.py --evidence NEW_DIRECTORY --output NEW_REVIEW.json
```

`evidence/lateral_pilot_review_v1.json` records **four passing pairs and eight converged solves**.
Every physical fluid cell is included: 34,709,365 cell instances at each tolerance, including
347,328 lateral-strip cells and 912 corner-column cells. Native global mass counts match the
independent flag counts exactly. No physical layer, strip or observation is cropped.

| Case / grid / model | Previous strip maximum (s⁻¹) | New strip maximum (s⁻¹) | Previous outer net flux (m³/s) | New outer net flux (m³/s) |
|---|---:|---:|---:|---:|
| D45 / 2 m / B0 | 1.46831 | 4.54e-7 | 1,663.82 | −0.04119 |
| E-after-WSW / 2 m / B1 | 1.11063 | 3.13e-7 | 16,925.12 | −0.02463 |
| D0 / 1 m / B1 | 5.43171 | 4.87e-7 | 26,773.33 | −0.17106 |
| C1H / 1 m / B0 | 0.14236 | 4.76e-7 | 102.31 | −0.10979 |

The table compares standard-tolerance results with the top-only boundary pilot, on identical
physical domains. Maximum divergence over all physical fluid cells and both tolerances is
1.014e-6 s⁻¹, below the prespecified 1e-5 limit. The worst relative outer imbalance is 2.10e-7,
below 1e-6; its denominator is the sum of **pointwise absolute** flux over all exterior faces.
At the tighter tolerance, the largest absolute outer net flux is 0.001993 m³/s and the largest
relative imbalance is 2.45e-9. Independent geometric cell-flux and exterior-face sums differ by
at most 4.91e-10 m³/s. Exported faces exactly match solver observations and the declared pressure
conditions, and the ground flux stays exactly zero. The maximum discrepancy between geometric
divergence and half the pressure residual is 9.84e-7 s⁻¹; coefficients and face output remain
float32. These are pilot numerical conservation checks, not a replacement for frozen acceptance
gates or physical boundary validation.

Maximum standard-to-tight differences are 5.55e-7 U_ref over the full velocity field and 1.72e-7
in required observables, below 1e-4. All 365 K, 332 K_T, 179 applicable B1 products and 33
split-fibre vectors are finite at each tolerance; all 33,754,821 computed covariance cell
instances are valid. Geometry, computed turbulence support, mixing length, frozen observation
masks and requested/sampled locations and methods remain exact. Against the top-only variant,
required K / K_T change by at most 0.000401 / 0.000384, the B1 product by 0.000282 and split-vector
components by 0.0000727. No observed accuracy score is computed.

The remaining review concerns the **physical choice of boundary conditions**. Maximum normal
velocity corrections are 2.648 / 2.126 / 4.965 / 0.141 m/s in the table's order. In fine D0/B1,
the largest correction is 74.5% of U_ref, west-face inflow decreases by 3.69%, and 880 east-face
locations reverse into local inflow, covering 805 m² (1.12% of that face). D45 has 62 sign changes
on initially non-tangential lateral sides. E and C have none on such sides. These fields are
mass-consistent, but this experiment does not show that the open correction condition is more
accurate than fixed-inflow/open-outflow alternatives or a domain with greater clearance.

Raw sign-change counts are retained. C and D0 have initially near-tangential north/south faces
with normal speeds around floating-point zero; their raw sign flips are not meaningful
inlet-to-outlet reversals. The review labels a side near-tangential when its maximum initial
normal speed is at most 1e-6 U_ref. This reporting-only label changes no field, observation mask,
mass check or pass threshold, and avoids dividing relative inflow changes by near-zero flux.

Eight manufactured checks pass in both release and ASan/UBSan builds, covering both SOR orders,
uniform/stretched grids, all boundary locations, boundary-touching solids, independent pressure
recovery, compact/explicit parity, calm flow and horizontal empty flow. Covariance construction,
traced/untraced fields and speed scaling pass on both fixture grids. The original fixed-stop
covariance fixture enables velocity-estimate diagnostics and is deliberately rejected by this
variant; a separate harness uses multiplier-change stopping at 1e-12, capped at 64 sweeps, and
verifies equal work for both nonzero speeds. The original fixture and physics are unchanged.
All three unsupported-mode guards pass, and all 26 acceptance tests pass on the unchanged
installed module. LeakSanitizer remains unsupported and disabled; ASan/UBSan cover the native
manufactured cases, not the large campaign.

Standard / tight iteration counts are 3,771 / 5,319; 2,566 / 3,435; 15,738 / 21,687; and
13,024 / 19,665 in table order. Standard counts rise only 0.04–0.32% versus the top-only pilot.
All four cases retain compact storage, with measured coefficient storage of 4.16–39.04 MB.
Standard solve/extraction calls take 7.77 / 4.52 / 236.34 / 136.07 s; the paired campaign takes
565.03 s with two four-thread workers. These unrepeated times include complete-domain
observations and concurrent work and are not qualified benchmarks.

`evidence/lateral_pilot_verification_v1.json` pins the checks;
`evidence/m_setup_audit_v7.json` is the new review point. All 577 pinned prior source/evidence
files, all 184 original baseline records, the frozen manifest/masks, measurement/evaluator
sources and shipping module remain unchanged. Review the recorded boundary inflow changes and
local re-entry before choosing whether to compare inflow/outflow conditions and domain clearance.
The full 184-case qualification and common-postprocessor/physics-identity work remain before
any separately versioned calibration. This step stops here: no new calibration, accuracy scoring
or shipping adoption.

The full-domain wall-distance length is available in a separate research build. From the repository
root, run `.venv/bin/python research/momentum/native/build_research.py`; the command prints the
temporary research root and its extension hash. Then run
`.venv/bin/python research/momentum/native/verify_research.py --research-root RESEARCH_ROOT
--evidence NEW_EVIDENCE_PATH` to compare the installed and research modules in separate processes.
The editable package's import finder otherwise redirects both to the installed extension. Evidence
paths are opened exclusively. The recorded comparison is in `evidence/full_domain_mixing_v1.json`: empty, near-wall,
stretched and dense-canopy cases have complete nonnegative fluid lengths, exact parity on all
previously computed interior lengths, and unchanged velocity, TKE and turbulence-validity fields.
The 200×200×30 canopy gained 63,084 missing values. Seven sequential four-thread native preparations
in `evidence/full_domain_mixing_timing_v1.json` have medians 0.1766 s installed and 0.1710 s research;
the small difference is indicative only, not an integrated P2.9 timing qualification. One-sweep urban
fields in this export check are unconverged and are not wind-accuracy evidence.

The adapter-backed mechanism runner uses the same research extension and a separate empty-domain
export on the identical grid. `evidence/m_setup_empty_native_v1.json` records exact source parity,
zero empty-flow residual and no change after 100 steps. `evidence/m_setup_urban_c5_v1.json` records
a maximum receptor ΔK of 7.26e-7 between 2 and 10 m/s after 50 steps on the blocked case (eight valid
receptors; threshold 1e-4). `evidence/m_setup_dense_smoke_v1.json` records all 50 dense-canopy steps,
median 2.187 s/step, peak RSS 2.404 GB and passing mass diagnostics. The 50-step momentum states
are not steady-converged; the final C5 and residual gates remain later. The baseline convergence/K_T
audit, three-case research pilot and full B0/B1 numerical/covariance qualification are complete.
The lateral boundary contract and distinct common-postprocessor qualification remain for review before
creating a separately versioned calibration. No new calibration or accuracy score was created.

A candidate JSON uses schema `momentum-candidate-v1`, `acceptance_manifest_sha256`, `stage`
(`M3` or `M6`), `resolution_m`, and `predictions`. Each prediction dataset contains explicit `ids`,
`labels`, boolean `run_ok`, and `values` with `(probe, direction)` arrays for `K` and `K_T`.
The D split-fibre dataset also needs normalized `velocity` with three components. Partial arrays
are aligned by IDs and labels; their missing entries remain inconclusive. The common `postprocessor`
declaration must match the frozen height-based settings, baseline native hash, and supplied-field
parity evidence. Without M1c-hook parity, supplied-field K_T is unavailable.

Optional fields support enhanced-mode fast-comparator selection, additional arm/reference models,
the complete retained external-reference envelope and H09. An external fallback replaces only
G1 and G2's change checks, retains G2's FB/R checks, and must qualify against every retained
refinement. G9 additionally needs the separately preregistered unseen measurement campaign;
an experimental M6 pass never changes defaults. Timing and numerical gates remain separate.

**What `main` provides without native changes.**

- The solid mask: `WindResult.cell_flags`, with flags 0 and 2 solid.
- `WindResult.z_faces`.
- The interior closure length: `WindResult.turbulence.mixing_length`, QES-Turb's ℓ = 0.4 × its
  geometry distance, when the run requests `wind.Turbulence(mixing_length="wall_distance")`.
  `Turbulence()` defaults to height. The installed module's lateral shell and top physical layer
  remain uncomputed NaN; the isolated research extension fills those geometric lengths without
  changing the computed/stress-valid support of QES-Turb.
- The diagnostic field at cell centres: `WindResult.velocity`.

**What it does not provide.**

- QES-Turb on a supplied field (M1c-hook), needed for the common K_T observable of candidate fields.
- QES's face velocities and stencil coefficients. Only optional arm AΔ needs them (M1c-native,
  after A0 qualifies and AΔ is tried under G11); see the reference patch.
- A "project this field with fixed-flux faces" entry point (M5).
