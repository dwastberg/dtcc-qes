# Michelstadt held-out harness: plan

2026-12-20. This harness serves phase 5b of the [skewed vortex plan](SKEWED_VORTEX_PLAN.md#phase-5b-the-along-street-profile-as-an-upper-bound). The AIJ cases have all been seen: C influenced the phase 5b design. Michelstadt is the primary held-out source for any default decision on the capped along-street profile.

## Why Michelstadt

- **Wind tunnel, not CFD.** It measures speed as well as direction. dtcc-sim, which you trust mainly for direction, cannot provide that.
- **A street network like the cities QES is used on.** It is an idealized central-European city: block buildings with courtyards, flat roofs (Michelstadt 1) of 15, 18 and 24 m full scale, and streets of several widths at several angles to the wind. That gives oblique and parallel streets in the same field, which is what phase 5b changes.
- **Two horizontal velocity components (2D LDA).** Both the speed and the direction scores of the phase 0 rule can be computed.
- **Unseen.** No QES development has used it.

## What is known and what is not

| Item | Known | Source |
|---|---|---|
| Facility and scale | Hamburg EWTL, WOTAN tunnel, 1:225 | Hamburg EWTL data-sets page; Berbekar et al. (HARMO 16) |
| Geometry | Flat-roof variant (Michelstadt 1) and a slanted-roof variant; geometry described in Hertwig et al. (2012) | Hamburg EWTL page; Berbekar et al. |
| Measurements | Time series at horizontal planes, vertical profiles and points in street canyons; 2D LDA for velocity, FID for concentration | Hamburg EWTL page; Berbekar et al. |
| Wind directions | Two, in the COST ES1006 set | Hamburg EWTL page |
| Access | Data zipped and password protected; the password comes from the lab (ewtl.mi"AT"uni-hamburg.de). The COST ES1006 Michelstadt set also requires a signed Data Policy Agreement. Users are asked to cite the work. | Hamburg EWTL page |
| Point count, heights, LDA components per point | **Not confirmed**: to be read from the data documentation | — |
| Reference speed and height, inflow profile | **Not confirmed**: one LES study quotes 6.1 m/s at 100 m full scale for BL3-3 | arXiv 2502.13672 (secondary) |

## Step 0: data (needs you)

1. Ask the lab for the CEDVAL-LES Michelstadt and/or COST ES1006 Michelstadt password, and sign the Data Policy Agreement if they require it for the set you take. Contacting the lab and signing an agreement are yours to do. I will not send anything on your behalf.
2. Put the archive under `validation/MICHELSTADT/` in the validation worktree, which is ignored like the AIJ data, and record its source and hash.
3. Before any QES run, I read the documentation and fill in the unknowns above. **Stop rule:** if the data has no points within about 0–6 m full scale in streets, or only one velocity component, Michelstadt cannot judge a pedestrian-level change. I then report this and do not run it.

## Step 1: harness (data in, no QES runs)

The work follows `validation/aij/` and reuses its runner, comparisons and `gates.py`:

- **Geometry:** read the building outlines and heights into a city at full scale (model coordinates × 225). Check them against the published layout: building count, courtyard count, heights 15/18/24 m. Courtyards are handled since 29aeee5 (ring-aware area and distance). Report any building the footprint cleaning merges or drops.
- **Inflow:** a log profile fitted to the documented approach profile, with z0 and u* from the data, not tuned. The reference speed is the documented reference at its height. The fit and its residual are recorded before any city run.
- **Points and conventions:** probes at the documented full-scale positions. The flow angle convention is checked against the documented approach direction: the free-stream probes must point along the inflow, as was done for the inferred sign flip in Case B.
- **Quantities:** mean speed and direction from (u, v) at each point, normalized by the reference speed. Turbulence is reported but not gated, because QES's k is known to be biased low.
- **Grid:** 2 m and 1 m, converged settings as in the AIJ campaigns, all directions in the data.
- **Harness acceptance, before scoring any model:** an inflow-only run (no buildings) reproduces the approach profile at the probes to within the fit residual. The production run completes and every probe is assigned to a fluid cell. A probe in a solid cell is reported and excluded by a rule written before scoring: moved at most one cell, otherwise dropped.

## Step 2: scoring (declared now, before any data is seen)

- **Arms:** production and bound (`street_axis_v1` + `mw_cap_v1`), the same runs as the AIJ phase 5b campaign.
- **Speed:** q (hit within 25 % or 0.05), R and |bias| on mean speed. The comparison is paired, with a bootstrap over points (resampling streets, so that points in the same street stay together), 2000 resamples, seed 20261204. Margins are the AIJ ones: q and R 0.03, |bias| 0.02.
- **Direction:** the share of points with an angle error ≤ 30°, at points whose measured speed is ≥ 0.1 U_ref. The paired change must not be significantly below −0.03.
- **Per street class:** results reported separately for streets at < 22.5°, 22.5–67.5° and > 67.5° to the wind, by the geometry, classified before any run. These are reported, not gated.
- **Verdict:** Michelstadt passes if there is no harm on speed or direction at either spacing. Benefit is reported, but a default decision does not need it beyond the AIJ benefit rule.

## Step 3: report

Write `docs/MICHELSTADT_RESULTS.md` with the data provenance, the harness acceptance, the verdict per arm and spacing, the per-street-class table, and cost. Add a row to the phase 5b decision in the skewed vortex plan.

## Effort and risks

- **Effort:** the harness is similar to the Case C adapter: about a day once the data and its documentation are in hand. The campaign adds about 4 runs per direction per arm per spacing.
- **Risk: the data format is unknown until it arrives.** The stop rule in step 0 covers data that cannot judge pedestrian level.
- **Risk: the courtyards and narrow streets at 2 m.** If most canyon points are less than two cells from a wall at 2 m, the 1 m spacing is the primary one, and the 2 m results are reported only. That will be decided from the geometry in step 1, before any score.
