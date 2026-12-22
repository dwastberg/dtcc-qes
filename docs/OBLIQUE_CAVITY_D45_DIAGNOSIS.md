# Oblique cavity: diagnosis of the AIJ Case D 45° loss

2026-12-22, after phase 4 and before the default decision; the user asked for it. Plan: OBLIQUE_CAVITY_PLAN.md rev 3.
- **Script.** `dtcc-sim-comparison/oblique_cavity_d45.py`.
  - It re-solves D at 45° with the phase 4 campaign's exact inputs.
  - It traces the zone writes read-only, as R1 did.
  - It assigns §4 strata with phase 2's code.
  - It attributes the campaign's loss to groups of probes.
- **Output.** `dtcc-sim-comparison/output/oblique-cavity/d45/`.
- **Status.** Diagnosis only: nothing was changed.

## The loss

At D 45° (wind from 225°) the two settings are identical, because every face is at 45°. Against production, in the instrument view:

| Spacing | R: production → cavity setting | Hits |
|---|---|---|
| 2 m | 0.570 → 0.464 | 29 → 28 |
| 1 m | 0.568 → 0.465 | 33 → 26 |

These are the rows flagged in phase 4 as significant but not resolvable. They are not harm.

## Summary

**There is no bug, and no single mechanism.**
- **The cavity write is as declared.** The reflected write keeps |U|, reverses the normal component and keeps the along-face component.
- **The loss is spread over four groups of probes,** in roughly equal shares:

  | Group | Probes |
  |---|---|
  | Taller-neighbour stratum | 5 |
  | Rear-corner diagonals | 4 |
  | Clean stratum | 2 |
  | Outside the cavity, moved by the solve | 6 |

  - Putting production's values back into any one group recovers only 0.016–0.034 of the 0.106 drop in R.
  - Putting them back into all four recovers nearly all of it (R 0.558 against production's 0.570).
- **Only the taller-neighbour group is a regime the plan already knows.** In demo 225° on dtcc-sim, reflection is also worse there on direction. The other three groups are new, and specific to D's geometry: a dense array of square blocks at exactly 45°, around a 100 m tower.

## The geometry

D's blocks are 40 × 40 × 10 m. The 25 × 25 × 100 m tower stands in one block's place, at the origin, in an open square. The streets are:
- 20 m (north–south, x −40…−20);
- 10 m (east–west, y ±20…30);
- 30 m (north–south, x 20…50).

With wind from 225°, every building's north and east faces are lee faces at 45°.

## Where the arms act

Moved means a change of more than 0.05 in K. 17 measured probe-directions moved, at both spacings, and the trace shows which zone wrote each probe's cell.

| Group | Probes | Written by | Production → reflected, mean \|error\| (2 m) |
|---|---|---|---|
| Taller-neighbour stratum | 8, 9, 34, 38, 44 | lee cavities of blocks b41 and b33, 12–23 m from the tower | 0.101 → 0.156 (all 7 taller probes) |
| Rear-corner diagonals (excluded from the strata as corners) | 7, 12, 47, 52 | b41, b32, the tower and b33 | 2 better, 2 worse (below) |
| Clean stratum | 13, 14 | lee cavity of b32, 30–40 m from the tower | 0.108 → 0.166 (all 4 clean probes) |
| Outside the cavity, or behind or beyond it | 31, 46, 50, 59 (not cavity); 35 (behind the tower's writes); 49 (> 12 m) | the solve only, or the tower's cavity | moved by the projection |

**Contribution to the loss.** Each group's probes were set back to production's value in the reflected field, and R and hits recomputed:

| Reverted group | R at 2 m | R at 1 m | Hits at 1 m |
|---|---|---|---|
| none (reflected) | 0.464 | 0.465 | 26 |
| taller | 0.480 | 0.481 | 27 |
| rear corners | 0.487 | 0.486 | 27 |
| clean | 0.487 | 0.488 | 27 |
| outside cavity / other | 0.498 | 0.496 | 26 |
| all four | 0.558 | 0.555 | 29 |
| production | 0.570 | 0.568 | 33 |

## The four mechanisms

1. **Taller neighbour (5 probes).** In the 20 m street, the east faces of blocks b41 and b33 are 12–23 m from the 100 m tower. The probes are measured fast there (0.36–0.64), because the tower's windward downwash spills into the street.
   - Production is close, with 4–5 of 7 hits.
   - Reflected writes flow along the wall, to the north, and slows the probes. At probe 8 the solved K falls from 0.32 to 0.15.
   - This is §4's taller-neighbour regime, which the plan leaves unmodelled. The gate does not touch it, because the faces are at 45°.
   - dtcc-sim agrees on direction. In demo 225°'s taller stratum, reflected is robustly worse than legacy (median error −11°/−22° on the coarse/fine meshes, 600 points, phase 2), and R2 found the same pooled.
   - So AIJ speed and dtcc-sim direction agree: near a much taller building, the reflection hurts.

2. **Rear-corner diagonals (4 probes).** At exactly 45° on a square block, the two lee faces' reflected flows both run along the wall toward the same rear corner, and both into the wall.
   - Where their writes meet, on the diagonal, the cell gets a small velocity in the wind's direction: (+0.08, +0.08) to (+0.27, +0.27). Legacy writes a full reverse flow, (−0.98, −0.98).
   - After the solve, the effect splits:

     | Probe | Measured | Production | Reflected | Better |
     |---|---|---|---|---|
     | 7 | 0.570 | 0.412 | 0.265 | production |
     | 12 | 0.231 | 0.304 | 0.558 | production |
     | 52 | 0.589 | 0.504 | 0.285 | production |
     | 47 | 0.865 | 0.263 | 0.420 | reflected |

   - **The strata never scored this.** These cells are excluded as corners, so phases 2 and 3 on dtcc-sim never tested them.
   - **Phase 1's corner count missed it** (0.4 % of faces with a jump above 45°). At symmetric incidence on square blocks, the two faces' reflected vectors are mirror images, so the rear corner is where they collide.

3. **Clean stratum (2 probes).** Probes 13 and 14 sit beside b32's east face, 30–40 m from the tower.
   - They are measured slow (0.23).
   - Reflected's along-street write speeds them up: from 0.31 to 0.44 and from 0.28 to 0.37.
   - This is the only clean-stratum evidence against the reflection, on AIJ or on dtcc-sim. It is two probes, on speed. It weighs little against the dtcc-sim direction gains on clean faces: 5 of 5 held-out cases, and street +45 from 156° to 17°.

4. **Outside the cavity (6 probes).** The solve carries the change beyond the written cells: probes 31, 46, 50 and 59 are not cavity cells. Most of them get slower (probe 59: 0.72 → 0.65).

## What this means for the default decision

- **Not a bug, and not a reason to change the model now.** Each group carries a quarter to a third of the drop. Removing any one would not bring D 45° back within its own noise.
- **The taller-neighbour regime is the only group with support from both references.** A rule keeping legacy near a much taller building could be stated from §4 without new constants.
  - On D, though, it recovers only R 0.464 → 0.480.
  - It would be chosen after seeing AIJ D, which is a development case. So it would need its own held-out test.
  - R2 found that a per-face rule at the 22.5° boundary does not settle the taller regime. A neighbour rule is a different rule and is untested.
- **The rear-corner collision** is a known artefact now, specific to symmetric incidence on square blocks. Real districts rarely have it, as demo and the streets show, but AIJ D and E at 45° do.
- **The loss stays inside the gates' margins** at both spacings. It costs D 45° accuracy, which the user should weigh against the direction gains on dtcc-sim.

## Options (for the user)

1. **Accept and record.** Decide the default with this known D 45° cost: R 0.57 → 0.46, inside the margins.
2. **Keep the setting opt-in.** Wait for a model of the taller-neighbour regime, which the plan (§7) already lists as unmodelled.
3. **A revision 4: a declared taller-neighbour rule** (legacy for faces with a > 1.5× taller building within 30 m). It would have to be tested on new held-out data, not on D. On D it would recover about a sixth of the loss.
