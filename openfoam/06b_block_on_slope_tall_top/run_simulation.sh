#!/usr/bin/env bash
# =====================================================================================================
# 06b_block_on_slope_tall_top: case 06 again with a top and a length that no longer shape the flow
# =====================================================================================================
# Case 06 put a fixed-value top at 200 m, 168 m above the plateau of its 32 m ramp: a 16 % blockage, which
# made its terrain-only flow 15-43 % faster than the inflow on the far plateau upslope and 14-37 % slower
# downslope (docs/TERRAIN_CASE06_RESULTS.md in the dtcc-qes repository).
#
# Stage 1, done 2026-12-08 (now "default": false): the top-height sweep at 200, 500, 1000 and 2000 m. 1000 m
#   passes (0.1 % change to 2000 m). It also showed that the inflow face, 120 m from the ramp's knees, sits
#   in the ramp's pressure field: the fixed-velocity inflow starts 0.2 in Cp above (upslope) or below
#   (downslope) the pressure at the block, and that alone accounts for most of the upslope/downslope
#   difference at the block (docs/TERRAIN_CASE06B_RESULTS.md).
#
# Stage 2, the default (minutes): the domain-length sweep. 2D terrain-only runs upslope and downslope and
#   the flat 2D run, at L1 with the 1000 m top, on x = -L..L for L = 300, 600, 1200, 2400 and 4800 m (cells
#   up to 64 m far from the core), and at L = 2400 m with stage 1's 16 m cells (_h16). 18 serial runs,
#   16-39 k cells each, 5000 iterations.
#     ./run_simulation.sh --np 8
#   Send the result back; the analysis picks the shortest domain at which the terrain-only speed at the
#   block changes by less than 2 % against the next longer one.
#
# Stage 3 (runs marked "default": false; name them with --runs): the block runs at the chosen top and length.
#   They are defined at 2400 m: stage 2 is predicted to pass at 1200 or 2400 m, and a longer domain only adds
#   margin. Only if stage 2 needs 4800 m are they renamed. The recommended set (L1 blocks 2.2 M cells, about 1-1.5 h each on 24 cores; L067 blocks 4.7 M cells, about
#   3.5-4 h each):
#     ./run_simulation.sh --np 24 --runs "block_flat_L1_top1000_x2400 block_up_L1_top1000_x2400 \
#         block_down_L1_top1000_x2400 terrain2d_down_L067_top1000_x2400 flat2d_L067_top1000_x2400 \
#         block_flat_L067_top1000_x2400 block_down_L067_top1000_x2400"
#   Add terrain2d_up_L067_top1000_x2400 and block_up_L067_top1000_x2400 for the full two-mesh set. Stage 2's
#   L1 2D runs are the L1 blocks' partners, so they are not repeated. The solver budget is 5 h per run; the
#   L067 runs may be shortened to their minimum of 2000 iterations by the budget monitor on fewer cores.
#
# Each invocation clears results/ first: keep the SAVE_THIS archive of a stage before starting the next.
# Requirements, usage and WHAT TO SAVE: as 06_block_on_slope (see ../README.md); run --smoke first.
# =====================================================================================================

CASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../common/lib.sh
. "$CASE_DIR/../common/lib.sh"
main "$@"
exit $?
