#!/usr/bin/env bash
# =====================================================================================================
# 06_block_on_slope: a block on a 10 % slope, wind upslope and downslope, flat control, terrain-only runs
# =====================================================================================================
# A 20 x 20 x 10 m block (10 m above the ground at its centre; horizontal roof) standing mid-way up a 10 %
# ramp that rises 32 m between two flat run-ins, with the wind blowing up the slope and down it, the same
# block on flat ground, and 2D runs of the terrain alone and of flat ground. Log approach profile with the
# dtcc-qes defaults (z0 0.1 m, 5 m/s at 10 m above the local ground), realizable k-epsilon with wall
# functions, terrain-following structured meshes with 1 m and 2/3 m cells near the block.
#
# It establishes (TERRAIN_PLAN.md, milestone M1):
#   - how the block's front vortex, roof flow and lee recirculation change on a slope, upslope and downslope,
#     relative to the same block on flat ground;
#   - the flow the terrain alone gives on the same mesh (the terrain-first background), and how uniform the
#     speed 1.5 m above a uniform slope is (the physical reference for the stair-noise milestone M0);
#   - whether the log approach profile stays homogeneous on flat ground;
#   - two meshes for the two-mesh agreement rule.
#
# Runs (12; the 2D runs go first, several at a time):
#   terrain2d_{up,down}_{L1,L067}, flat2d_{L1,L067}             2D, 10-40 k cells, minutes each
#   block_{flat,up,down}_L1                                       3D, about 1.2 M cells, 30-60 min each
#   block_{flat,up,down}_L067                                     3D, about 3 M cells, 1.5-2.5 h each
# Cost (estimate, 14-16 cores): about 7-10 h in total. Each solver run is capped by --budget-hours
# (default 2.5 h); the iteration count is lowered automatically if needed. To get the 1 m results first:
#   ./run_simulation.sh --runs "terrain2d_up_L1 terrain2d_down_L1 flat2d_L1 block_flat_L1 block_up_L1 block_down_L1"
#
# Requirements: openfoam.com (ESI) v2306 or newer with its environment sourced (or OPENFOAM_BASHRC set),
#               MPI for --np > 1, python3 >= 3.8 (standard library only), bash >= 3.2, ~15 GB free disk.
#               Nothing from dtcc-qes is needed; this folder and ../common are self-contained.
#
# Usage:
#   ./run_simulation.sh --smoke          # first: a few minutes, checks the whole toolchain
#   ./run_simulation.sh [--np 16]        # the real runs
#   ./run_simulation.sh --help           # all options
#
# WHAT TO SAVE: one file, printed at the end of the run:
#   SAVE_THIS/06_block_on_slope_complete_<timestamp>.tar.gz      (or ..._INCOMPLETE_... if a run failed;
#                                                     send that one too, it holds the logs)
# It contains results/<run>/fields.npz (full cell fields with cell centres), summary.json (convergence,
# mass balance, y+, forces, headline flow numbers at heights above the local ground), postProcessing/
# (residuals, probes, fluxes, ground-following lines, profiles) and logs/. The raw OpenFOAM directories
# under runs/ are NOT needed afterwards.
# =====================================================================================================

CASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../common/lib.sh
. "$CASE_DIR/../common/lib.sh"
main "$@"
exit $?
