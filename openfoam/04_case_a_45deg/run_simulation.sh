#!/usr/bin/env bash
# =====================================================================================================
# 04_case_a_45deg: AIJ Case A with the wind at 45 degrees, realizable k-epsilon
# =====================================================================================================
# The Case A building with the wind turned 45 degrees (flow towards +x+y; meteorological 225 degrees).
# The building stays aligned with the grid, as dtcc-qes voxelises it; the wind enters through the west
# and south faces and leaves through east and north. Meshes with 2 m and 1 m cells (0.39 M, 1.6 M).
#
# It establishes:
#   - corner streams and the pedestrian-level speed-up for an oblique wind (the largest speed-ups);
#   - directional sensitivity of shelter and wake for the same building.
# There are no wind-tunnel data for this direction: it is a model-to-model comparison.
#
# Cost (estimate, 16 cores): 2 m ~15-25 min, 1 m ~40-80 min.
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
#   SAVE_THIS/04_case_a_45deg_complete_<timestamp>.tar.gz     (or ..._INCOMPLETE_... if a run failed;
#                                                     send that one too, it holds the logs)
# It contains results/<run>/fields.npz (full cell fields), summary.json (convergence, mass balance,
# y+, forces, headline flow numbers), postProcessing/ (residuals, probes, fluxes, profiles, planes) and
# logs/. The raw OpenFOAM directories under runs/ are NOT needed afterwards.
# =====================================================================================================

CASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../common/lib.sh
. "$CASE_DIR/../common/lib.sh"
main "$@"
exit $?
