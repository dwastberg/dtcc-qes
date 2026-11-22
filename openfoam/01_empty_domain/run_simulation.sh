#!/usr/bin/env bash
# =====================================================================================================
# 01_empty_domain: Empty domain (2D): does the approach flow survive the fetch?
# =====================================================================================================
# 12 two-dimensional runs (one cell thick): {AIJ Case A tunnel profile, Richards-Hoxey log profile}
# x {realizable k-epsilon, k-omega SST} x {2 m, 1 m, 2/3 m vertical/streamwise grids}, with exactly the
# inflow, ground roughness, wall functions and grids of cases 02-04 but no building.
#
# It establishes:
#   - how much U, k and epsilon/omega drift between the inlet, the building position and the outlet
#     (if the empty domain drifts, building comparisons are contaminated before the building matters);
#   - the incident profile that the building in cases 02-04 actually sees;
#   - eddy viscosity and mixing length versus height, for the dtcc-qes height-based mixing length.
#
# Cost: 2D meshes of 5k-21k cells; the runs are serial and run --np at a time. About 10-30 minutes in total.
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
#   SAVE_THIS/01_empty_domain_complete_<timestamp>.tar.gz     (or ..._INCOMPLETE_... if a run failed;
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
