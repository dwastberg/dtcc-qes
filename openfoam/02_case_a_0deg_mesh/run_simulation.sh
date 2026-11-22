#!/usr/bin/env bash
# =====================================================================================================
# 02_case_a_0deg_mesh: AIJ Case A at 0 degrees, realizable k-epsilon on three meshes
# =====================================================================================================
# AIJ Case A: a 16 x 16 x 32 m prism (1:1:2, b = 16 m, H = 32 m, full scale of the 1:200 tunnel model),
# wind normal to a face, measured AIJ approach profile, guideline domain (5H upstream, 15H downstream,
# 5H sides, top 6H), realizable k-epsilon with wall functions, on meshes with 2 m, 1 m and 2/3 m cells
# around the building (0.35 M, 1.4 M and 3.4 M cells).
#
# It establishes:
#   - how far OpenFOAM itself is from the AIJ wind-tunnel data (the same 186 points dtcc-qes is scored on);
#   - the mesh uncertainty band (refinement ratios 2 and 1.5) on every compared quantity;
#   - what RANS does at the dtcc-qes resolution (2 m), separating resolution from model error;
#   - full 3D fields for the dtcc-qes comparison (speed-up, shelter, recirculation, roof flow, k) and for
#     the boundary-treatment comparison (dtcc-qes on small and large domains against this one field).
#
# Cost (estimate, 16 cores): 2 m ~10-20 min, 1 m ~30-60 min, 2/3 m ~1.5-2.5 h. Each solver run is capped
# by --budget-hours (default 2.5 h); the iteration count is lowered automatically if needed.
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
#   SAVE_THIS/02_case_a_0deg_mesh_complete_<timestamp>.tar.gz     (or ..._INCOMPLETE_... if a run failed;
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
