#!/usr/bin/env bash
# =====================================================================================================
# 03_case_a_0deg_sst: AIJ Case A at 0 degrees, k-omega SST on the same three meshes
# =====================================================================================================
# Identical to case 02 (geometry, inflow, domain, meshes, numerics) except the closure: k-omega SST.
#
# It establishes:
#   - the closure band of steady RANS (realizable k-epsilon vs k-omega SST) on identical meshes;
#   - with case 02, a closure x mesh matrix so closure and mesh effects can be separated.
# A dtcc-qes difference smaller than this band is not evidence for or against dtcc-qes.
#
# Cost (estimate, 16 cores): as case 02, SST often needs somewhat longer to settle.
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
#   SAVE_THIS/03_case_a_0deg_sst_complete_<timestamp>.tar.gz     (or ..._INCOMPLETE_... if a run failed;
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
