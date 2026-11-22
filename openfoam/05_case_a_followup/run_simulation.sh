#!/usr/bin/env bash
# =====================================================================================================
# 05_case_a_followup: AIJ Case A follow-ups chosen from the results of cases 01-04
# =====================================================================================================
# Same building, inflow, closure (realizable k-epsilon) and numerics as cases 02 and 04. Three runs:
#   realizableKE_L4            0 deg, 4 m cells near the building (0.10 M cells): what steady RANS gives on
#                              the 4 m coarse grid of the dtcc-qes momentum plan, against the 2/3 m run.
#   realizableKE_L1_qesdomain  0 deg, 1 m cells, on the smaller dtcc-qes Case A domain (3H upwind and to
#                              the sides, 8H behind, top 5H; 1.0 M cells): paired with case 02's L1 run, the
#                              domain error a momentum solver on the dtcc-qes domain would carry.
#   realizableKE_L067_45deg    45 deg, 2/3 m cells (3.9 M cells): the third mesh level at 45 deg, so the
#                              corner speed-up gets a mesh-uncertainty band like 0 deg has.
#
# Cost (estimate from the case 02/04 timings on 14 cores): L4 ~5 min, L1_qesdomain ~30 min,
# L067_45deg ~1.5-2 h. Each solver run is capped by --budget-hours (default 2.5 h).
#
# Requirements: openfoam.com (ESI) v2306 or newer with its environment sourced (or OPENFOAM_BASHRC set),
#               MPI for --np > 1, python3 >= 3.8 (standard library only), bash >= 3.2, ~15 GB free disk.
#               Nothing from dtcc-qes is needed; this folder and ../common are self-contained.
#
# Usage:
#   ./run_simulation.sh --smoke          # first: a few minutes, checks the whole toolchain
#   ./run_simulation.sh [--np 14]        # the real runs
#   ./run_simulation.sh --help           # all options
#
# WHAT TO SAVE: one file, printed at the end of the run:
#   SAVE_THIS/05_case_a_followup_complete_<timestamp>.tar.gz     (or ..._INCOMPLETE_... if a run failed;
#                                                     send that one too, it holds the logs)
# Unpacking it gives SAVE_THIS/results/<run>/ like cases 01-04. The raw OpenFOAM directories under runs/
# are NOT needed afterwards.
# =====================================================================================================

CASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../common/lib.sh
. "$CASE_DIR/../common/lib.sh"
main "$@"
exit $?
