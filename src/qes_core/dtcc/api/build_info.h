// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <array>

namespace dtcc_qes {
const char *qes_version();
const char *qes_revision();
bool openmp_enabled();
int openmp_max_threads();
const char *cpu_backend();
const char *cpu_sweep_order();
const char *fp_contract();
// Native source and arithmetic identity (CMakeLists.txt); the name predates pedestrian-v1's removal.
const char *solver_policy_revision();
std::array<int, 3> core_grid_shape(int nx, int ny, int nz);
}
