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
const char *solver_policy_revision();
bool solver_policy_build_supported();
std::array<int, 3> core_grid_shape(int nx, int ny, int nz);
}
