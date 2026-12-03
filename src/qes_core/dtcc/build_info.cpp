// SPDX-License-Identifier: GPL-3.0-only
#include "build_info.h"
#include "qes/Domain.h"
#include "pedestrian_policy.h"
#include <algorithm>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace dtcc_qes {
const char *qes_version() { return QES_VERSION_INFO; }
const char *qes_revision() { return DTCC_QES_QES_REVISION; }
bool openmp_enabled()
{
#ifdef _OPENMP
  return true;
#else
  return false;
#endif
}
int openmp_max_threads()
{
#ifdef _OPENMP
  return std::max(1, omp_get_max_threads());
#else
  return 1;
#endif
}
const char *cpu_backend() { return openmp_enabled() ? "OpenMP CPU" : "serial CPU"; }
const char *cpu_sweep_order() { return "red_black"; }
const char *fp_contract() { return DTCC_QES_FP_CONTRACT; }
const char *solver_policy_revision() {return DTCC_QES_POLICY_REVISION;}
bool solver_policy_build_supported() { return policy_build_supported(); }

std::array<int, 3> core_grid_shape(int nx, int ny, int nz)
{
  // Private build smoke check; the owning wind runner is a later step.
  if (nx < 1 || ny < 1 || nz < 1 || nx > 10000 || ny > 10000 || nz > 10000)
    throw std::invalid_argument("Grid dimensions must be between 1 and 10000");
  qes::Domain domain(nx, ny, nz, 1.0f, 1.0f, 1.0f);
  const auto [x, y, z] = domain.getBaseDomainCellNum();
  return {x, y, z};
}
}
