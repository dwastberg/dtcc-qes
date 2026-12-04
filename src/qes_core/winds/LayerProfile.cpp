// SPDX-License-Identifier: GPL-3.0-only
#include "LayerProfile.h"
#include "WINDSGeneralData.h"
#include <algorithm>
#include <stdexcept>

void applyLayerProfile(const InflowCondition &p, WINDSGeneralData *w)
{
  const auto &d = w->domain;
  const int nx = d.nx(), ny = d.ny(), nz = d.nz();
  if (p.layer_u.size() != static_cast<std::size_t>(nz - 2) || p.layer_v.size() != p.layer_u.size())
    throw std::invalid_argument("Layer table must have one u/v value per physical layer");
  // Exactly the physical bands written by applyLogProfile. applyWindProfile
  // zeroes the boundary planes, so lower ghost and upper face remain zero.
  const std::size_t plane_size = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
#pragma omp parallel for schedule(static)
  for (int k = 1; k < nz - 1; ++k) {
    const std::size_t base = static_cast<std::size_t>(k) * plane_size;
    std::fill_n(w->u0.data() + base, plane_size, p.layer_u[k - 1]);
    std::fill_n(w->v0.data() + base, plane_size, p.layer_v[k - 1]);
    std::fill_n(w->w0.data() + base, plane_size, 0.0f);
  }
}
