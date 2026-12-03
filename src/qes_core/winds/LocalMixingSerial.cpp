/****************************************************************************
 * Copyright (c) 2025 University of Utah
 * Copyright (c) 2025 University of Minnesota Duluth
 *
 * Copyright (c) 2025 Behnam Bozorgmehr
 * Copyright (c) 2025 Jeremy A. Gibbs
 * Copyright (c) 2025 Fabien Margairaz
 * Copyright (c) 2025 Eric R. Pardyjak
 * Copyright (c) 2025 Zachary Patterson
 * Copyright (c) 2025 Rob Stoll
 * Copyright (c) 2025 Lucas Ulmer
 * Copyright (c) 2025 Pete Willemsen
 *
 * This file is part of QES-Winds
 *
 * GPL-3.0 License
 *
 * QES-Winds is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3 of the License.
 *
 * QES-Winds is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with QES-Winds. If not, see <https://www.gnu.org/licenses/>.
 ****************************************************************************/

/** @file LocalMixingSerial.cpp */

#include "LocalMixingSerial.h"
#include "WINDSGeneralData.h"
#include "util/QESLog.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {

constexpr double kInf = 1e300;

// Exact 1D lower envelope: for each m in [m_begin, m_end), updates
// out[m] = min(out[m], min_{q in [q_begin, q_end)} (f[q] + (p[m] - a[q])^2)).
// Requires a[q] and p[m] strictly increasing on their respective ranges.
void lower_envelope_min(const double *f, const double *a, int q_begin, int q_end,
                        const double *p, int m_begin, int m_end,
                        double *out, int *v, double *z_break)
{
  int top = -1;
  for (int q = q_begin; q < q_end; ++q) {
    const double fq = f[q];
    if (fq >= kInf) continue;
    const double aq = a[q];
    while (top >= 0) {
      const int u = v[top];
      const double au = a[u];
      const double s = (fq - f[u]) / (2.0 * (aq - au)) + 0.5 * (aq + au);
      if (s <= z_break[top]) {
        --top;
      } else {
        ++top;
        v[top] = q;
        z_break[top] = s;
        break;
      }
    }
    if (top < 0) {
      top = 0;
      v[0] = q;
      z_break[0] = -std::numeric_limits<double>::infinity();
    }
  }
  if (top < 0) return;
  z_break[top + 1] = std::numeric_limits<double>::infinity();
  int idx = 0;
  for (int m = m_begin; m < m_end; ++m) {
    const double pm = p[m];
    while (z_break[idx + 1] < pm) ++idx;
    const int q = v[idx];
    const double diff = pm - a[q];
    const double val = f[q] + diff * diff;
    if (val < out[m]) out[m] = val;
  }
}

}  // namespace

void LocalMixingSerial::defineMixingLength(const TurbulenceConfig &, WINDSGeneralData *WGD)
{
  defineMixingLength(WGD, WGD->icellflag);
}

void LocalMixingSerial::defineMixingLength(WINDSGeneralData *WGD, const std::vector<int> &flags)
{
  WGD->ensureMixingLengthStorage();
  const auto &d = WGD->domain;
  const int cx = static_cast<int>(d.x.size());
  const int cy = static_cast<int>(d.y.size());
  const int cz = static_cast<int>(d.z.size());
  const auto cell = [=](int i, int j, int k) -> std::size_t {
    return static_cast<std::size_t>(i)
           + static_cast<std::size_t>(cx)
               * (static_cast<std::size_t>(j)
                  + static_cast<std::size_t>(cy) * static_cast<std::size_t>(k));
  };
  const auto solid = [&](int i, int j, int k) {
    const int flag = flags[cell(i, j, k)];
    return flag == 0 || flag == 2;
  };
  const double ground = *std::min_element(WGD->terrain.begin(), WGD->terrain.end());

  // Include the last physical solid layer when finding the influence height.
  // The ground ghost layer has top z=0 and is not an above-ground object.
  double highest = ground;
#pragma omp parallel for reduction(max : highest) schedule(static) collapse(2)
  for (int k = 1; k < cz; ++k) {
    for (int j = 0; j < cy; ++j) {
      const double z_top = static_cast<double>(d.z_face[k + 1]);
      for (int i = 0; i < cx; ++i) {
        if (solid(i, j, k) && z_top > highest) {
          highest = z_top;
        }
      }
    }
  }

  const double height = highest - ground;
  if (height <= 0.0) {
    // Flat empty domain: seed all physical fluid cells with terrain-relative height.
#pragma omp parallel for schedule(static) collapse(2)
    for (int k = 1; k < cz; ++k) {
      for (int j = 0; j < cy; ++j) {
        const double zk = static_cast<double>(d.z[k]);
        const int row_off = cx * j;
        for (int i = 0; i < cx; ++i) {
          WGD->mixingLengths[cell(i, j, k)] =
            solid(i, j, k) ? 0.0 : std::max(0.0, zk - WGD->terrain[i + row_off]);
        }
      }
    }
    if (cz > 0) {
      std::fill_n(WGD->mixingLengths.data(), static_cast<std::size_t>(cx) * cy, 0.0);
    }
    return;
  }

  const double transition_start = ground + 3.0 * height;
  const double transition_end = ground + 3.6 * height;
  const double transition_width = transition_end - transition_start;

  // All physical solid cells have z[k] < z_face[k+1] <= highest < transition_end,
  // and cells at z[k] >= transition_end keep their terrain-height seed unchanged.
  int k_limit = 1;
  while (k_limit < cz && static_cast<double>(d.z[k_limit]) < transition_end) {
    ++k_limit;
  }

  // QES uses uniform horizontal cells, with centre coordinates in x/y and
  // explicit (possibly nonuniform) vertical faces. Keep face and centre
  // coordinates in double precision.
  const auto faces = [](const std::vector<float> &centres, double spacing) {
    std::vector<double> result(centres.size() + 1);
    result.front() = centres.front() - 0.5 * spacing;
    for (std::size_t n = 1; n < centres.size(); ++n)
      result[n] = 0.5 * (static_cast<double>(centres[n - 1]) + centres[n]);
    result.back() = centres.back() + 0.5 * spacing;
    return result;
  };
  const auto [dx, dy, dz] = d.getDomainSize();
  const auto xf = faces(d.x, dx);
  const auto yf = faces(d.y, dy);
  std::vector<double> xp(cx), yp(cy), zp(cz), zf(cz + 1);
  for (int i = 0; i < cx; ++i) xp[i] = static_cast<double>(d.x[i]);
  for (int j = 0; j < cy; ++j) yp[j] = static_cast<double>(d.y[j]);
  for (int k = 0; k < cz; ++k) zp[k] = static_cast<double>(d.z[k]);
  for (int k = 0; k <= cz; ++k) zf[k] = static_cast<double>(d.z_face[k]);

  // Ground-ghost cells (k=0) only contribute their upward face z = z_face[1]
  // when exposed to a fluid cell at k=1 and above minimum terrain.
  const bool include_ground_ghost = (cz > 1 && zf[1] > ground);
  const int q_start = include_ground_ghost ? 0 : 1;

  double *ml = WGD->mixingLengths.data();

  // Pass 1 (x): exact 1D squared box-distance from binary solid seeds in each (k, j) row.
#pragma omp parallel for schedule(static) collapse(2)
  for (int k = q_start; k < k_limit; ++k) {
    for (int j = 0; j < cy; ++j) {
      double *row = ml + cell(0, j, k);
      int last_solid = -1;
      for (int i = 0; i < cx; ++i) {
        const bool is_seed = (k == 0) ? (solid(i, j, 0) && !solid(i, j, 1)) : solid(i, j, k);
        if (is_seed) {
          last_solid = i;
          row[i] = 0.0;
        } else if (last_solid >= 0) {
          const double diff = xp[i] - xf[last_solid + 1];
          row[i] = diff * diff;
        } else {
          row[i] = kInf;
        }
      }
      int next_solid = -1;
      for (int i = cx - 1; i >= 0; --i) {
        if (row[i] == 0.0) {
          next_solid = i;
        } else if (next_solid >= 0) {
          const double diff = xf[next_solid] - xp[i];
          const double d2 = diff * diff;
          if (d2 < row[i]) row[i] = d2;
        }
      }
    }
  }

  constexpr int kTile = 16;
  const int n_tiles = (cx + kTile - 1) / kTile;

  // Pass 2 (y): exact two-sided Felzenszwalb-Huttenlocher box-EDT along y, tiled in x.
#pragma omp parallel
  {
    std::vector<double> f_buf(static_cast<std::size_t>(kTile) * cy);
    std::vector<double> out_buf(cy);
    std::vector<int> v_buf(cy);
    std::vector<double> z_buf(cy + 1);

#pragma omp for schedule(static) collapse(2)
    for (int k = q_start; k < k_limit; ++k) {
      for (int tile = 0; tile < n_tiles; ++tile) {
        const int i0 = tile * kTile;
        const int width = std::min(kTile, cx - i0);
        for (int j = 0; j < cy; ++j) {
          const double *src = ml + cell(i0, j, k);
          for (int t = 0; t < width; ++t) {
            f_buf[static_cast<std::size_t>(t) * cy + j] = src[t];
          }
        }
        for (int t = 0; t < width; ++t) {
          double *ft = f_buf.data() + static_cast<std::size_t>(t) * cy;
          std::copy_n(ft, cy, out_buf.data());
          lower_envelope_min(ft, yf.data() + 1, 0, cy, yp.data(), 0, cy,
                             out_buf.data(), v_buf.data(), z_buf.data());
          lower_envelope_min(ft, yf.data(), 0, cy, yp.data(), 0, cy,
                             out_buf.data(), v_buf.data(), z_buf.data());
          std::copy_n(out_buf.data(), cy, ft);
        }
        for (int j = 0; j < cy; ++j) {
          double *dst = ml + cell(i0, j, k);
          for (int t = 0; t < width; ++t) {
            dst[t] = f_buf[static_cast<std::size_t>(t) * cy + j];
          }
        }
      }
    }
  }

  // Pass 3 (z): exact non-uniform two-sided box-EDT along z, height-seed clamp,
  // transition blend, and solid/ground-ghost zeroing.
#pragma omp parallel
  {
    std::vector<double> f_buf(static_cast<std::size_t>(kTile) * k_limit);
    std::vector<double> out_buf(k_limit);
    std::vector<int> v_buf(k_limit);
    std::vector<double> z_buf(k_limit + 1);

#pragma omp for schedule(static) collapse(2)
    for (int j = 0; j < cy; ++j) {
      for (int tile = 0; tile < n_tiles; ++tile) {
        const int i0 = tile * kTile;
        const int width = std::min(kTile, cx - i0);
        for (int k = q_start; k < k_limit; ++k) {
          const double *src = ml + cell(i0, j, k);
          for (int t = 0; t < width; ++t) {
            f_buf[static_cast<std::size_t>(t) * k_limit + k] = src[t];
          }
        }
        for (int t = 0; t < width; ++t) {
          double *ft = f_buf.data() + static_cast<std::size_t>(t) * k_limit;
          for (int k = 1; k < k_limit; ++k) out_buf[k] = ft[k];
          lower_envelope_min(ft, zf.data() + 1, q_start, k_limit, zp.data(), 1, k_limit,
                             out_buf.data(), v_buf.data(), z_buf.data());
          lower_envelope_min(ft, zf.data(), 1, k_limit, zp.data(), 1, k_limit,
                             out_buf.data(), v_buf.data(), z_buf.data());
          for (int k = 1; k < k_limit; ++k) ft[k] = out_buf[k];
        }
        // Clear ground-ghost slice.
        double *ghost_dst = ml + cell(i0, j, 0);
        for (int t = 0; t < width; ++t) ghost_dst[t] = 0.0;

        const float *terrain_row = WGD->terrain.data() + static_cast<std::size_t>(cx) * j + i0;
        for (int k = 1; k < k_limit; ++k) {
          const double zk = zp[k];
          const bool in_transition =
            (transition_width > 0.0 && zk > transition_start && zk < transition_end);
          const double weight =
            in_transition ? (zk - transition_start) / transition_width : 0.0;
          double *dst = ml + cell(i0, j, k);
          const int *flag_row = flags.data() + cell(i0, j, k);
          for (int t = 0; t < width; ++t) {
            const int flag = flag_row[t];
            if (flag == 0 || flag == 2) {
              dst[t] = 0.0;
              continue;
            }
            const double seed = std::max(0.0, zk - static_cast<double>(terrain_row[t]));
            const double d2 = f_buf[static_cast<std::size_t>(t) * k_limit + k];
            double length = (d2 < seed * seed) ? std::sqrt(d2) : seed;
            if (in_transition) {
              length = std::min(seed, length + weight * (seed - length));
            }
            dst[t] = length;
          }
        }
      }
    }
  }

  // Layers at or above transition_end keep their terrain-relative height seed.
  if (k_limit < cz) {
#pragma omp parallel for schedule(static) collapse(2)
    for (int k = k_limit; k < cz; ++k) {
      for (int j = 0; j < cy; ++j) {
        const double zk = zp[k];
        const float *terrain_row = WGD->terrain.data() + static_cast<std::size_t>(cx) * j;
        double *dst = ml + cell(0, j, k);
        const int *flag_row = flags.data() + cell(0, j, k);
        for (int i = 0; i < cx; ++i) {
          const int flag = flag_row[i];
          dst[i] = (flag == 0 || flag == 2)
                     ? 0.0
                     : std::max(0.0, zk - static_cast<double>(terrain_row[i]));
        }
      }
    }
  }

  qes::log::info() << "[MixLength] \t separable box-EDT distances; transition "
                   << transition_start << " to " << transition_end << " m" << std::endl;
}
