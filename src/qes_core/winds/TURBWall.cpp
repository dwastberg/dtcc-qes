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

/**
 * @file TURBWall.cpp
 * @brief :document this:
 */

#include "TURBWall.h"
#include "TURBGeneralData.h"

void TURBWall::get_stairstep_wall_id(WINDSGeneralData *WGD, int cellflag)
{
  auto [nx, ny, nz] = WGD->domain.getDomainCellNum();
  const int cx = nx - 1;
  const int cy = ny - 1;
  const int cell_plane = cx * cy;
  const int face_plane = nx * ny;
  const int *flags = WGD->icellflag.data();

  // Single cache-friendly (k, j, i) pass visits cellID in strictly increasing
  // order, so stairstep_wall_id is automatically unique and sorted without
  // an unordered_set or sort.
  for (int k = 1; k < nz - 2; ++k) {
    const int k_cell = k * cell_plane;
    const int k_face = k * face_plane;
    for (int j = 1; j < ny - 1; ++j) {
      const int row_cell = j * cx + k_cell;
      const int row_face = j * nx + k_face;
      for (int i = 1; i < nx - 1; ++i) {
        const int cellID = i + row_cell;
        const int f = flags[cellID];
        if (f == 0 || f == 2) continue;

        const int faceID = i + row_face;
        const bool below = flags[cellID - cell_plane] == cellflag;
        const bool above = flags[cellID + cell_plane] == cellflag;
        const bool back = flags[cellID - 1] == cellflag;
        const bool front = flags[cellID + 1] == cellflag;
        const bool right = flags[cellID - cx] == cellflag;
        const bool left = flags[cellID + cx] == cellflag;

        if (below) wall_below_indices.push_back({ cellID, faceID });
        if (above) wall_above_indices.push_back({ cellID, faceID });
        if (back) wall_back_indices.push_back({ cellID, faceID });
        if (front) wall_front_indices.push_back({ cellID, faceID });
        if (right) wall_right_indices.push_back({ cellID, faceID });
        if (left) wall_left_indices.push_back({ cellID, faceID });

        if (i < nx - 2 && j < ny - 2 && (below || back || front || right || left)) {
          stairstep_wall_id.push_back(cellID);
        }
      }
    }
  }
}

void TURBWall::set_stairstep_wall_flag(TURBGeneralData *TGD, int cellflag)
{
  int *turbflag = TGD->mutableTurbFlag().data();

  for (const auto &entry : wall_below_indices) turbflag[entry.cellID] = cellflag;
  for (const auto &entry : wall_above_indices) turbflag[entry.cellID] = cellflag;
  for (const auto &entry : wall_back_indices) turbflag[entry.cellID] = cellflag;
  for (const auto &entry : wall_front_indices) turbflag[entry.cellID] = cellflag;
  for (const auto &entry : wall_right_indices) turbflag[entry.cellID] = cellflag;
  for (const auto &entry : wall_left_indices) turbflag[entry.cellID] = cellflag;
  for (int idcell : stairstep_wall_id) turbflag[idcell] = cellflag;
}

void TURBWall::comp_velocity_deriv_finitediff_stairstep(WINDSGeneralData *WGD, TURBGeneralData *TGD,
                                                        bool skip_below) const
{
  const int nx = WGD->domain.nx();
  const int ny = WGD->domain.ny();
  const float dx = WGD->domain.dx();
  const float dy = WGD->domain.dy();
  const int cell_plane = (nx - 1) * (ny - 1);
  const int face_plane = nx * ny;
  const float *u = WGD->u.data();
  const float *v = WGD->v.data();
  const float *w = WGD->w.data();
  const float *z = WGD->domain.z.data();
  float *Gxz = TGD->Gxz.data();
  float *Gyz = TGD->Gyz.data();
  float *Gyx = TGD->Gyx.data();
  float *Gzx = TGD->Gzx.data();
  float *Gxy = TGD->Gxy.data();
  float *Gzy = TGD->Gzy.data();

  // ## HORIZONTAL WALL
  // set BC for horizontal wall below the cell
  if (!skip_below) {
    const std::size_t n_below = wall_below_indices.size();
#pragma omp parallel for schedule(static)
    for (std::size_t idx = 0; idx < n_below; ++idx) {
      const auto entry = wall_below_indices[idx];
      const int k = entry.cellID / cell_plane;
      const float dz_up = z[k + 1] - z[k];
      const int f = entry.faceID;

      // Gxz = dudz
      Gxz[entry.cellID] = (0.5 * (u[f + face_plane] + u[f + 1 + face_plane])
                           - 0.5 * (u[f] + u[f + 1]))
                          / dz_up;
      // Gyz = dvdz
      Gyz[entry.cellID] = (0.5 * (v[f + face_plane] + v[f + nx + face_plane])
                           - 0.5 * (v[f] + v[f + nx]))
                          / dz_up;
    }
  }

  // set BC for horizontal wall above the cell
  const std::size_t n_above = wall_above_indices.size();
#pragma omp parallel for schedule(static)
  for (std::size_t idx = 0; idx < n_above; ++idx) {
    const auto entry = wall_above_indices[idx];
    const int k = entry.cellID / cell_plane;
    const float dz_dn = z[k] - z[k - 1];
    const int f = entry.faceID;

    // Gxz = dudz
    Gxz[entry.cellID] = (0.5 * (u[f] + u[f + 1])
                         - 0.5 * (u[f - face_plane] + u[f + 1 - face_plane]))
                        / dz_dn;
    // Gyz = dvdz
    Gyz[entry.cellID] = (0.5 * (v[f] + v[f + nx])
                         - 0.5 * (v[f - face_plane] + v[f + nx - face_plane]))
                        / dz_dn;
  }

  // ## VERTICAL WALL ALONG X (front/back)
  // set BC for vertical wall in back of the cell
  const std::size_t n_back = wall_back_indices.size();
#pragma omp parallel for schedule(static)
  for (std::size_t idx = 0; idx < n_back; ++idx) {
    const auto entry = wall_back_indices[idx];
    const int f = entry.faceID;

    // Gyx = dvdx
    Gyx[entry.cellID] = (0.5 * (v[f + 1] + v[f + 1 + nx])
                         - 0.5 * (v[f] + v[f + nx]))
                        / dx;
    // Gzx = dwdx
    Gzx[entry.cellID] = (0.5 * (w[f + 1] + w[f + 1 + face_plane])
                         - 0.5 * (w[f] + w[f + face_plane]))
                        / dx;
  }

  // set BC for vertical wall in front of the cell
  const std::size_t n_front = wall_front_indices.size();
#pragma omp parallel for schedule(static)
  for (std::size_t idx = 0; idx < n_front; ++idx) {
    const auto entry = wall_front_indices[idx];
    const int f = entry.faceID;

    // Gyx = dvdx
    Gyx[entry.cellID] = (0.5 * (v[f] + v[f + nx])
                         - 0.5 * (v[f - 1] + v[f - 1 + nx]))
                        / dx;
    // Gzx = dwdx
    Gzx[entry.cellID] = (0.5 * (w[f] + w[f + face_plane])
                         - 0.5 * (w[f - 1] + w[f - 1 + face_plane]))
                        / dx;
  }

  // ## VERTICAL WALL ALONG Y (right/left)
  // set BC for vertical wall right of the cell
  const std::size_t n_right = wall_right_indices.size();
#pragma omp parallel for schedule(static)
  for (std::size_t idx = 0; idx < n_right; ++idx) {
    const auto entry = wall_right_indices[idx];
    const int f = entry.faceID;

    // Gxy = dudy
    Gxy[entry.cellID] = (0.5 * (u[f + nx] + u[f + 1 + nx])
                         - 0.5 * (u[f] + u[f + 1]))
                        / dy;
    // Gzy = dwdy
    Gzy[entry.cellID] = (0.5 * (w[f + nx] + w[f + nx + face_plane])
                         - 0.5 * (w[f] + w[f + face_plane]))
                        / dy;
  }

  // set BC for vertical wall left of the cell
  const std::size_t n_left = wall_left_indices.size();
#pragma omp parallel for schedule(static)
  for (std::size_t idx = 0; idx < n_left; ++idx) {
    const auto entry = wall_left_indices[idx];
    const int f = entry.faceID;

    // Gxy = dudy
    Gxy[entry.cellID] = (0.5 * (u[f] + u[f + 1])
                         - 0.5 * (u[f - nx] + u[f + 1 - nx]))
                        / dy;
    // Gzy = dwdy
    Gzy[entry.cellID] = (0.5 * (w[f] + w[f + face_plane])
                         - 0.5 * (w[f - nx] + w[f - nx + face_plane]))
                        / dy;
  }
}

void TURBWall::comp_velocity_deriv_layer(const WINDSGeneralData *WGD, int k_native,
                                         float *Gxy, float *Gxz, float *Gyx,
                                         float *Gyz, float *Gzx, float *Gzy,
                                         bool apply_horizontal, bool apply_vertical,
                                         bool skip_below) const
{
  const int nx = WGD->domain.nx();
  const int ny = WGD->domain.ny();
  const float dx = WGD->domain.dx();
  const float dy = WGD->domain.dy();
  const int cell_plane = (nx - 1) * (ny - 1);
  const int face_plane = nx * ny;
  const int cell_lo = k_native * cell_plane;
  const int cell_hi = cell_lo + cell_plane;
  const float *u = WGD->u.data();
  const float *v = WGD->v.data();
  const float *w = WGD->w.data();
  const float *z = WGD->domain.z.data();

  const auto layer_range = [cell_lo, cell_hi](const std::vector<pairCellFaceID> &vec) {
    auto begin = std::lower_bound(vec.begin(), vec.end(), cell_lo,
                                  [](const pairCellFaceID &e, int v) { return e.cellID < v; });
    auto end = std::lower_bound(begin, vec.end(), cell_hi,
                                [](const pairCellFaceID &e, int v) { return e.cellID < v; });
    return std::make_pair(begin, end);
  };

  if (apply_vertical) {
    if (!skip_below) {
      const float dz_up = z[k_native + 1] - z[k_native];
      auto [b, e] = layer_range(wall_below_indices);
      for (auto it = b; it != e; ++it) {
        const int col = it->cellID - cell_lo;
        const int f = it->faceID;
        Gxz[col] = (0.5 * (u[f + face_plane] + u[f + 1 + face_plane])
                    - 0.5 * (u[f] + u[f + 1]))
                   / dz_up;
        Gyz[col] = (0.5 * (v[f + face_plane] + v[f + nx + face_plane])
                    - 0.5 * (v[f] + v[f + nx]))
                   / dz_up;
      }
    }
    {
      const float dz_dn = z[k_native] - z[k_native - 1];
      auto [b, e] = layer_range(wall_above_indices);
      for (auto it = b; it != e; ++it) {
        const int col = it->cellID - cell_lo;
        const int f = it->faceID;
        Gxz[col] = (0.5 * (u[f] + u[f + 1])
                    - 0.5 * (u[f - face_plane] + u[f + 1 - face_plane]))
                   / dz_dn;
        Gyz[col] = (0.5 * (v[f] + v[f + nx])
                    - 0.5 * (v[f - face_plane] + v[f + nx - face_plane]))
                   / dz_dn;
      }
    }
  }

  if (apply_horizontal) {
    {
      auto [b, e] = layer_range(wall_back_indices);
      for (auto it = b; it != e; ++it) {
        const int col = it->cellID - cell_lo;
        const int f = it->faceID;
        Gyx[col] = (0.5 * (v[f + 1] + v[f + 1 + nx]) - 0.5 * (v[f] + v[f + nx])) / dx;
        Gzx[col] = (0.5 * (w[f + 1] + w[f + 1 + face_plane]) - 0.5 * (w[f] + w[f + face_plane])) / dx;
      }
    }
    {
      auto [b, e] = layer_range(wall_front_indices);
      for (auto it = b; it != e; ++it) {
        const int col = it->cellID - cell_lo;
        const int f = it->faceID;
        Gyx[col] = (0.5 * (v[f] + v[f + nx]) - 0.5 * (v[f - 1] + v[f - 1 + nx])) / dx;
        Gzx[col] = (0.5 * (w[f] + w[f + face_plane]) - 0.5 * (w[f - 1] + w[f - 1 + face_plane])) / dx;
      }
    }
    {
      auto [b, e] = layer_range(wall_right_indices);
      for (auto it = b; it != e; ++it) {
        const int col = it->cellID - cell_lo;
        const int f = it->faceID;
        Gxy[col] = (0.5 * (u[f + nx] + u[f + 1 + nx]) - 0.5 * (u[f] + u[f + 1])) / dy;
        Gzy[col] = (0.5 * (w[f + nx] + w[f + nx + face_plane]) - 0.5 * (w[f] + w[f + face_plane])) / dy;
      }
    }
    {
      auto [b, e] = layer_range(wall_left_indices);
      for (auto it = b; it != e; ++it) {
        const int col = it->cellID - cell_lo;
        const int f = it->faceID;
        Gxy[col] = (0.5 * (u[f] + u[f + 1]) - 0.5 * (u[f - nx] + u[f + 1 - nx])) / dy;
        Gzy[col] = (0.5 * (w[f] + w[f + face_plane]) - 0.5 * (w[f - nx] + w[f - nx + face_plane])) / dy;
      }
    }
  }
}
