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
 * @file TURBWallTerrain.cpp
 * @brief :document this:
 */

#include "TURBWallTerrain.h"

TURBWallTerrain::TURBWallTerrain(WINDSGeneralData *WGD, TURBGeneralData *TGD)
{
  // use stairstep
  get_stairstep_wall_id(WGD, icellflag_terrain);
  set_stairstep_wall_flag(TGD, iturbflag_stairstep);
}


void TURBWallTerrain::setWallsVelocityDeriv(WINDSGeneralData *WGD, TURBGeneralData *TGD)
{
  comp_ground_velocity_deriv(WGD, TGD);
}

// Shifted-log ground closure. Building roofs retain the inherited finite
// difference, because their profiles and separated flow have a different model.
void TURBWallTerrain::comp_ground_velocity_deriv(WINDSGeneralData *WGD, TURBGeneralData *TGD)
{
  // Keep all other wall derivatives, but suppress the inherited below-wall
  // stencil: under an overhang its upper sample may be solid.
  std::vector<pairCellFaceID> ground;
  ground.swap(wall_below_indices);
  comp_velocity_deriv_finitediff_stairstep(WGD, TGD);
  ground.swap(wall_below_indices);
  const auto &d = WGD->domain;
  const int face_plane = d.nx() * d.ny();
  const int cell_plane = (d.nx()-1) * (d.ny()-1);
  const double z0 = WGD->groundRoughness;
  const auto fluid = [&](int cell) {
    return WGD->icellflag[cell] != 0 && WGD->icellflag[cell] != 2;
  };
  const std::size_t n_ground = wall_below_indices.size();
#pragma omp parallel for schedule(static)
  for (std::size_t idx = 0; idx < n_ground; ++idx) {
    const auto &wall = wall_below_indices[idx];
    const int k = wall.cellID / cell_plane;
    const double height = d.z[k] - d.z_face[k];
    const bool above = k+1 < d.nz()-1 && fluid(wall.cellID+cell_plane);
    const auto rewrite = [&](const std::vector<float> &velocity, int offset, std::vector<float> &gradient) {
      const auto value = [&](int level) {
        const auto f = wall.faceID + (level-k)*face_plane;
        return .5 * (double(velocity[f]) + velocity[f+offset]);
      };
      const double lower = value(k);
      if (!above) {
        gradient[wall.cellID] = lower / ((height+z0)*std::log((height+z0)/z0));
        return;
      }
      const double next = d.z[k+1] - d.z_face[k];
      gradient[wall.cellID] = (value(k+1)-lower) / ((height+z0)*std::log((next+z0)/(height+z0)));
      if (k+2 < d.nz()-1 && fluid(wall.cellID+2*cell_plane)) {
        const double upper = d.z[k+2] - d.z_face[k];
        gradient[wall.cellID+cell_plane] = (value(k+2)-lower) / ((next+z0)*std::log((upper+z0)/(height+z0)));
      }
    };
    rewrite(WGD->u, 1, TGD->Gxz);
    rewrite(WGD->v, d.nx(), TGD->Gyz);
  }
}
