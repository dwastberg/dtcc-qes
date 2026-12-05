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
 * @file LogProfile.cpp
 * @brief Single-sensor logarithmic inflow profile.
 *
 * Extracted from WindProfilerSensorType::sensorsProfiles (site_blayer_flag 1)
 * and singleSensorInterpolation. Expressions, operand types and includes are
 * unchanged, so the initial field stays bitwise identical.
 */

#include "util/QESLog.h"
#include <math.h>
#include <iostream>
#include <fstream>
#include <algorithm>
#include <cstdlib>
#include <vector>
#include <chrono>
#include <limits>

#include "LogProfile.h"
#include "WINDSGeneralData.h"


void applyLogProfile(const InflowCondition &inflow, WINDSGeneralData *WGD)
{
  const InflowCondition *ts = &inflow;
  const float vk = 0.4;// Von Karman's constant
  float psi;// unused: psi_first
  float x_temp;
  float u_star = 0.0;
  const float asl_percent = 0.05;

  const int nx = WGD->domain.nx(), ny = WGD->domain.ny(), nz = WGD->domain.nz();
  const float dx = WGD->domain.dx(), dy = WGD->domain.dy();

  float z_terrain;

  // One sensor with one time step.
  const int num_sites = 1;
  const int idx = 0;

  std::vector<float> u_prof(num_sites * nz, 0.0);
  std::vector<float> v_prof(num_sites * nz, 0.0);
  std::vector<int> site_id(num_sites, 0);
  std::vector<float> abl_height;

  std::vector<int> site_i(num_sites, 0);
  std::vector<int> site_j(num_sites, 0);
  std::vector<float> site_theta(num_sites, 0.0);

  site_theta[idx] = (270.0 - ts->site_wind_dir) * M_PI / 180.0;
  site_i[idx] = ts->site_xcoord / dx;
  site_j[idx] = ts->site_ycoord / dy;
  site_id[idx] = site_i[idx] + site_j[idx] * nx;

  z_terrain = WGD->domain.z_face[WGD->terrain_face_id[site_id[idx]]];

  if (ts->site_one_overL > 0.0) {
    // Stable boundary layer
    abl_height.push_back(200);
  } else if (ts->site_one_overL < 0.0) {
    // Unstable boundary layer
    abl_height.push_back(1000);
  } else {
    // Neutral boundary layer
    abl_height.push_back(100);
  }

  // Logarithmic velocity profile
  for (auto k = WGD->terrain_face_id[site_id[idx]]; k < nz - 1; ++k) {
    if (k == WGD->terrain_face_id[site_id[idx]]) {
      if (ts->site_z_ref * ts->site_one_overL >= 0) {// Stable and Neutral BL
        psi = 4.7 * ts->site_z_ref * ts->site_one_overL;
      } else {// Unstable BL
        x_temp = pow((1.0 - 15.0 * ts->site_z_ref * ts->site_one_overL), 0.25);
        psi = -2.0 * log(0.5 * (1.0 + x_temp)) - log(0.5 * (1.0 + pow(x_temp, 2.0))) + 2.0 * atan(x_temp) - 0.5 * M_PI;
      }
      u_star = ts->site_U_ref * vk / (log((ts->site_z_ref + ts->site_z0) / ts->site_z0) + psi);
    }

    if ((WGD->domain.z[k] - z_terrain) * ts->site_one_overL >= 0) {// Stable and Neutral BL
      psi = 4.7 * (WGD->domain.z[k] - z_terrain) * ts->site_one_overL;
    } else {// Unstable BL
      x_temp = pow((1.0 - 15.0 * (WGD->domain.z[k] - z_terrain) * ts->site_one_overL), 0.25);
      psi = -2.0 * log(0.5 * (1.0 + x_temp)) - log(0.5 * (1.0 + pow(x_temp, 2.0))) + 2.0 * atan(x_temp) - 0.5 * M_PI;
    }
    u_prof[idx * nz + k] = (cos(site_theta[idx]) * u_star / vk) * (log(((WGD->domain.z[k] - z_terrain) + ts->site_z0) / ts->site_z0) + psi);
    v_prof[idx * nz + k] = (sin(site_theta[idx]) * u_star / vk) * (log(((WGD->domain.z[k] - z_terrain) + ts->site_z0) / ts->site_z0) + psi);
    // Free convection limit
    if (abs(u_star) >= 2 * ts->site_U_ref) {
      u_prof[idx * nz + k] = (cos(site_theta[idx]) * ts->site_U_ref);
      v_prof[idx * nz + k] = (sin(site_theta[idx]) * ts->site_U_ref);
    }
  }

  // A single sensor's profile applies over the whole domain.

  const int site_t_id = WGD->terrain_face_id[site_id[0]];
  bool flat_terrain = (site_t_id == 1);
  if (flat_terrain) {
    const int nxy = nx * ny;
    for (int id = 0; id < nxy; ++id) {
      if (WGD->terrain_face_id[id] != 1) {
        flat_terrain = false;
        break;
      }
    }
  }

  const std::size_t plane_size = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
  if (flat_terrain) {
#pragma omp parallel for schedule(static)
    for (int k = 1; k < nz - 1; ++k) {
      const std::size_t base = static_cast<std::size_t>(k) * plane_size;
      std::fill_n(WGD->u0.data() + base, plane_size, u_prof[k]);
      std::fill_n(WGD->v0.data() + base, plane_size, v_prof[k]);
      std::fill_n(WGD->w0.data() + base, plane_size, 0.0f);
    }
  } else {
    const float z_site_terr = WGD->domain.z[site_t_id];
    const float abl0 = abl_height[0];
#pragma omp parallel for schedule(static)
    for (int k = 1; k < nz - 1; ++k) {
      const int k_mod_sens = k + site_t_id - 1;
      const float zk = WGD->domain.z[k];
      for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
          const int id = WGD->domain.face2d(i, j);
          const int t_id = WGD->terrain_face_id[id];
          const int k_mod = k + t_id - 1;
          if (k_mod >= nz) {
            continue;
          }
          const long icell_face = WGD->domain.face(i, j, k_mod);
          const float dz_terr = WGD->domain.z[t_id] - z_site_terr;
          const float surf_layer_height = (abs(dz_terr) > abl0)
              ? (asl_percent * abl0)
              : (asl_percent * (2 * abl0 - dz_terr));
          if (zk <= surf_layer_height) {
            WGD->u0[icell_face] = u_prof[k_mod_sens];
            WGD->v0[icell_face] = v_prof[k_mod_sens];
          } else if (k_mod_sens > nz - 2) {
            WGD->u0[icell_face] = u_prof[nz - 2];
            WGD->v0[icell_face] = v_prof[nz - 2];
          } else if (zk > surf_layer_height && k_mod_sens < nz) {
            WGD->u0[icell_face] = u_prof[k_mod_sens];
            WGD->v0[icell_face] = v_prof[k_mod_sens];
          }
          WGD->w0[icell_face] = 0.0f;
        }
      }
    }
  }

  return;
}
