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
 * @file LocalMixingDefault.cpp
 * @brief :document this:
 * @sa LocalMixing
 */

#include "LocalMixingDefault.h"

// These take care of the circular reference
#include "WINDSGeneralData.h"

void LocalMixingDefault::defineMixingLength(const TurbulenceConfig &, WINDSGeneralData *WGD)
{
  defineMixingLength(WGD, WGD->icellflag);
}

void LocalMixingDefault::defineMixingLength(WINDSGeneralData *WGD, const std::vector<int> &flags)
{
  WGD->ensureMixingLengthStorage();
  auto [nx, ny, nz] = WGD->domain.getDomainCellNum();
  const int cx = nx - 1;
  const int cy = ny - 1;
  const int cz = nz - 1;
  double *ml = WGD->mixingLengths.data();
  const float *terrain = WGD->terrain.data();
  const float *z = WGD->domain.z.data();
  const int *flag_data = flags.data();

  // Terrain-relative height on every physical cell, including the top layer.
#pragma omp parallel for schedule(static) collapse(2)
  for (int k = 1; k < cz; ++k) {
    for (int j = 0; j < cy; ++j) {
      const float zk = z[k];
      const std::size_t row2d = static_cast<std::size_t>(j) * cx;
      const std::size_t row3d = row2d + static_cast<std::size_t>(k) * cx * cy;
      for (int i = 0; i < cx; ++i) {
        const std::size_t idx = row3d + i;
        const int f = flag_data[idx];
        double val = ml[idx];
        if (f != 0 && f != 2) {
          val = static_cast<double>(zk - terrain[row2d + i]);
        }
        ml[idx] = val < 0.0 ? 0.0 : val;
      }
    }
  }
}
