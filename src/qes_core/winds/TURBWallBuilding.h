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

/** @file TURBWallBuilding.h */

#pragma once

#include <iostream>
#include <fstream>
#include <cstdlib>
#include <math.h>
#include <algorithm>
#include <unordered_set>
#include <vector>
#include <chrono>
#include <limits>

#include "WINDSGeneralData.h"
#include "TURBGeneralData.h"
#include "TURBWall.h"


/**
 * @class TURBWallBuilding
 * @brief :document this:
 *
 * @sa TURBWall
 */
class TURBWallBuilding : public TURBWall
{
public:
  TURBWallBuilding(WINDSGeneralData *, TURBGeneralData *);

  void setWallsVelocityDeriv(WINDSGeneralData *, TURBGeneralData *) const override;
  void setWallsVelocityDerivLayer(const WINDSGeneralData *, int k_native,
                                  float *Gxy, float *Gxz, float *Gyx,
                                  float *Gyz, float *Gzx, float *Gzy,
                                  bool apply_horizontal, bool apply_vertical) const override;

private:
  const int icellflag_building = 0;
  const int iturbflag_stairstep = 4;
};
