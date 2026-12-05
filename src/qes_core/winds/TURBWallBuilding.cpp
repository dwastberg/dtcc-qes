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
 * @file TURBWallBuilding.cpp
 * @brief :document this:
 */

#include "TURBWallBuilding.h"

TURBWallBuilding::TURBWallBuilding(WINDSGeneralData *WGD, TURBGeneralData *TGD)
{
  // use stairstep
  get_stairstep_wall_id(WGD, icellflag_building);
  set_stairstep_wall_flag(TGD, iturbflag_stairstep);
}


void TURBWallBuilding::setWallsVelocityDeriv(WINDSGeneralData *WGD, TURBGeneralData *TGD) const
{
  comp_velocity_deriv_finitediff_stairstep(WGD, TGD);
}

void TURBWallBuilding::setWallsVelocityDerivLayer(const WINDSGeneralData *WGD, int k_native,
                                                  float *Gxy, float *Gxz, float *Gyx,
                                                  float *Gyz, float *Gzx, float *Gzy,
                                                  bool apply_horizontal, bool apply_vertical) const
{
  comp_velocity_deriv_layer(WGD, k_native, Gxy, Gxz, Gyx, Gyz, Gzx, Gzy,
                            apply_horizontal, apply_vertical, /*skip_below=*/false);
}
