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

/** @file TURBGeneralData.h */

#pragma once

#include "dtcc/api/mixing_length.h"

#include <math.h>
#include <array>
#include <memory>
#include <vector>
#include <functional>

#include "qes/Domain.h"
#include "dtcc/api/reference_sampling.h"

#include "WINDSGeneralData.h"
#include "TURBWall.h"
#include "TURBWallBuilding.h"
#include "TURBWallTerrain.h"

#include "LocalMixing.h"
#include "LocalMixingDefault.h"
#include "LocalMixingSerial.h"


/**
 * @class TURBGeneralData
 * @brief :document this:
 */
class TURBGeneralData
{

public:
  TURBGeneralData(const TurbulenceConfig &, WINDSGeneralData *);
  TURBGeneralData(WINDSGeneralData *);
  virtual ~TURBGeneralData()
  {}

  virtual void run();

  // Read-only native observer, installed only for final diagnostic capture.
  // Caller owns its lifetime and must detach it on every exit.
  std::function<void(int,int,const std::array<float,6>&)> stress_observer;
  std::function<void(int,float,float)> production_observer; // cell, native viscosity, uncapped energy
  std::function<void(int,double,double)> orientation_observer; // cell, actual cosine, sine

  const dtcc_qes::ReferenceSampling &getReferenceSampling() const noexcept { return referenceSampling; }
  float getReferenceHeight() const noexcept { return zRef; }
  float getReferenceSpeed() const noexcept { return uRef; }
  float getFrictionVelocity() const noexcept { return uStar; }
  float getRoughnessLength() const noexcept { return z0d; }
  float getDisplacementHeight() const noexcept { return d0d; }
  float getUpperBound() const noexcept { return turbUpperBound; }
  std::size_t getRotationFallbackColumns() const noexcept { return rotationFallbackColumns; }
  std::size_t getAmbientFloorCells() const noexcept { return ambientFloorCells; }
  float getMixingLengthBound() const noexcept { return mixingLengthBound; }

  void divergenceStress();
  void derivativeVelocity();

  // General QES Domain Data
  qes::Domain domain;

  ///@{
  /** number of cells */
  // int nx, ny, nz;
  ///@}

  // long numcell_cent; /**< Total number of cell-centered values in domain */
  // long numcell_face; /**< Total number of face-centered values in domain */


  ///@{
  /** grid information */
  // std::vector<float> x, y, z;

  // std::vector<float> x_cc;
  // std::vector<float> z_face;
  // std::vector<float> dz_array;
  ///@}

  // index for fluid cell
  std::vector<int> icellfluid; /**< :document this: */
  std::vector<int> iturbflag; /**< :document this: */
  /*
    0 - solid object, 1 - fluid
    2 - stairstep terrain-wall, 3 - cut-cell terrain
    4 - stairstep building-wall, 5 - cut-cell building
  */

  ///@{
  /** Velocity gradient tensor */
  std::vector<float> Gxx;
  std::vector<float> Gxy;
  std::vector<float> Gxz;
  std::vector<float> Gyx;
  std::vector<float> Gyy;
  std::vector<float> Gyz;
  std::vector<float> Gzx;
  std::vector<float> Gzy;
  std::vector<float> Gzz;
  ///@}

  std::vector<float> Lm; /**< mixing length */

  ///@{
  /** stress tensor */
  std::vector<float> txx;
  std::vector<float> txy;
  std::vector<float> txz;
  std::vector<float> tyy;
  std::vector<float> tyz;
  std::vector<float> tzz;
  ///@}

  ///@{
  /** derivative of the stress */
  std::vector<float> tmp_dtoxdx;
  std::vector<float> tmp_dtoydy;
  std::vector<float> tmp_dtozdz;
  ///@}

  ///@{
  /** divergence of the stress */
  std::vector<float> div_tau_x;
  std::vector<float> div_tau_y;
  std::vector<float> div_tau_z;
  ///@}

  std::vector<float> nuT; /**< turbulent viscosity */
  std::vector<double> spectralScale; // Recorded stress scale; 1 where unlimited.
  std::vector<unsigned char> energyCapped; // Early TKE cap fired.
  std::vector<float> tke; /**< turbulence kinetic energy */
  std::vector<float> CoEps; /**< dissipation rate */

  std::unique_ptr<LocalMixing> localMixing; /**< owned mixing length class */
  std::vector<double> mixingLengths; /**< distance to the wall */


  void matMult(const double &A_11,
               const double &A_12,
               const double &A_13,
               const double &A_21,
               const double &A_22,
               const double &A_23,
               const double &A_31,
               const double &A_32,
               const double &A_33,
               const double &B_11,
               const double &B_12,
               const double &B_13,
               const double &B_21,
               const double &B_22,
               const double &B_23,
               const double &B_31,
               const double &B_32,
               const double &B_33,
               double &C_11,
               double &C_12,
               double &C_13,
               double &C_21,
               double &C_22,
               double &C_23,
               double &C_31,
               double &C_32,
               double &C_33);

  const float cPope = 0.55;
  float sigUOrg = 2.5;
  float sigVOrg = 2.0;
  float sigWOrg = 1.3;
  float sigUConst = 1.5 * sigUOrg * sigUOrg * cPope * cPope;
  float sigVConst = 1.5 * sigVOrg * sigVOrg * cPope * cPope;
  float sigWConst = 1.5 * sigWOrg * sigWOrg * cPope * cPope;

protected:
  WINDSGeneralData *m_WGD;


  void getTurbulentViscosity();
  void stressTensor();

  void derivativeStress(const std::vector<float> &,
                        const std::vector<float> &,
                        const std::vector<float> &,
                        std::vector<float> &);

  void addBackgroundMixing();
  void frictionVelocity();
  void boundTurbFields();

private:
  // cannot have an empty constructor (have to pass in a mesh to build)
  TURBGeneralData();

  void allocateMemory();
  std::array<double, 2> rotationDirection(int i, int j);
  std::size_t rotationFallbackColumns = 0;
  // Opt-in inflow consistency (P1b): Blackadar bound and ambient k(z) floor; defaults leave both off.
  bool fixedHorizontalSpan = false;
  float mixingLengthBound = 0;
  std::vector<float> ambientHeights, ambientTke;
  std::size_t ambientFloorCells = 0;
  float ambientTkeAt(float height) const;
  // store the wall classes
  std::vector<std::unique_ptr<TURBWall>> wallVec;

  // some constants for turbulent model
  const float vonKar = dtcc_qes::mixing_length_von_karman;
  float backgroundMixing = 0.0;

  // float dx, dy, dz;

  // input: store here for multiple time instance.

  bool flagUniformZGrid = true; /**< :document this: */
  bool flagNonLocalMixing = false; /**< :document this: */
  bool flagCompDivStress = true; /**< :document this: */

  // Mean trubulence quantities
  float z0d = 0, d0d = 0;
  dtcc_qes::ReferenceSampling referenceSampling;
  float zRef = 0, uRef = 0, uStar = 0;
  float bldgH_mean = 0, bldgH_max = 0;
  float terrainH_max = 0;

  // Turbulence Fields Upper Bound (tij < turbUpperBound*uStar^2)
  float turbUpperBound = 20; /**< Turbulence fields upper bound */
};
