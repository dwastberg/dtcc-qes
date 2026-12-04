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
 * @file WINDSGeneralData.cpp
 * @brief :document this:
 */


#include "util/QESLog.h"
#include "WINDSGeneralData.h"
#include "LogProfile.h"
#include "LayerProfile.h"
#include "EdgeDiffusion.h"
#include "CanyonEndFade.h"
#include "PolyBuilding.h"

#include <algorithm>
#include <chrono>
#include <utility>
#include "util/QESException.h"

WINDSGeneralData::WINDSGeneralData(qes::Domain domain_in)
  : domain(std::move(domain_in))
{
  qes::log::info() << "-------------------------------------------------------------------" << std::endl;
  qes::log::info() << "[QES-WINDS]\t Initialization of wind model...\n";
  allocateMemory();
}

WINDSGeneralData::WINDSGeneralData(qes::Domain domain_in, const std::vector<BuildingFootprint> &buildings,
                                   const BuildingParameterizations &parameterizations_in, float site_z0)
  : domain(std::move(domain_in)), parameterizations(parameterizations_in)
{
  // Flat ground, stair-step buildings, no halo and one inflow sensor: the
  // former XML-driven setup reduces to the statements below, in their order.
  if (!std::isfinite(site_z0) || site_z0 <= 0)
    throw qes::InputError("Sensor roughness must be positive and stability must be finite");
  parameterizations.validateWakeDependencies();

  qes::log::info() << "-------------------------------------------------------------------" << std::endl;
  qes::log::info() << "[QES-WINDS]\t Initialization of wind model...\n";

  // /////////////////////////
  // Allocate memory
  // /////////////////////////
  allocateMemory();

  // /////////////////////////
  // Uniform z0 for the whole domain, from the inflow roughness
  // /////////////////////////
  z0_domain_u.resize(domain.nx() * domain.ny());
  z0_domain_v.resize(domain.nx() * domain.ny());
  for (auto i = 0; i < domain.nx(); i++) {
    for (auto j = 0; j < domain.ny(); j++) {
      const int id = i + j * domain.nx();
      z0_domain_u[id] = site_z0;
      z0_domain_v[id] = site_z0;
    }
  }

  // defining ground solid cells (ghost cells below the surface)
  for (int j = 0; j < domain.ny() - 1; j++) {
    for (int i = 0; i < domain.nx() - 1; i++) {
      icellflag[domain.cell(i, j, 0)] = 2;
    }
  }

  // Consolidate all buildings onto allBuildingsV; the buildings are owned here.
  allBuildingsV.clear();

  groundRoughness = site_z0;
  z0 = parameterizations.wallRoughness;

  if (parameterizations.upwindCavityFlag == 1) {
    lengthf_coeff = 2.0;
  } else {
    lengthf_coeff = 1.5;
  }

  // Determines how wakes behind buildings are calculated
  if (parameterizations.wakeFlag > 1) {
    cavity_factor = 1.1;
    wake_factor = 0.1;
  } else {
    cavity_factor = 1.0;
    wake_factor = 0.0;
  }

  auto buildingsetup_start = std::chrono::high_resolution_clock::now();// Start recording execution time

  if (!buildings.empty()) {
    qes::log::info() << "[QES-WINDS]\t Consolidating building data..." << std::endl;
  }

  for (size_t i = 0; i < buildings.size(); i++) {
    const auto &footprint = buildings[i];
    ownedBuildings_.push_back(std::make_unique<PolyBuilding>(footprint.vertices, footprint.height,
                                                             footprint.base_height, static_cast<int>(i)));
    allBuildingsV.push_back(ownedBuildings_.back().get());
    int j = allBuildingsV.size() - 1;
    building_id.push_back(j);
    allBuildingsV[j]->ID = j;
    allBuildingsV[j]->ringOffsets = footprint.ring_offsets;
    allBuildingsV[j]->setPolyBuilding(this);
    allBuildingsV[j]->setCellFlags(this, j);
    static_cast<PolyBuilding*>(allBuildingsV[j])->prepareParameterFaces(this);
    effective_height.push_back(allBuildingsV[j]->height_eff);
  }

  // Parameterizations run over buildings in order of height.
  qes::log::info() << "[QES-WINDS]\t Sorting buildings by height..." << std::flush;
  mergeSort(effective_height, building_id);

  auto buildingsetup_finish = std::chrono::high_resolution_clock::now();// Finish recording execution time

  std::chrono::duration<float> elapsed_cut = buildingsetup_finish - buildingsetup_start;
  qes::log::info() << "\t\t elapsed time: " << elapsed_cut.count() << " s\n";

  auto wallsetup_start = std::chrono::high_resolution_clock::now();

  qes::log::info() << "[QES-WINDS]\t Defining solid walls..." << std::flush;
  wall = std::make_unique<Wall>();
  // Boundary condition for building edges
  wall->defineWalls(this);
  wall->solverCoefficients(this);


  auto wallsetup_finish = std::chrono::high_resolution_clock::now();// Finish recording execution time
  std::chrono::duration<float> elapsed_wall = wallsetup_finish - wallsetup_start;
  qes::log::info() << "\t\t elapsed time: " << elapsed_wall.count() << " s\n";

  for (auto id = 0u; id < icellflag.size(); id++) {
    icellflag_initial[id] = icellflag[id];
  }
}

WINDSGeneralData::WINDSGeneralData(const WINDSGeneralData &src, WorkerTag)
  : domain(src.domain),
    parameterizations(src.parameterizations),
    groundRoughness(src.groundRoughness),
    profileDirection(src.profileDirection),
    cavity_factor(src.cavity_factor),
    wake_factor(src.wake_factor),
    lengthf_coeff(src.lengthf_coeff),
    z0(src.z0),
    z0_domain_u(src.z0_domain_u),
    z0_domain_v(src.z0_domain_v),
    ibuilding_flag(src.ibuilding_flag),
    building_id(src.building_id),
    effective_height(src.effective_height),
    icellflag(src.icellflag_initial),
    icellflag_initial(src.icellflag_initial),
    terrain(src.terrain),
    terrain_face_id(src.terrain_face_id),
    wall(std::make_unique<Wall>())
{
  const long numcell_face = domain.numFaceCentered();
  u0.resize(numcell_face, 0.0f);
  v0.resize(numcell_face, 0.0f);
  w0.resize(numcell_face, 0.0f);
  u.resize(numcell_face, 0.0f);
  v.resize(numcell_face, 0.0f);
  w.resize(numcell_face, 0.0f);
  ownedBuildings_.reserve(src.ownedBuildings_.size());
  allBuildingsV.reserve(src.ownedBuildings_.size());
  for (const auto &b : src.ownedBuildings_) {
    ownedBuildings_.push_back(b->clone());
    allBuildingsV.push_back(ownedBuildings_.back().get());
  }
}

std::unique_ptr<WINDSGeneralData> WINDSGeneralData::cloneForWorker(const WINDSGeneralData &src)
{
  return std::unique_ptr<WINDSGeneralData>(new WINDSGeneralData(src, WorkerTag{}));
}


void WINDSGeneralData::allocateMemory()
{
  qes::log::info() << "[QES-WINDS]\t Allocating Memory..." << std::flush;

  long numcell_cout_2d = domain.numHorizontalCellCentered(); // (nx - 1) * (ny - 1)
  long numcell_cent = domain.numCellCentered(); // (nx - 1) * (ny - 1) * (nz - 1)
  long numcell_face = domain.numFaceCentered(); // nx * ny * nz

  // Resize the coefficients for use with the solver
  e.resize(numcell_cent, 1.0);
  f.resize(numcell_cent, 1.0);
  g.resize(numcell_cent, 1.0);
  h.resize(numcell_cent, 1.0);
  m.resize(numcell_cent, 1.0);
  n.resize(numcell_cent, 1.0);

  icellflag.resize(numcell_cent, 1);
  icellflag_initial.resize(numcell_cent, 1);

  ibuilding_flag.resize(numcell_cent, -1);

  terrain.resize(numcell_cout_2d, 0.0);
  terrain_face_id.resize(domain.nx() * domain.ny(), 1);

  // Set the Wind Velocity data elements to be of the correct size
  // Initialize u0,v0, and w0 to 0.0
  u0.resize(numcell_face, 0.0);
  v0.resize(numcell_face, 0.0);
  w0.resize(numcell_face, 0.0);
  // Initialize u,v and w to 0.0
  u.resize(numcell_face, 0.0);
  v.resize(numcell_face, 0.0);
  w.resize(numcell_face, 0.0);

}

void WINDSGeneralData::ensureMixingLengthStorage()
{
  mixingLengths.resize(domain.numCellCentered(), 0.0);
}



void WINDSGeneralData::applyWindProfile(const InflowCondition &inflow)
{
  groundRoughness = inflow.site_z0;
  profileDirection = (270.0 - inflow.site_wind_dir) * M_PI / 180.0;
  validateInflow(inflow);

  qes::log::info() << "[QES-WINDS]\t Applying Wind Profile...\n";

  u0.clear();
  v0.clear();
  w0.clear();
  u0.resize(domain.numFaceCentered(), 0.0);
  v0.resize(domain.numFaceCentered(), 0.0);
  w0.resize(domain.numFaceCentered(), 0.0);

  auto start_InputWindProfile = std::chrono::high_resolution_clock::now();// Finish recording execution time

  if (inflow.profile_kind == dtcc_qes::ProfileKind::Log) applyLogProfile(inflow, this);
  else applyLayerProfile(inflow, this);

  max_velmag = 0.0;
  if (inflow.profile_kind == dtcc_qes::ProfileKind::Log) {
    // Keep the legacy top-layer expressions, order and operand types.
    for (auto i = 0; i < domain.nx(); i++) {
      for (auto j = 0; j < domain.ny(); j++) {
        long icell_face = domain.face(i, j, domain.nz() - 2);
        max_velmag = MAX_S(max_velmag, sqrt(pow(u0[icell_face], 2.0) + pow(v0[icell_face], 2.0)));
      }
    }
  } else {
    for (std::size_t k = 0; k < inflow.layer_u.size(); ++k)
      max_velmag = std::max(max_velmag, static_cast<float>(std::hypot(double(inflow.layer_u[k]), double(inflow.layer_v[k]))));
  }
  max_velmag *= 1.2;

  auto end_InputWindProfile = std::chrono::high_resolution_clock::now();// Finish recording execution time

  std::chrono::duration<float> elapsed_InputWindProfile = end_InputWindProfile - start_InputWindProfile;
  qes::log::info() << "\t\t elapsed time: " << elapsed_InputWindProfile.count() << " s\n";
  return;
}

void joint_core_roof_audit(WINDSGeneralData*,const std::vector<float>&,const std::vector<float>&,const std::vector<float>&);
void joint_horizontal_W_audit(WINDSGeneralData*,const std::vector<float>&);

void WINDSGeneralData::applyParametrizations(const std::function<void(const char *)> &stage,
    const std::function<void(const char *,int)> &building_observer)
{
  parameterizations.validateWakeDependencies();
  edge_diffusion::Inflow edge_inflow;
  if (parameterizations.edgeDiffusion > 0) edge_inflow = edge_diffusion::capture(*this);
  // The undisturbed inflow per layer, before any zone is written (the tall-building zone scales it).
  std::vector<float> inflow_u, inflow_v;
  if (parameterizations.tallBuildingsFlag != 0) {
    inflow_u.resize(domain.nz());
    inflow_v.resize(domain.nz());
    for (int k = 0; k < domain.nz(); ++k) {
      inflow_u[k] = u0[domain.face(0, 0, k)];
      inflow_v[k] = v0[domain.face(0, 0, k)];
    }
  }
  for (auto *building : allBuildingsV) {
    building->resetConditionState();
    const auto face = domain.face(building->i_building_cent, building->j_building_cent, building->k_end);
    building->incident_u = u0[face];
    building->incident_v = v0[face];
    building->incident_dir = (building->incident_u == 0 && building->incident_v == 0)
        ? profileDirection : atan2(building->incident_v, building->incident_u);
  }

  auto start_param = std::chrono::high_resolution_clock::now();// Start recording execution time
  qes::log::info() << "[QES-WINDS]\t Applying parameterizations...\n";

  ///////////////////////////////////////////
  //   Upwind Cavity Parameterization     ///
  ///////////////////////////////////////////
  if (parameterizations.upwindCavityFlag > 0) {
    qes::log::info() << "[QES-WINDS]\t Applying upwind cavity parameterization...\n";
    for (size_t i = 0; i < allBuildingsV.size(); i++) {
      allBuildingsV[building_id[i]]->upwindCavity(this);
      if (building_observer) building_observer("cavity",building_id[i]);
    }
  }

  //////////////////////////////////////////////////
  //   Far-Wake and Cavity Parameterizations     ///
  //////////////////////////////////////////////////
  if (stage) stage("cavity");
  wakeDeficitU.clear(); wakeDeficitV.clear(); wakeRoofSpeed2U.clear(); wakeCavity.clear();
  if (parameterizations.wakeFlag == 3) {
    qes::log::info() << "[QES-WINDS]\t Applying spreading wake parameterization...\n";
    applySpreadingWake(building_observer);
  } else if (parameterizations.wakeFlag > 0) {
    qes::log::info() << "[QES-WINDS]\t Applying wake behind building parameterization...\n";
    for (size_t i = 0; i < allBuildingsV.size(); i++) {
      allBuildingsV[building_id[i]]->polygonWake(this, building_id[i]);
      if (building_observer) building_observer("wake",building_id[i]);
    }
  }

  ///////////////////////////////////////////
  //   Street Canyon Parameterization     ///
  ///////////////////////////////////////////
  if (stage) stage("wake");
  std::vector<float> before_canyon_u, before_canyon_v;
  const bool canyon_fade = parameterizations.canyonEndFade && parameterizations.streetCanyonFlag == 1;
  if (canyon_fade) {
    before_canyon_u = u0, before_canyon_v = v0;
    canyonWidthU.assign(u0.size(), 0.f), canyonWidthV.assign(v0.size(), 0.f);
  }
  if (parameterizations.streetCanyonFlag == 1) {
    qes::log::info() << "[QES-WINDS]\t Applying street canyon parameterization...\n";
    for (size_t i = 0; i < allBuildingsV.size(); i++) {
      allBuildingsV[building_id[i]]->streetCanyon(this);
      if (building_observer) building_observer("canyon",building_id[i]);
    }
    if (research_aligned_canyon) {
      const auto before_u=u0,before_v=v0,before_w=w0;
      for (size_t i=0;i<allBuildingsV.size();++i)
        allBuildingsV[building_id[i]]->streetCanyonModified(this);
      joint_core_roof_audit(this,before_u,before_v,before_w);
      joint_horizontal_W_audit(this,before_w);
    }
  } else if (parameterizations.streetCanyonFlag == 2) {
    qes::log::info() << "[QES-WINDS]\t Applying street canyon parameterization...\n";
    for (size_t i = 0; i < allBuildingsV.size(); i++) {
      allBuildingsV[building_id[i]]->streetCanyonModified(this);
      if (building_observer) building_observer("canyon",building_id[i]);
    }
  }

  if (canyon_fade) {
    canyon_end_fade::apply(*this, before_canyon_u, before_canyon_v);
    std::vector<float>().swap(canyonWidthU), std::vector<float>().swap(canyonWidthV);
  }

  ///////////////////////////////////////////
  //      Sidewall Parameterization       ///
  ///////////////////////////////////////////
  if (stage) stage("canyon");
  if (parameterizations.sidewallFlag > 0) {
    qes::log::info() << "[QES-WINDS]\t Applying sidewall parameterization...\n";
    for (size_t i = 0; i < allBuildingsV.size(); i++) {
      allBuildingsV[building_id[i]]->sideWall(this);
      if (building_observer) building_observer("sidewall",building_id[i]);
    }
  }


  ///////////////////////////////////////////
  //      Rooftop Parameterization        ///
  ///////////////////////////////////////////
  if (stage) stage("sidewall");
  if (parameterizations.rooftopFlag > 0) {
    qes::log::info() << "[QES-WINDS]\t Applying rooftop parameterization...\n";
    for (size_t i = 0; i < allBuildingsV.size(); i++) {
      allBuildingsV[building_id[i]]->rooftop(this);
      if (building_observer) building_observer("rooftop",building_id[i]);
    }
  }

  if (stage) stage("rooftop");
  wall->setVelocityZero(this);
  if (stage) stage("solid_mask");
  if (parameterizations.edgeDiffusion > 0) {
    qes::log::info() << "[QES-WINDS]\t Applying edge diffusion...\n";
    edge_diffusion::apply(*this, edge_inflow, parameterizations.edgeDiffusion, parameterizations.edgeDiffusionFloor,
                          parameterizations.edgeDiffusionKeepFarWake);
    if (stage) stage("edge_diffusion");
  }
  tallBuildingWeight.clear();
  if (parameterizations.tallBuildingsFlag != 0) {
    qes::log::info() << "[QES-WINDS]\t Applying tall-building zone...\n";
    applyTallBuildings(inflow_u, inflow_v);
    if (stage) stage("tall_buildings");
  }

  auto finish_param = std::chrono::high_resolution_clock::now();// Finish recording execution time

  std::chrono::duration<float> elapsed_param = finish_param - start_param;
  qes::log::info() << "\t\t elapsed time: " << elapsed_param.count() << " s\n";
}

void WINDSGeneralData::applySpreadingWake(const std::function<void(const char *,int)> &building_observer)
{
  // docs/spreading-wake.md: (1) every building's geometry from the
  // roof-level wind after the upwind cavity, (2) its shelter from every wake at
  // its roof point, (3) one pass that accumulates the deficit D and U_H^2 G,
  // (4) the cavities with the sheltered roof speed, (5) the deficit applied to
  // every interior face that no cavity wrote. Steps 2 and 3 combine buildings
  // by maximum, so the result does not depend on their order or on threads.
  // With the tall-building option step 3 combines the deficits by the root sum of
  // squares, which is also independent of the order up to rounding.
  const auto faces = std::size_t(domain.numFaceCentered());
  wakeDeficitU.assign(faces, 0.0f);
  wakeDeficitV.assign(faces, 0.0f);
  wakeRoofSpeed2U.assign(faces, 0.0f);
  wakeCavity.assign(faces, 0);
  const auto count = allBuildingsV.size();
  std::vector<PolyBuilding *> buildings(count);
  std::vector<SpreadingWake> wakes;
  wakes.reserve(count);
  std::vector<double> roof_u(count), roof_v(count);
  for (std::size_t n = 0; n < count; n++) {
    buildings[n] = dynamic_cast<PolyBuilding *>(allBuildingsV[building_id[n]]);
    if (!buildings[n]) throw qes::RuntimeError("The spreading wake requires polygon buildings");
    PolyBuilding::WakePreamble preamble;
    buildings[n]->prepareWake(this, preamble);
    wakes.emplace_back(buildings[n]->spreadingWakeFootprint(), domain);
    roof_u[n] = buildings[n]->u0_h;
    roof_v[n] = buildings[n]->v0_h;
  }
  std::vector<float> shelter(count, 1.0f);
  for (std::size_t n = 0; n < count; n++) {
    const int i = buildings[n]->i_building_cent, j = buildings[n]->j_building_cent, k = buildings[n]->k_end;
    float deficit = 0.0f;
    for (const auto &wake : wakes)
      deficit = std::max({ deficit, wake.point(0, i, j, k), wake.point(1, i, j, k) });
    shelter[n] = 1.0f - deficit;
  }
  for (std::size_t n = 0; n < count; n++) {
    const double u = roof_u[n] * shelter[n], v = roof_v[n] * shelter[n];
    wakes[n].accumulate(u * u + v * v, wakeDeficitU, wakeDeficitV, wakeRoofSpeed2U, parameterizations.tallBuildingsFlag != 0);
  }
  for (std::size_t n = 0; n < count; n++) {
    PolyBuilding::WakePreamble preamble;
    buildings[n]->prepareWake(this, preamble);
    buildings[n]->u0_h *= shelter[n];
    buildings[n]->v0_h *= shelter[n];
    buildings[n]->applyWake(this, building_id[n], preamble, true);
    if (building_observer) building_observer("wake", building_id[n]);
  }
  auto [nx, ny, nz] = domain.getDomainCellNum();
  for (int k = 1; k < nz - 1; k++)
    for (int j = 1; j < ny - 1; j++)
      for (int i = 1; i < nx - 1; i++) {
        const long f = domain.face(i, j, k);
        if (!(wakeCavity[f] & 1)) u0[f] *= 1.0f - wakeDeficitU[f];
        if (!(wakeCavity[f] & 2)) v0[f] *= 1.0f - wakeDeficitV[f];
      }
}

void WINDSGeneralData::resetICellFlag()
{
  for (size_t id = 0; id < icellflag.size(); id++) {
    icellflag[id] = icellflag_initial[id];
  }
  return;
}

void WINDSGeneralData::mergeSort(std::vector<float> &effective_height, std::vector<int> &building_id)
{
  // if the size of the array is 1, it is already sorted
  if (building_id.size() == 1) {
    return;
  }

  if (building_id.size() > 1) {
    // make left and right sides of the data
    std::vector<float> effective_height_L, effective_height_R;
    std::vector<int> building_id_L, building_id_R;
    effective_height_L.resize(building_id.size() / 2);
    effective_height_R.resize(building_id.size() - building_id.size() / 2);
    building_id_L.resize(building_id.size() / 2);
    building_id_R.resize(building_id.size() - building_id.size() / 2);

    // copy data from the main data set to the left and right children
    size_t lC = 0, rC = 0;
    for (size_t i = 0; i < building_id.size(); i++) {
      if (i < building_id.size() / 2) {
        effective_height_L[lC] = effective_height[i];
        building_id_L[lC++] = building_id[i];

      } else {
        effective_height_R[rC] = effective_height[i];
        building_id_R[rC++] = building_id[i];
      }
    }
    // recursively sort the children
    mergeSort(effective_height_L, building_id_L);
    mergeSort(effective_height_R, building_id_R);

    // compare the sorted children to place the data into the main array
    lC = rC = 0;
    for (size_t i = 0; i < building_id.size(); i++) {
      if (rC == effective_height_R.size() || (lC != effective_height_L.size() && effective_height_L[lC] < effective_height_R[rC])) {
        effective_height[i] = effective_height_L[lC];
        building_id[i] = building_id_L[lC++];
      } else {
        effective_height[i] = effective_height_R[rC];
        building_id[i] = building_id_R[rC++];
      }
    }
  }

  return;
}

void WINDSGeneralData::validateInflow(const InflowCondition &inflow) const
{
  if (inflow.profile_kind != dtcc_qes::ProfileKind::Log
      && inflow.profile_kind != dtcc_qes::ProfileKind::LayerTable)
    throw qes::InputError("Unsupported profile kind");
  const float x = inflow.site_xcoord, y = inflow.site_ycoord;
  if (!std::isfinite(x) || !std::isfinite(y) || x < 0 || y < 0
      || x >= (domain.nx() - 1) * domain.dx()
      || y >= (domain.ny() - 1) * domain.dy())
    throw qes::InputError("Wind sensor must be inside the horizontal domain");
  if (!std::isfinite(inflow.site_z0) || inflow.site_z0 <= 0
      || !std::isfinite(inflow.site_one_overL))
    throw qes::InputError("Sensor roughness must be positive and stability must be finite");
  if (!std::isfinite(inflow.site_z_ref) || inflow.site_z_ref <= 0
      || !std::isfinite(inflow.site_U_ref) || inflow.site_U_ref < 0
      || !std::isfinite(inflow.site_wind_dir))
    throw qes::InputError("Sensor heights must be positive; speeds non-negative; all profile values finite");
}
