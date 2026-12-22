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


#include <algorithm>
#include <stdexcept>
#include "util/QESLog.h"
#include "WINDSGeneralData.h"
#include "LogProfile.h"
#include "LayerProfile.h"
#include "EdgeDiffusion.h"
#include "CanyonEndFade.h"
#include "PolyBuilding.h"

#include <algorithm>
#include <chrono>
#include <exception>
#include <utility>
#include "util/QESException.h"

namespace {

struct GridBox
{
  int i0 = 0, i1 = -1, j0 = 0, j1 = -1;
  bool active() const { return i0 <= i1 && j0 <= j1; }
};

inline bool boxesOverlap(const GridBox &a, const GridBox &b)
{
  return a.i0 <= b.i1 && b.i0 <= a.i1 && a.j0 <= b.j1 && b.j0 <= a.j1;
}

// Order-preserving DAG wave scheduler: any two overlapping indices (a < b) are
// assigned wave[a] < wave[b], so executing waves sequentially and items within
// each wave in parallel is race-free and bit-identical to sequential order.
std::vector<std::vector<int>> buildOrderPreservingWaves(const std::vector<GridBox> &boxes)
{
  const int n = static_cast<int>(boxes.size());
  if (n == 0) return {};
  std::vector<int> wave(n, 0);
  std::vector<int> active_indices;
  active_indices.reserve(n);
  int max_wave = 0;
  for (int p = 0; p < n; ++p) {
    const GridBox &bp = boxes[p];
    if (!bp.active()) {
      wave[p] = 0;
      continue;
    }
    int w = 0;
    for (int prev : active_indices) {
      if (wave[prev] >= w && boxesOverlap(boxes[prev], bp)) {
        w = wave[prev] + 1;
      }
    }
    wave[p] = w;
    if (w > max_wave) max_wave = w;
    active_indices.push_back(p);
  }
  std::vector<std::vector<int>> waves(static_cast<std::size_t>(max_wave + 1));
  for (int p = 0; p < n; ++p) {
    waves[static_cast<std::size_t>(wave[p])].push_back(p);
  }
  return waves;
}

}// namespace

WINDSGeneralData::WINDSGeneralData(qes::Domain domain_in)
  : ibuilding_flag_storage_(std::make_shared<std::vector<int>>()),
    icellflag_initial_storage_(std::make_shared<std::vector<int>>()),
    domain(std::move(domain_in)),
    ibuilding_flag(*ibuilding_flag_storage_),
    icellflag_initial(*icellflag_initial_storage_)
{
  qes::log::info() << "-------------------------------------------------------------------" << std::endl;
  qes::log::info() << "[QES-WINDS]\t Initialization of wind model...\n";
  allocateMemory(true);
}

WINDSGeneralData::WINDSGeneralData(qes::Domain domain_in, const std::vector<BuildingFootprint> &buildings,
                                   const BuildingParameterizations &parameterizations_in, float site_z0,
                                   bool materialize_coefficients)
  : ibuilding_flag_storage_(std::make_shared<std::vector<int>>()),
    icellflag_initial_storage_(std::make_shared<std::vector<int>>()),
    domain(std::move(domain_in)),
    parameterizations(parameterizations_in),
    ibuilding_flag(*ibuilding_flag_storage_),
    icellflag_initial(*icellflag_initial_storage_)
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
  allocateMemory(materialize_coefficients);

  // defining ground solid cells (ghost cells below the surface)
  const int cx_max = domain.nx() - 1;
  const int cy_max = domain.ny() - 1;
#pragma omp parallel for schedule(static)
  for (int j = 0; j < cy_max; j++) {
    const long base = domain.cell(0, j, 0);
    for (int i = 0; i < cx_max; i++) {
      icellflag[base + i] = 2;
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

  const std::size_t n_buildings = buildings.size();
  if (n_buildings > 0) {
    qes::log::info() << "[QES-WINDS]\t Consolidating building data..." << std::endl;
  }

  ownedBuildings_.reserve(n_buildings);
  allBuildingsV.reserve(n_buildings);
  building_id.reserve(n_buildings);
  effective_height.resize(n_buildings);

  for (size_t i = 0; i < n_buildings; i++) {
    const auto &footprint = buildings[i];
    ownedBuildings_.push_back(std::make_unique<PolyBuilding>(footprint.vertices, footprint.height,
                                                             footprint.base_height, static_cast<int>(i)));
    allBuildingsV.push_back(ownedBuildings_.back().get());
    int j = static_cast<int>(i);
    building_id.push_back(j);
    allBuildingsV[j]->ID = j;
    allBuildingsV[j]->ringOffsets = footprint.ring_offsets;
  }

  if (n_buildings > 0) {
    std::vector<std::exception_ptr> setup_errors(n_buildings);
#pragma omp parallel for schedule(dynamic, 16) if (n_buildings > 32)
    for (int j = 0; j < static_cast<int>(n_buildings); ++j) {
      try {
        auto *pb = static_cast<PolyBuilding *>(allBuildingsV[j]);
        pb->setPolyBuilding(this);
        pb->computeCellBounds(this);
        pb->prepareParameterFaces(this);
        effective_height[j] = pb->height_eff;
      } catch (...) {
        setup_errors[j] = std::current_exception();
      }
    }
    for (const auto &err : setup_errors) {
      if (err) std::rethrow_exception(err);
    }

    std::vector<GridBox> boxes(n_buildings);
    for (std::size_t j = 0; j < n_buildings; ++j) {
      const auto *b = allBuildingsV[j];
      boxes[j] = { b->i_start, b->i_end, b->j_start, b->j_end };
    }
    const auto waves = buildOrderPreservingWaves(boxes);
    for (const auto &wave : waves) {
      const int ws = static_cast<int>(wave.size());
#pragma omp parallel for schedule(dynamic, 8) if (ws > 16)
      for (int idx = 0; idx < ws; ++idx) {
        const int j = wave[idx];
        static_cast<PolyBuilding *>(allBuildingsV[j])->rasterizeCellFlags(this, j);
      }
    }
  }

  // Parameterizations run over buildings in order of height.
  qes::log::info() << "[QES-WINDS]\t Sorting buildings by height..." << std::flush;
  mergeSort(effective_height, building_id);

  auto buildingsetup_finish = std::chrono::high_resolution_clock::now();// Finish recording execution time

  std::chrono::duration<float> elapsed_cut = buildingsetup_finish - buildingsetup_start;
  qes::log::info() << "\t\t elapsed time: " << elapsed_cut.count() << " s\n";

  auto wallsetup_start = std::chrono::high_resolution_clock::now();

  wall = std::make_unique<Wall>();
  if (materialize_coefficients) {
    qes::log::info() << "[QES-WINDS]\t Defining solid walls..." << std::flush;
    // Boundary condition for building edges
    wall->defineWalls(this);
    wall->solverCoefficients(this);
  }

  auto wallsetup_finish = std::chrono::high_resolution_clock::now();// Finish recording execution time
  std::chrono::duration<float> elapsed_wall = wallsetup_finish - wallsetup_start;
  qes::log::info() << "\t\t elapsed time: " << elapsed_wall.count() << " s\n";

  auto &initial_flags = *icellflag_initial_storage_;
  const std::size_t n_cells = icellflag.size();
#pragma omp parallel for schedule(static)
  for (std::size_t id = 0; id < n_cells; ++id) {
    initial_flags[id] = icellflag[id];
  }

  if (n_buildings > 0) {
    std::vector<GridBox> roof_boxes(n_buildings);
    for (std::size_t p = 0; p < n_buildings; ++p) {
      const auto *b = allBuildingsV[building_id[p]];
      if (b->i_start < b->i_end - 1 && b->j_start < b->j_end - 1) {
        roof_boxes[p] = {
          std::max(0, b->i_start - 1), b->i_end - 2,
          std::max(0, b->j_start - 1), b->j_end - 2
        };
      }
    }
    rooftopWaves_ = buildOrderPreservingWaves(roof_boxes);

    if (parameterizations.exposedFaces) {
      const int cz_max = domain.nz() - 1;
      std::vector<int> max_solid_k(static_cast<std::size_t>(cx_max) * static_cast<std::size_t>(cy_max), 0);
#pragma omp parallel for schedule(static)
      for (int j = 0; j < cy_max; ++j) {
        int *row = max_solid_k.data() + static_cast<std::size_t>(j) * static_cast<std::size_t>(cx_max);
        for (int k = 1; k < cz_max; ++k) {
          const long base = domain.cell(0, j, k);
          for (int i = 0; i < cx_max; ++i) {
            const int f = icellflag_initial[base + i];
            if (f == 0 || f == 2) {
              row[i] = k;
            }
          }
        }
      }
#pragma omp parallel for schedule(dynamic, 16) if (n_buildings > 32)
      for (int j = 0; j < static_cast<int>(n_buildings); ++j) {
        static_cast<PolyBuilding *>(allBuildingsV[j])->precomputeEdgeExposure(this, max_solid_k);
      }
    }
  }
}

WINDSGeneralData::WINDSGeneralData(const WINDSGeneralData &src, WorkerTag)
  : ibuilding_flag_storage_(src.ibuilding_flag_storage_),
    icellflag_initial_storage_(src.icellflag_initial_storage_),
    is_worker_(true),
    groundRoughness(src.groundRoughness),
    profileDirection(src.profileDirection),
    cavity_factor(src.cavity_factor),
    wake_factor(src.wake_factor),
    lengthf_coeff(src.lengthf_coeff),
    domain(src.domain),
    parameterizations(src.parameterizations),
    ibuilding_flag(*ibuilding_flag_storage_),
    building_id(src.building_id),
    z0(src.z0),
    icellflag(src.icellflag_initial),
    icellflag_initial(*icellflag_initial_storage_),
    terrain(src.terrain),
    terrain_face_id(src.terrain_face_id),
    effective_height(src.effective_height),
    wall(std::make_unique<Wall>()),
    rooftopWaves_(src.rooftopWaves_)
{
  const long numcell_face = domain.numFaceCentered();
  u0.resize(numcell_face, 0.0f);
  v0.resize(numcell_face, 0.0f);
  w0.resize(numcell_face, 0.0f);
  // Output faces u/v/w are allocated lazily only when finalize() / observe_faces() writes them.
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


void WINDSGeneralData::allocateMemory(bool materialize_coefficients)
{
  qes::log::info() << "[QES-WINDS]\t Allocating Memory..." << std::flush;

  long numcell_cout_2d = domain.numHorizontalCellCentered(); // (nx - 1) * (ny - 1)
  long numcell_cent = domain.numCellCentered(); // (nx - 1) * (ny - 1) * (nz - 1)
  long numcell_face = domain.numFaceCentered(); // nx * ny * nz

  if (materialize_coefficients) {
    // Resize the coefficients for use with the solver
    e.resize(numcell_cent, 1.0);
    f.resize(numcell_cent, 1.0);
    g.resize(numcell_cent, 1.0);
    h.resize(numcell_cent, 1.0);
    m.resize(numcell_cent, 1.0);
    n.resize(numcell_cent, 1.0);
  }

  icellflag.resize(numcell_cent, 1);
  icellflag_initial_storage_->resize(numcell_cent, 1);

  ibuilding_flag_storage_->resize(numcell_cent, -1);

  terrain.resize(numcell_cout_2d, 0.0);
  terrain_face_id.resize(domain.nx() * domain.ny(), 1);

  // Set the Wind Velocity data elements to be of the correct size
  // Initialize u0,v0, and w0 to 0.0
  u0.resize(numcell_face, 0.0);
  v0.resize(numcell_face, 0.0);
  w0.resize(numcell_face, 0.0);
  if (materialize_coefficients) {
    // Initialize u,v and w to 0.0 for standalone/native callers; production allocates lazily if needed.
    u.resize(numcell_face, 0.0);
    v.resize(numcell_face, 0.0);
    w.resize(numcell_face, 0.0);
  }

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

  const int nx = domain.nx(), ny = domain.ny(), nz = domain.nz();
  const std::size_t num_face = static_cast<std::size_t>(domain.numFaceCentered());
  const std::size_t plane_faces = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
  if (u0.size() != num_face) u0.resize(num_face, 0.0f);
  if (v0.size() != num_face) v0.resize(num_face, 0.0f);
  if (w0.size() != num_face) w0.resize(num_face, 0.0f);

  bool flat_terrain = true;
  for (int t_id : terrain_face_id) {
    if (t_id != 1) {
      flat_terrain = false;
      break;
    }
  }

  if (inflow.profile_kind != dtcc_qes::ProfileKind::Log || flat_terrain) {
    // applyLogProfile (flat) and applyLayerProfile overwrite k = 1..nz-2 of u0, v0, w0.
    // Only the lower ghost plane (k = 0) and upper face plane (k = nz - 1) need zeroing.
    if (nz > 0) {
      std::fill_n(u0.data(), plane_faces, 0.0f);
      std::fill_n(v0.data(), plane_faces, 0.0f);
      std::fill_n(w0.data(), plane_faces, 0.0f);
    }
    if (nz > 1) {
      const std::size_t top_off = static_cast<std::size_t>(nz - 1) * plane_faces;
      std::fill_n(u0.data() + top_off, plane_faces, 0.0f);
      std::fill_n(v0.data() + top_off, plane_faces, 0.0f);
      std::fill_n(w0.data() + top_off, plane_faces, 0.0f);
    }
  } else {
#pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; ++k) {
      const std::size_t off = static_cast<std::size_t>(k) * plane_faces;
      std::fill_n(u0.data() + off, plane_faces, 0.0f);
      std::fill_n(v0.data() + off, plane_faces, 0.0f);
      std::fill_n(w0.data() + off, plane_faces, 0.0f);
    }
  }

  auto start_InputWindProfile = std::chrono::high_resolution_clock::now();// Finish recording execution time

  if (inflow.profile_kind == dtcc_qes::ProfileKind::Log) applyLogProfile(inflow, this);
  else applyLayerProfile(inflow, this);

  max_velmag = 0.0;
  if (inflow.profile_kind == dtcc_qes::ProfileKind::Log) {
    if (flat_terrain && nx > 0 && ny > 0 && nz >= 2) {
      const long icell_face = domain.face(0, 0, nz - 2);
      const double u_val = u0[icell_face];
      const double v_val = v0[icell_face];
      max_velmag = static_cast<float>(std::sqrt(u_val * u_val + v_val * v_val));
    } else if (nz >= 2) {
      double max_sq = 0.0;
      const int k_top = nz - 2;
#pragma omp parallel for schedule(static) reduction(max:max_sq)
      for (int j = 0; j < ny; ++j) {
        const long base = domain.face(0, j, k_top);
        for (int i = 0; i < nx; ++i) {
          const double u_val = u0[base + i];
          const double v_val = v0[base + i];
          const double sq = u_val * u_val + v_val * v_val;
          if (sq > max_sq) max_sq = sq;
        }
      }
      max_velmag = static_cast<float>(std::sqrt(max_sq));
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
  // The district background is part of the background, not of any zone: applied first, so that every
  // zone and the edge diffusion's inflow see the local background. The tall-building zone keeps the
  // undisturbed approach flow as its reference (inflow_u/v above, captured before the district).
  district = district_background::Field{};
  if (parameterizations.districtBackground) {
    district = district_background::build(*this);
    district_background::apply(*this, district);
    if (stage) stage("district_background");
  }
  edge_diffusion::Inflow edge_inflow;
  if (parameterizations.edgeDiffusion > 0) edge_inflow = edge_diffusion::capture(*this);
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
    const std::size_t n_bldg = allBuildingsV.size();
    if (building_observer || n_bldg <= 16) {
      for (size_t i = 0; i < n_bldg; i++) {
        allBuildingsV[building_id[i]]->upwindCavity(this);
        if (building_observer) building_observer("cavity",building_id[i]);
      }
    } else {
      const int nx = domain.nx(), ny = domain.ny();
      std::vector<GridBox> boxes(n_bldg);
#pragma omp parallel for schedule(static) if (n_bldg > 64)
      for (int p = 0; p < static_cast<int>(n_bldg); ++p) {
        const auto *b = allBuildingsV[building_id[p]];
        const auto *pb = dynamic_cast<const PolyBuilding *>(b);
        if (pb) {
          int i0, i1, j0, j1;
          if (pb->upwindCavityBounds(this, i0, i1, j0, j1)) {
            boxes[p] = { i0, i1, j0, j1 };
          }
        } else {
          boxes[p] = { 0, nx - 1, 0, ny - 1 };
        }
      }
      const auto waves = buildOrderPreservingWaves(boxes);
      for (const auto &wave : waves) {
        const int ws = static_cast<int>(wave.size());
#pragma omp parallel for schedule(dynamic, 4) if (ws > 8)
        for (int idx = 0; idx < ws; ++idx) {
          allBuildingsV[building_id[wave[idx]]]->upwindCavity(this);
        }
      }
    }
  }

  //////////////////////////////////////////////////
  //   Far-Wake and Cavity Parameterizations     ///
  //////////////////////////////////////////////////
  if (stage) stage("cavity");
  if (parameterizations.wakeFlag == 3) {
    qes::log::info() << "[QES-WINDS]\t Applying spreading wake parameterization...\n";
    applySpreadingWake(building_observer);
  } else {
    wakeDeficitU.clear(); wakeDeficitV.clear(); wakeRoofSpeed2U.clear(); wakeCavity.clear();
    if (parameterizations.wakeFlag > 0) {
      qes::log::info() << "[QES-WINDS]\t Applying wake behind building parameterization...\n";
      for (size_t i = 0; i < allBuildingsV.size(); i++) {
        allBuildingsV[building_id[i]]->polygonWake(this, building_id[i]);
        if (building_observer) building_observer("wake",building_id[i]);
      }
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
  // The along-street profile uses absolute heights: no terrain, every column's first fluid face at k = 1.
  const bool flat_ground = std::all_of(terrain.begin(), terrain.end(), [](float h) { return h == 0.f; })
                           && std::all_of(terrain_face_id.begin(), terrain_face_id.end(), [](int k) { return k == 1; });
  if ((parameterizations.canyonSearch != 0 || parameterizations.alongStreetProfile != 0) && !flat_ground)
    throw std::invalid_argument("canyon_search and along_street_profile require flat ground");
  if (parameterizations.streetCanyonFlag == 1 && parameterizations.alongStreetProfile == 2) {
    // along_street_profile=mw_cap_v1: pass 1 is production's canyon stage, pass 2 only caps.
    qes::log::info() << "[QES-WINDS]\t Applying street canyon parameterization (capped along-street profile)...\n";
    // The passes keep their state on this object: release it on every exit, so that a pass that
    // throws (a trace limit, for one) leaves no candidates for the next condition to apply.
    struct CapState {
      WINDSGeneralData &wind;
      ~CapState()
      {
        wind.canyonPass = 0;
        wind.canyonBoundU.clear(), wind.canyonBoundV.clear();
        std::vector<char>().swap(wind.canyonWrittenU), std::vector<char>().swap(wind.canyonWrittenV);
      }
    } cap_state{*this};
    canyonBoundU.clear(), canyonBoundV.clear();
    canyonWrittenU.assign(u0.size(), 0), canyonWrittenV.assign(v0.size(), 0);
    canyonPass = 1;
    for (size_t i = 0; i < allBuildingsV.size(); i++) {
      allBuildingsV[building_id[i]]->streetCanyon(this);
      if (building_observer) building_observer("canyon",building_id[i]);
    }
    // Pass 2 reads the pass-1 field from u0/v0 and writes only canyonBoundU/V, so u0/v0 stay the
    // pass-1 field until the candidates are applied below.
    canyonPass = 2;
    for (size_t i = 0; i < allBuildingsV.size(); i++)
      allBuildingsV[building_id[i]]->streetCanyon(this);
    for (const auto &[face, entry] : canyonBoundU) u0[face] = entry.second;
    for (const auto &[face, entry] : canyonBoundV) v0[face] = entry.second;
  } else if (parameterizations.streetCanyonFlag == 1) {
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
    const std::size_t n_bldg = allBuildingsV.size();
    if (building_observer || n_bldg <= 16 || rooftopWaves_.empty()) {
      for (size_t i = 0; i < n_bldg; i++) {
        allBuildingsV[building_id[i]]->rooftop(this);
        if (building_observer) building_observer("rooftop",building_id[i]);
      }
    } else {
      for (const auto &wave : rooftopWaves_) {
        const int ws = static_cast<int>(wave.size());
#pragma omp parallel for schedule(dynamic, 4) if (ws > 8)
        for (int idx = 0; idx < ws; ++idx) {
          allBuildingsV[building_id[wave[idx]]]->rooftop(this);
        }
      }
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
  if (wakeDeficitU.size() != faces) wakeDeficitU.resize(faces);
  if (wakeDeficitV.size() != faces) wakeDeficitV.resize(faces);
  if (wakeRoofSpeed2U.size() != faces) wakeRoofSpeed2U.resize(faces);
  if (wakeCavity.size() != faces) wakeCavity.resize(faces);
#pragma omp parallel for schedule(static)
  for (std::size_t f = 0; f < faces; ++f) {
    wakeDeficitU[f] = 0.0f;
    wakeDeficitV[f] = 0.0f;
    wakeRoofSpeed2U[f] = 0.0f;
    wakeCavity[f] = 0;
  }

  const auto count = allBuildingsV.size();
  std::vector<PolyBuilding *> buildings(count);
  std::vector<PolyBuilding::WakePreamble> preambles(count);
  std::vector<SpreadingWake> wakes;
  wakes.reserve(count);
  std::vector<double> roof_u(count), roof_v(count);
  for (std::size_t n = 0; n < count; n++) {
    buildings[n] = dynamic_cast<PolyBuilding *>(allBuildingsV[building_id[n]]);
    if (!buildings[n]) throw qes::RuntimeError("The spreading wake requires polygon buildings");
    buildings[n]->prepareWake(this, preambles[n]);
    wakes.emplace_back(buildings[n]->spreadingWakeFootprint(), domain);
    roof_u[n] = buildings[n]->u0_h;
    roof_v[n] = buildings[n]->v0_h;
  }
  std::vector<float> shelter(count, 1.0f);
#pragma omp parallel for schedule(dynamic, 16) if (count > 32)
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
    buildings[n]->u0_h = roof_u[n] * shelter[n];
    buildings[n]->v0_h = roof_v[n] * shelter[n];
    buildings[n]->applyWake(this, building_id[n], preambles[n], true);
    if (building_observer) building_observer("wake", building_id[n]);
  }
  const int nx = domain.nx(), ny = domain.ny(), nz = domain.nz();
#pragma omp parallel for schedule(static) collapse(2)
  for (int k = 1; k < nz - 1; k++) {
    for (int j = 1; j < ny - 1; j++) {
      const long base = domain.face(0, j, k);
      for (int i = 1; i < nx - 1; i++) {
        const long f = base + i;
        if (!(wakeCavity[f] & 1)) u0[f] *= 1.0f - wakeDeficitU[f];
        if (!(wakeCavity[f] & 2)) v0[f] *= 1.0f - wakeDeficitV[f];
      }
    }
  }
}

void WINDSGeneralData::resetICellFlag()
{
  const std::size_t n_cells = icellflag.size();
#pragma omp parallel for schedule(static)
  for (std::size_t id = 0; id < n_cells; id++) {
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
