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

/** @file WINDSGeneralData.h */

#pragma once

#include "DistrictBackground.h"
#include "CanyonCirculation.h"
#include <map>
#include <set>
#include <array>
#include <cstdint>
#include "dtcc/api/canyon_types.h"
#include <functional>
#include <vector>
#include <memory>
#include <cmath>

#define _USE_MATH_DEFINES
#define MIN_S(x, y) ((x) < (y) ? (x) : (y))
#define MAX_S(x, y) ((x) > (y) ? (x) : (y))

#include "WindModelInputs.h"

#include "qes/Domain.h"

#include "Building.h"

#include "LocalMixing.h"
#include "LocalMixingDefault.h"
#include "LocalMixingSerial.h"

#include "Wall.h"

/**
 * @class WindsGeneralData
 * @brief :document this:
 */
class WINDSGeneralData
{
private:
  void validateInflow(const InflowCondition &) const;
  std::vector<std::unique_ptr<Building>> ownedBuildings_;
  std::shared_ptr<std::vector<int>> ibuilding_flag_storage_;
  std::shared_ptr<std::vector<int>> icellflag_initial_storage_;
  bool is_worker_ = false;
  struct WorkerTag {};
  WINDSGeneralData(const WINDSGeneralData &src, WorkerTag);

public:
  /** Geometry-only model: allocated fields on the domain, no buildings or profile (test fixtures). */
  explicit WINDSGeneralData(qes::Domain domain_in);
  /**
   * Prepares the wind model on flat ground. Builds one stair-step building per
   * footprint, which the model owns, and optionally materializes solver coefficients.
   *
   * @param site_z0 inflow roughness length (m), used for the ground
   * @param materialize_coefficients when false, skips e..n and output face u/v/w allocation
   */
  WINDSGeneralData(qes::Domain domain_in, const std::vector<BuildingFootprint> &buildings,
                   const BuildingParameterizations &parameterizations, float site_z0,
                   bool materialize_coefficients = true);

  static std::unique_ptr<WINDSGeneralData> cloneForWorker(const WINDSGeneralData &src);

  virtual ~WINDSGeneralData() = default;
  WINDSGeneralData(const WINDSGeneralData &) = delete;
  WINDSGeneralData &operator=(const WINDSGeneralData &) = delete;

  void mergeSort(std::vector<float> &effective_height,
                 std::vector<int> &building_id);

  /** Sets the initial field u0/v0/w0 to the inflow's log profile. */
  void applyWindProfile(const InflowCondition &);

  // Private canyon state. Detached by WindRunner's solve scope on every exit.
  dtcc_qes::CanyonModel research_canyon_model=dtcc_qes::CanyonModel::Legacy;
  bool research_aligned_canyon=false;
  bool canyon_trace_roof=false;
  std::set<int> canyon_decision_buildings;
  std::function<void(const char *,int,const std::array<double,16>&)> canyon_decision_observer;
  std::vector<double> canyon_roof_trace;
  std::size_t canyon_voxel_roof_changes=0;
  std::vector<float> canyon_incident_u,canyon_incident_v;
  std::map<std::string,std::size_t> canyon_fallback_reasons;
  std::size_t canyon_core_u=0,canyon_core_v=0,canyon_core_w=0,canyon_roof_skipped=0;
  std::size_t canyon_changed_faces=0,canyon_roof_changes=0,canyon_audit_zones=0,canyon_W_changes=0;
  std::size_t canyon_qualified=0,canyon_fallback=0,canyon_writes=0;
  void resetCanyonCounters() {
    canyon_voxel_roof_changes=0;
    canyon_core_u=canyon_core_v=canyon_core_w=canyon_roof_skipped=0;
    canyon_changed_faces=canyon_roof_changes=canyon_audit_zones=canyon_W_changes=0;
    canyon_qualified=canyon_fallback=canyon_writes=0;
  }

  float groundRoughness = 0.1; // Inflow roughness; z0 below is overwritten by wall roughness.
  float profileDirection = 0; // Calm-layer fallback, in the log-profile convention.
  void applyParametrizations(const std::function<void(const char *)> &stage = {},
                            const std::function<void(const char *,int)> &building_observer = {});

  void resetICellFlag();
  void ensureMixingLengthStorage();
  std::vector<int> &mutableBuildingFlags() { return *ibuilding_flag_storage_; }
  bool isWorker() const noexcept { return is_worker_; }

  float cavity_factor = 1.0; /**< :document this: */
  float wake_factor = 0.0; /**< :document this: */
  float lengthf_coeff = 1.5; /**< :document this: */

  // General QES Domain Data -- winds does not create this... provide const & in constructor of WINDS...
  qes::Domain domain;

  BuildingParameterizations parameterizations; /**< Empirical models applied per solve */

  const std::vector<int> &ibuilding_flag; /**< :Building number flag (immutable after prepare): */
  std::vector<int> building_id; /**< :Building ID: */
  std::vector<Building *> allBuildingsV; /**< :Vector contains all of the building elements: */

  float z0{}; /**< In wallLogBC */

  ///@{
  /** Coefficient for SOR solver */
  std::vector<float> e, f, g, h, m, n;
  ///@}

  // The following are mostly used for output
  std::vector<int> icellflag;
  /**< Cell index flag (0 = Building, 1 = Fluid, 2 = Terrain, 3 = Upwind cavity,
                        4 = Cavity, 5 = Farwake, 6 = Street canyon, 9 = Sidewall, 10 = Rooftop) */
  const std::vector<int> &icellflag_initial;

  std::vector<float> terrain; /**< :document this: */
  std::vector<int> terrain_face_id; /**< Sensor function (inputWindProfile) */

  std::vector<float> effective_height; /**< Effective height of buildings */

  // Initial wind conditions
  ///@{
  /** Declaration of initial wind components (u0,v0,w0) */
  std::vector<float> u0, v0, w0;
  district_background::Field district; /**< density fields of the district background; empty when off */
  /** Stream function collected by the closed_loop_v1 canyon search for the current condition;
   *  consumed by canyon_circulation::apply, cleared by WindRunner's solve scope on every exit. */
  canyon_circulation::Edges canyonCirculationEdges;
  std::vector<float> canyonWidthU, canyonWidthV; /**< canyon width s of the last canyon write per face; only with canyon_end_fade */
  /** along_street_profile=mw_cap_v1 runs the canyon stage twice: pass 1 the legacy search and profile,
   *  marking the faces it writes; pass 2 the street_axis_v1 search, which reads the pass-1 field from
   *  u0/v0 (it writes neither) and collects caps of its along-street part on unmarked faces.
   *  Candidates keep the smallest |a'| per face. Scratch state of applyParametrizations, released on
   *  every exit from the canyon stage. */
  int canyonPass = 0;
  std::vector<char> canyonWrittenU, canyonWrittenV;
  std::map<long, std::pair<float, float>> canyonBoundU, canyonBoundV; /**< face -> (|a'|, new value) */
  // maintain a separate QESWindData for u0,v0,w0
  ///@}

  ///@{
  /** Declaration of final velocity field components (u,v,w) */
  std::vector<float> u, v, w;

  /// it really needs to use SimDataAccess.windData for the u, v, w....
  ///@}

  // local Mixing class and data
  std::vector<double> mixingLengths; /**< :document this: */

  float max_velmag{}; /**< In polygonWake */

  std::unique_ptr<Wall> wall; /**< :document this: */

  // Spreading far wake, wake code 3 (SpreadingWake.h). Appended to keep the
  // offsets of the members above. Sized only for code 3, otherwise empty.
  std::vector<float> wakeDeficitU, wakeDeficitV; /**< D = max_b G_b on u and v faces */
  std::vector<float> wakeRoofSpeed2U; /**< max_b U_H,b^2 G_b on u faces (m^2/s^2); k_w = 0.08 times this */
  std::vector<std::uint8_t> wakeCavity; /**< faces a cavity wrote: bit 0 u, bit 1 v */
  /** Wake code 3: shelter, spreading far wake and cavities, then the deficit on non-cavity faces. */
  void applySpreadingWake(const std::function<void(const char *,int)> &building_observer);
  /** Tall-building zone (Parameterizations.tall_buildings), written after every other zone. */
  void applyTallBuildings(const std::vector<float> &inflow_u, const std::vector<float> &inflow_v);
  std::vector<float> tallBuildingWeight; /**< largest weight of the tall-building zone on u faces; empty when the option is off */

protected:

  void allocateMemory(bool materialize_coefficients = true);

private:
  std::vector<std::vector<int>> rooftopWaves_;
};

