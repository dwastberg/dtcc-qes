// SPDX-License-Identifier: GPL-3.0-only
// Derived from QES-Winds (University of Utah, University of Minnesota Duluth); see src/qes_core/PROVENANCE.md.
#pragma once

/** @file WindModelInputs.h
 * @brief Plain in-memory inputs of the wind and turbulence models.
 *
 * These replace the former XML parameter classes (SimulationParameters,
 * MetParams, Sensor, TimeSeries, BuildingsParams and TURBParams). Field names
 * follow those parameters so the model code reads as before.
 */

#include "util/PolygonVertex.h"
#include "dtcc/api/profile_types.h"
#include <stdexcept>
#include <vector>

/** One extruded polygon building: a closed, clockwise ring in the local frame. */
struct BuildingFootprint
{
  std::vector<polyVert> vertices;
  float height = 0; /**< metres above the base */
  float base_height = 0; /**< metres above the ground */
  std::vector<std::size_t> ring_offsets;
};

/** Empirical building parameterizations (formerly BuildingsParams). */
struct BuildingParameterizations
{
  bool exposedFaces = false;
  bool canonicalFaces = false;
  float wallRoughness = 0.001; /**< wall roughness length (m) */
  int rooftopFlag = 1; /**< 0 none, 1 log profile, 2 vortex */
  int upwindCavityFlag = 2; /**< 0 none, 1 Rockle, 2 MVP, 3 HMVP */
  int streetCanyonFlag = 1; /**< 0 none, 1 Roeckle with Fackrel, 2 modified */
  int wakeFlag = 2; /**< 0 none, 1 Rockle, 2 modified Rockle, 3 modified Rockle cavity with the spreading far wake */
  int highRiseFlag = 0; /**< 0 off, 1 on */
  int sidewallFlag = 1; /**< 0 off, 1 on */
  int tallBuildingsFlag = 0; /**< 0 off, 1 the tall-building zone (wakeFlag 2 or 3); with wakeFlag 3 also root-sum-of-squares shelter */
  float angleFade = 0; /**< half-width (degrees) of the ramp replacing the 10 degree switch of the sidewall and upwind cavity; 0 keeps the switch */

  double wakeBlend = 0; /**< shear-layer growth for the code-2 wake */
  double edgeDiffusion = 0; /**< shear-layer growth (sigma per metre of fetch) of the composed perturbation; 0 off */
  double edgeDiffusionFloor = 0; /**< lower bound on the edge-diffusion sigma, in cells */
  bool districtBackground = false; /**< slow the background inside dense districts (DistrictBackground.h) */
  bool canyonEndFade = false; /**< fade the street canyon at its open ends over its own half-width (needs street canyon 1) */
  bool edgeDiffusionKeepFarWake = false; /**< no across-wind edge diffusion between two far-wake (flag 5) cells */
  int canyonVortex = 0; /**< 0 legacy cross vortex, 1 closed_loop_v1 (CanyonCirculation.h) */
  int alongStreetProjection = 0; /**< 0 legacy (QES sign), 1 signed f(U.t)t */
  int canyonSearch = 0; /**< 0 legacy (along the wind, reach Lr), 1 street_axis_v1 (along each face normal, reach Lr at normal incidence; implies the signed projection) */
  int leeCavity = 0; /**< 0 legacy reversed wind, 1 reflected_v1: -(U.n)n + (U.t)t in the code-2 cavity (PolygonWake.cpp), 2 reflected_gated_v1: reflected_v1 only on faces more than 22.5 degrees from the wind */
  int alongStreetProfile = 0; /**< 0 legacy log profile, 1 mw_v1 (Wang 2012 / Maison et al. 2022a, AlongStreetProfile.h), 2 mw_cap_v1 (mw_v1 as an upper bound) */

  void validateWakeDependencies() const
  {
    // These models consume width_eff / Lr computed by polygonWake. Upwind
    // cavity is independent and remains available with wake disabled.
    if (wakeFlag == 0 && (rooftopFlag != 0 || streetCanyonFlag != 0 || sidewallFlag != 0))
      throw std::invalid_argument("wake_flag must be nonzero when rooftop_flag, street_canyon_flag or sidewall_flag is enabled");
    if (!(wakeBlend >= 0 && wakeBlend <= .5f))
      throw std::invalid_argument("wake_blend must be finite and in [0, 0.5]");
    if (wakeBlend > 0 && wakeFlag != 2)
      throw std::invalid_argument("wake_blend requires wake=2");
    if (!(edgeDiffusion >= 0 && edgeDiffusion <= .5))
      throw std::invalid_argument("edge_diffusion must be finite and in [0, 0.5]");
    if (!(edgeDiffusionFloor >= 0 && edgeDiffusionFloor <= 1))
      throw std::invalid_argument("edge_diffusion_floor must be finite and in [0, 1]");
    if (edgeDiffusionFloor > 0 && edgeDiffusion == 0)
      throw std::invalid_argument("edge_diffusion_floor requires edge_diffusion");
    if (canyonEndFade && streetCanyonFlag != 1)
      throw std::invalid_argument("canyon_end_fade requires street_canyon=1");
    if (edgeDiffusionKeepFarWake && edgeDiffusion == 0)
      throw std::invalid_argument("edge_diffusion_keep_far_wake requires edge_diffusion");
    if (edgeDiffusion > 0 && (wakeFlag == 3 || wakeBlend > 0))
      throw std::invalid_argument("edge_diffusion cannot be combined with wake=3 or wake_blend");
    if (tallBuildingsFlag != 0 && wakeFlag != 2 && wakeFlag != 3)
      throw std::invalid_argument("tall_buildings_flag requires wake_flag 2 or 3");
    if (canyonVortex < 0 || canyonVortex > 1)
      throw std::invalid_argument("canyon_vortex must be legacy or closed_loop_v1");
    if (alongStreetProjection < 0 || alongStreetProjection > 1)
      throw std::invalid_argument("along_street_projection must be legacy or signed");
    if (canyonVortex != 0 || alongStreetProjection != 0) {
      // Same messages as Parameterizations (parameterizations.py).
      if (streetCanyonFlag != 1)
        throw std::invalid_argument("canyon_vortex and along_street_projection require street_canyon=1");
      if (canyonEndFade)
        throw std::invalid_argument("canyon_vortex and along_street_projection cannot be combined with canyon_end_fade");
      if (wakeFlag == 3 || wakeBlend > 0)
        throw std::invalid_argument("canyon_vortex and along_street_projection cannot be combined with wake=3 or wake_blend");
    }
    if (canyonSearch < 0 || canyonSearch > 1)
      throw std::invalid_argument("canyon_search must be legacy or street_axis_v1");
    if (alongStreetProfile < 0 || alongStreetProfile > 2)
      throw std::invalid_argument("along_street_profile must be legacy, mw_v1 or mw_cap_v1");
    if (alongStreetProfile == 2 && canyonSearch != 1)
      throw std::invalid_argument("along_street_profile=mw_cap_v1 requires canyon_search=street_axis_v1");
    if (canyonSearch != 0 || alongStreetProfile != 0) {
      // Same messages as Parameterizations (parameterizations.py).
      if (streetCanyonFlag != 1)
        throw std::invalid_argument("canyon_search and along_street_profile require street_canyon=1");
      if (canyonEndFade)
        throw std::invalid_argument("canyon_search and along_street_profile cannot be combined with canyon_end_fade");
      if (wakeFlag == 3 || wakeBlend > 0)
        throw std::invalid_argument("canyon_search and along_street_profile cannot be combined with wake=3 or wake_blend");
    }
    if (leeCavity < 0 || leeCavity > 2)
      throw std::invalid_argument("lee_cavity must be legacy, reflected_v1 or reflected_gated_v1");
    if (leeCavity != 0 && (wakeFlag != 2 || wakeBlend > 0))
      // Same message as Parameterizations (parameterizations.py).
      throw std::invalid_argument("lee_cavity requires wake=2 without wake_blend");
  }
};

/** Logarithmic inflow profile from one sensor (formerly Sensor and TimeSeries). */
struct InflowCondition
{
  float site_xcoord = 0, site_ycoord = 0; /**< sensor position in the local frame (m) */
  float site_U_ref = 0; /**< speed at the reference height (m/s) */
  float site_z_ref = 10; /**< reference height (m) */
  float site_wind_dir = 270; /**< direction the wind comes from (degrees clockwise from north) */
  float site_z0 = 0.1; /**< roughness length (m) */
  dtcc_qes::ProfileKind profile_kind = dtcc_qes::ProfileKind::Log;
  std::vector<float> layer_u, layer_v;
  float site_one_overL = 0; /**< inverse Obukhov length (1/m); zero is neutral */
};

/** QES-Turb settings (formerly TURBParams and the grid's stretching flag). */
struct TurbulenceConfig
{
  int methodLocalMixing = 0; /**< 0 height, 1 serial wall distance */
  float turbUpperBound = 20.0; /**< cap on stresses and TKE in units of u*^2 */
  int verticalStretching = 0; /**< 1 selects the nonuniform vertical derivatives */
  float site_z0 = 0.1; /**< reference roughness when there are no buildings (m) */
  float mixingLengthBound = 0; /**< Blackadar lambda (m); 0 keeps the unbounded kappa d */
  std::vector<float> inflowTkeHeights, inflowTkeValues; /**< ambient k(z) floor; empty: none */
  bool fixedHorizontalSpan = false; // Use an 8 m span for the horizontal turbulence gradients.
};
