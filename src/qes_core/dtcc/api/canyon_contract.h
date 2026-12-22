// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include "wind_config.h"
#include <stdexcept>

namespace dtcc_qes {
// Validate supported canyon combinations before attaching state.
inline void validate_canyon_contract(const CanyonOptions& e,const ModelSettings& m,bool turbulence,
                                    int mixing_length_method=0) {
  canyon_model_name(e.canyon_model);
  if(e.canyon_model==CanyonModel::Legacy) return;
  if(m.street_canyon_flag!=1 || m.rooftop_flag!=1 || m.upwind_cavity_flag!=2 ||
     m.wake_flag!=2 || m.high_rise_flag!=0 || m.sidewall_flag!=1 || m.street_intersection_flag!=0 || m.angle_fade!=0 || m.wake_blend!=0 || m.edge_diffusion!=0 || m.edge_diffusion_floor!=0 || m.edge_diffusion_keep_far_wake || m.canyon_end_fade || m.canyon_vortex!=0 || m.along_street_projection!=0 || m.canyon_search!=0 || m.along_street_profile!=0 || m.lee_cavity!=0 || m.district_background || m.tall_buildings_flag!=0 ||
     (turbulence && (!e.canyon_baseline_turbulence || mixing_length_method!=0)))
    throw std::invalid_argument("Research canyon models require frozen legacy parameterizations and standard turbulence");
}
}
