// SPDX-License-Identifier: GPL-3.0-only
#pragma once

// Internal to the native runner. Bindings must never include this header.
#include "wind_config.h"
#include "winds/WindModelInputs.h"
#include "qes/Domain.h"
#include <vector>

namespace dtcc_qes {
// Validated float32 inputs of the wind and turbulence models. All conversion
// from the float64 boundary to QES float lives in model_inputs.cpp.
struct ModelInputs {
  int nx = 0, ny = 0, nz = 0;
  float spacing = 0;
  std::vector<float> layers; // Explicit layer thicknesses; empty for uniform cells.
  std::vector<BuildingFootprint> buildings;
  BuildingParameterizations parameterizations;
  InflowCondition inflow;
  TurbulenceConfig turbulence;
  bool turbulence_enabled = false;

  ModelInputs(const GridConfig &, const ModelSettings &, const BuildingArrays &,
              const TurbulenceSettings & = {});
  void set_condition(const WindCondition &);
};
float qes_tolerance(const SolverOptions &);
double solver_tolerance(const SolverOptions &);
// Zero selects the frozen mode default; adaptive control accepts only zero.
// grid_relaxation resolves the factor from the physical cells across the shorter side.
float solver_relaxation(const SolverOptions &, bool adaptive, int short_side_cells);
// "velocity" and "fixed" are legacy/bounded options; "velocity" needs a reference speed.
void validate_stop_rule(const SolverOptions &, bool adaptive, double reference_speed);
std::vector<float> vertical_faces(const GridConfig &);
qes::Domain make_domain(const ModelInputs &);
}
