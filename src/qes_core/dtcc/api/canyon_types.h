// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <cstddef>
namespace dtcc_qes {
// Increment added by canyon_vortex=closed_loop_v1 (CanyonCirculation.h), before projection.
struct CanyonCirculationStats {
  std::size_t loops = 0, limited = 0, cells = 0, horizontal_faces = 0, vertical_faces = 0, vertical_above_2 = 0;
  double max_divergence = 0, rms_divergence = 0; // s^-1, over the cells the loops touch
  double peak_horizontal = 0, rms_horizontal = 0, peak_vertical = 0, p99_vertical = 0, p999_vertical = 0; // m/s
  double filter_seconds = 0, limit_seconds = 0, accumulate_seconds = 0; // accumulate includes the check
};
}
