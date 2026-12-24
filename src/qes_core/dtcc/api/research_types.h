// SPDX-License-Identifier: GPL-3.0-only
#pragma once
// Private staged capture for studies and tests. Never part of production qualification.
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace dtcc_qes {
struct ResearchOptions {
  bool diagnose_flux = false;
  // Zero-based physical cell indices (i,j,k), sampled without full snapshots.
  std::vector<std::array<int,3>> cells;
};
struct ResearchData {
  std::vector<std::string> stages;
  std::vector<float> stage_velocity;
  std::vector<std::int32_t> stage_flags;
  std::size_t sample_count = 0;
  int actual_threads = 1;
  std::vector<double> mass;
};
}
