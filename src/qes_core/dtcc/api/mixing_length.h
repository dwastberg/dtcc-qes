// SPDX-License-Identifier: GPL-3.0-only
#pragma once

#include <cstdint>
#include <vector>

namespace dtcc_qes {
// Share the exact float32 coefficient with QES-Turb before multiplication by
// the double geometry distance, then round the exported length to float32.
inline constexpr float mixing_length_von_karman = 0.4f;
inline constexpr const char *mixing_length_identity = "dtcc-qes-mixing-length-v1";

struct MixingLengthData {
  int nx = 0, ny = 0, nz = 0;
  std::vector<float> x, y, z, z_faces, values;
  std::vector<std::uint8_t> fluid;
  bool reused = false;
  double computation_seconds = 0;
};
}
