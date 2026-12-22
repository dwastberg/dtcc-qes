// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <cstddef>
#include <stdexcept>
#include <string>
namespace dtcc_qes {
enum class CanyonModel { Legacy, HorizontalReferenceV1, JoinedV1 };
inline const char* canyon_model_name(CanyonModel model) {
  switch(model) {
    case CanyonModel::Legacy: return "legacy";
    case CanyonModel::HorizontalReferenceV1: return "horizontal_reference_v1";
    case CanyonModel::JoinedV1: return "joined_v1";
  }
  throw std::invalid_argument("Unknown research canyon model");
}
inline CanyonModel canyon_model_parse(const std::string& name) {
  if(name=="legacy") return CanyonModel::Legacy;
  if(name=="horizontal_reference_v1") return CanyonModel::HorizontalReferenceV1;
  if(name=="joined_v1") return CanyonModel::JoinedV1;
  throw std::invalid_argument("Unknown research canyon model: "+name);
}
// Increment added by canyon_vortex=closed_loop_v1 (CanyonCirculation.h), before projection.
struct CanyonCirculationStats {
  std::size_t loops = 0, limited = 0, cells = 0, horizontal_faces = 0, vertical_faces = 0, vertical_above_2 = 0;
  double max_divergence = 0, rms_divergence = 0; // s^-1, over the cells the loops touch
  double peak_horizontal = 0, rms_horizontal = 0, peak_vertical = 0, p99_vertical = 0, p999_vertical = 0; // m/s
  double filter_seconds = 0, limit_seconds = 0, accumulate_seconds = 0; // accumulate includes the check
};
inline constexpr const char* canyon_schema="qes-canyon-validation-v1";
inline constexpr const char* canyon_roof_protection_revision="physical-and-voxel-union-v1";
inline constexpr const char* canyon_join_spec_sha256="69ebbd560b8a562cabdde1451d8a456e3e3d96e503c3e32a97708a462d2fe689";
}
