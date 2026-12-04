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

/** Sidewall.cpp */

#include "PolyBuilding.h"
#include "AngleFade.h"
#include <cstdint>

// These take care of the circular reference
#include "WINDSGeneralData.h"

namespace {
// Small reusable open-addressed hash table mapping face index -> pre-sidewall value.
// Only allocated and touched when angleFade > 0.
struct FlatFaceMap
{
  std::vector<long> keys;
  std::vector<float> vals;
  std::size_t count = 0;

  void clear()
  {
    if (!keys.empty()) {
      std::fill(keys.begin(), keys.end(), -1L);
    }
    count = 0;
  }

  void rehash(std::size_t new_cap)
  {
    std::vector<long> new_keys(new_cap, -1L);
    std::vector<float> new_vals(new_cap, 0.0f);
    const std::size_t mask = new_cap - 1;
    for (std::size_t i = 0; i < keys.size(); ++i) {
      if (keys[i] >= 0) {
        std::size_t idx = hash(keys[i]) & mask;
        while (new_keys[idx] >= 0) idx = (idx + 1) & mask;
        new_keys[idx] = keys[i];
        new_vals[idx] = vals[i];
      }
    }
    keys.swap(new_keys);
    vals.swap(new_vals);
  }

  float getOrInsert(long key, float current_val)
  {
    if (keys.empty()) {
      keys.assign(256, -1L);
      vals.assign(256, 0.0f);
    } else if ((count + 1) * 5 >= keys.size() * 3) {
      rehash(keys.size() * 2);
    }
    const std::size_t mask = keys.size() - 1;
    std::size_t idx = hash(key) & mask;
    while (keys[idx] >= 0) {
      if (keys[idx] == key) return vals[idx];
      idx = (idx + 1) & mask;
    }
    keys[idx] = key;
    vals[idx] = current_val;
    ++count;
    return current_val;
  }

  static std::size_t hash(long k) noexcept
  {
    std::uint64_t x = static_cast<std::uint64_t>(k);
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return static_cast<std::size_t>(x);
  }
};
} // namespace


/**
 *
 * This function applies the sidewall parameterization to the qualified space on the side of buildings defined as polygons.
 * This function reads in building features like nodes, building height and base height and uses
 * features of the building defined in the class constructor and setPolyBuilding and setCellsFlag functions. It defines
 * cells qualified on the side of buildings and applies the approperiate parameterization to them.
 * More information: "Comprehensive Evaluation of Fast-Response, Reynolds-Averaged Navier–Stokes, and Large-Eddy Simulation
 * Methods Against High-Spatial-Resolution Wind-Tunnel Data in Step-Down Street Canyons, A. N. Hayati et al. (2017)"
 *
 * @param WGD :document this:
 */
void PolyBuilding::sideWall(WINDSGeneralData *WGD)
{
  const int nx = WGD->domain.nx(), ny = WGD->domain.ny(), nz = WGD->domain.nz();
  const float dx = WGD->domain.dx(), dy = WGD->domain.dy();
  const float dxy = WGD->domain.dxy();
  const float inv_dx = 1.0f / dx;
  const float inv_dy = 1.0f / dy;

  const float tol = 10 * M_PI / 180.0;// Sidewall is applied if outward normal of the face is in +/-10 degree perpendicular
                                      // to the local wind
  int side_wall_flag = 0;// If 1, indicates that there are faces that are nominally parallel with the wind
  std::vector<float> face_rel_dir; /**< Face relative angle to the perpendicular direction of the local wind */
  face_rel_dir.resize(polygonVertices.size(), 0.0);
  // Weights that fade with angle (Parameterizations.angle_fade); 1 or 0 at the +/-10 degree switch when it is off.
  auto parallelWeight = [&](size_t f) {
    const float a = abs(face_rel_dir[f]);
    return angleFadeWeight(WGD->parameterizations.angleFade, abs(a - float(0.5 * M_PI)), tol, a >= 0.5 * M_PI - tol && a <= 0.5 * M_PI + tol);
  };
  auto facingWeight = [&](size_t f) {
    const float a = abs(face_rel_dir[f]);
    return angleFadeWeight(WGD->parameterizations.angleFade, float(M_PI) - a, tol, a >= M_PI - tol);
  };

  u0_h = incident_u;
  v0_h = incident_v;

  // Wind direction of initial velocity at the height of building at the centroid
  useLaterReference();

  xi.resize(polygonVertices.size(), 0.0);// Difference of x values of the centroid and each node
  yi.resize(polygonVertices.size(), 0.0);// Difference of y values of the centroid and each node

  // Loop to calculate x and y values of each polygon point in rotated coordinates
  projectVertices();

  for (size_t id = 0; id < polygonVertices.size() - 1; id++) {
    if (!isFace(id)) continue;
    // Face relative angle to the perpendicular angle to the local wind
    face_rel_dir[id] = atan2(yi[id + 1] - yi[id], xi[id + 1] - xi[id]) + 0.5 * M_PI;
    if (face_rel_dir[id] > M_PI) {
      face_rel_dir[id] -= 2 * M_PI;
    }
    if (parallelWeight(id) > 0.0f) {
      side_wall_flag = 1;// Indicates that there are faces that are nominally parallel with the wind
    }
  }

  if (side_wall_flag != 1 || k_end <= k_start) {
    return;
  }

  // Smaller of the building height (H) and the effective cross-wind width (Weff)
  small_dimension = MIN_S(width_eff, H);
  // Larger of the building height (H) and the effective cross-wind width (Weff)
  long_dimension = MAX_S(width_eff, H);
  // Scaling length
  const float R_scale_side = pow(small_dimension, (2.0 / 3.0)) * pow(long_dimension, (1.0 / 3.0));
  const float R_cx_side = 0.9f * R_scale_side;// Normalized shell length
  const float half_Rcx = 0.5f * R_cx_side;
  const float inv_half_Rcx = 1.0f / half_Rcx;
  const float vd = 0.5f * 0.22f * R_scale_side;// Shell width
  const float inv_vd = 1.0f / vd;
  const float y_pref = vd / std::sqrt(half_Rcx);
  const float inv_half_dxy = 1.0f / (0.5f * dxy);
  const float inv_z0 = 1.0f / WGD->z0;
  const bool exposed_faces = WGD->parameterizations.exposedFaces;

  struct SideFace
  {
    size_t id;
    size_t neighbor_id;
    bool is_right;
    float fade_weight;
    bool released_both;
    float x_start;
    float y_start;
    float cos_fd;
    float sin_fd;
    int i_start_face;
    int j_start_face;
    int x_id_max;
  };

  std::vector<SideFace> faces;
  for (size_t id = 0; id < polygonVertices.size() - 1; id++) {
    if (!isFace(id)) continue;
    const float pw = parallelWeight(id);
    if (pw <= 0.0f) continue;

    float fade_weight = pw;
    const bool released_face = abs(face_rel_dir[id]) >= 0.5 * M_PI - tol && abs(face_rel_dir[id]) <= 0.5 * M_PI + tol;
    if (face_rel_dir[id] > 0.0f) {
      const size_t index_previous = previousFace(id);
      const float fw = facingWeight(index_previous);
      if (fw > 0.0f) {
        fade_weight *= fw;
        const bool released_neighbour = abs(face_rel_dir[index_previous]) >= M_PI - tol;
        const float xs = polygonVertices[id].x_poly;
        const float ys = polygonVertices[id].y_poly;
        const float xe = polygonVertices[id + 1].x_poly;
        const float ye = polygonVertices[id + 1].y_poly;
        const float flen = std::sqrt((xs - xe) * (xs - xe) + (ys - ye) * (ys - ye));
        const float fdir = std::atan2(ye - ys, xe - xs);
        faces.push_back({
          id, index_previous, false, fade_weight, released_face && released_neighbour,
          xs, ys, std::cos(fdir), std::sin(fdir),
          static_cast<int>(std::ceil(xs * inv_dx)) - 1,
          static_cast<int>(std::ceil(ys * inv_dy)) - 1,
          static_cast<int>(std::ceil(MAX_S(flen, R_cx_side) * inv_half_dxy))
        });
      }
    } else {
      const size_t index_next = nextFace(id);
      const float fw = facingWeight(index_next);
      if (fw > 0.0f) {
        fade_weight *= fw;
        const bool released_neighbour = abs(face_rel_dir[index_next]) >= M_PI - tol;
        const float xs = polygonVertices[id + 1].x_poly;
        const float ys = polygonVertices[id + 1].y_poly;
        const float xe = polygonVertices[id].x_poly;
        const float ye = polygonVertices[id].y_poly;
        const float flen = std::sqrt((xs - xe) * (xs - xe) + (ys - ye) * (ys - ye));
        const float fdir = std::atan2(ye - ys, xe - xs);
        faces.push_back({
          id, index_next, true, fade_weight, released_face && released_neighbour,
          xs, ys, std::cos(fdir), std::sin(fdir),
          static_cast<int>(std::ceil(xs * inv_dx)) - 1,
          static_cast<int>(std::ceil(ys * inv_dy)) - 1,
          static_cast<int>(std::ceil(MAX_S(flen, R_cx_side) * inv_half_dxy))
        });
      }
    }
  }

  if (faces.empty()) {
    return;
  }

  const bool use_fade = WGD->parameterizations.angleFade > 0.0f;

  // Each vertical layer k owns strictly disjoint faces (u0, v0) and cell flags (icellflag).
#pragma omp parallel if (k_end - k_start > 1)
  {
    FlatFaceMap base_u, base_v;
    auto faded = [](std::vector<float> &field, FlatFaceMap &base, long face, float value, float weight) {
      if (weight >= 1.0f) {
        field[face] = value;
        return;
      }
      const float before = base.getOrInsert(face, field[face]);
      field[face] = before + weight * (value - before);
    };

#pragma omp for schedule(dynamic)
    for (int k = k_end - 1; k >= k_start; k--) {
      if (use_fade) {
        base_u.clear();
        base_v.clear();
      }
      for (const SideFace &sf : faces) {
        if (exposed_faces) {
          if (!faceExposed(WGD, sf.id, sf.x_start, sf.y_start, k)
              || !faceExposed(WGD, sf.neighbor_id, sf.x_start, sf.y_start, k)) {
            continue;
          }
        }
        bool eligible = true;
        float u0_side = 0.0f, v0_side = 0.0f;
        const int j_lo = MAX_S(0, sf.j_start_face - 1);
        const int j_hi = MIN_S(ny - 2, sf.j_start_face + 1);
        const int i_lo = MAX_S(0, sf.i_start_face - 1);
        const int i_hi = MIN_S(nx - 2, sf.i_start_face + 1);
        for (int j = j_lo; j <= j_hi; j++) {
          for (int i = i_lo; i <= i_hi; i++) {
            const long icell_cent = WGD->domain.cell(i, j, k);
            const int flag = WGD->icellflag[icell_cent];
            if (flag == 0) {
              const long icell_face = WGD->domain.face(i, j, k);
              u0_side = WGD->u0[icell_face];
              v0_side = WGD->v0[icell_face];
            } else if (flag == 1 || flag == 3) {
            } else {
              if (!exposed_faces) eligible = false;
            }
          }
        }
        if (!eligible) continue;

        const bool id_exposed = edgeAlwaysExposed(sf.id, k, nz);
        const float y_sign = sf.is_right ? -0.5f * dxy : 0.5f * dxy;
        for (int x_id = 1; x_id <= sf.x_id_max; x_id++) {
          const float x_p = 0.5f * x_id * dxy;
          const float shell_outer = y_pref * std::sqrt(x_p);
          const int y_id_max = static_cast<int>(std::ceil(shell_outer * inv_half_dxy)) + 2;
          const float x_base = sf.x_start + x_p * sf.cos_fd;
          const float y_base = sf.y_start + x_p * sf.sin_fd;
          for (int y_id = 1; y_id <= y_id_max; y_id++) {
            const float y_p = y_sign * y_id;
            const float x = x_base - y_p * sf.sin_fd;
            const float y = y_base + y_p * sf.cos_fd;
            const int i = static_cast<int>(std::ceil(x * inv_dx)) - 1;
            const int j = static_cast<int>(std::ceil(y * inv_dy)) - 1;
            if (i <= 0 || j <= 0 || i >= nx - 2 || j >= ny - 2) continue;
            const long icell_cent = WGD->domain.cell(i, j, k);
            const int flag_c = WGD->icellflag[icell_cent];
            if (flag_c == 0 || flag_c == 2) continue;
            if (!id_exposed && !faceExposed(WGD, sf.id, (i + 0.5f) * dx, (j + 0.5f) * dy, k)) continue;

            const long icell_face = WGD->domain.face(i, j, k);
            const float x_u = i * dx;
            const float y_u = (j + 0.5f) * dy;
            const float xp_u = (x_u - sf.x_start) * sf.cos_fd + (y_u - sf.y_start) * sf.sin_fd;
            const float yp_u = -(x_u - sf.x_start) * sf.sin_fd + (y_u - sf.y_start) * sf.cos_fd;
            const float tu = (half_Rcx - xp_u) * inv_half_Rcx;
            const float swc_u = 1.0f - tu * tu;
            const float sw_u = (swc_u > 0.0f) ? (vd * std::sqrt(swc_u)) : 0.0f;
            const float bl_u = y_pref * std::sqrt(xp_u);
            const float abs_yp_u = std::abs(yp_u);
            if (abs_yp_u <= sw_u) {
              if (id_exposed || faceExposed(WGD, sf.id, x_u, y_u, k))
                faded(WGD->u0, base_u, icell_face, -u0_side * std::abs((sw_u - abs_yp_u) * inv_vd), sf.fade_weight);
            } else if (abs_yp_u <= bl_u) {
              if (id_exposed || faceExposed(WGD, sf.id, x_u, y_u, k))
                faded(WGD->u0, base_u, icell_face, u0_side * std::log((abs_yp_u + WGD->z0) * inv_z0) / std::log((bl_u + WGD->z0) * inv_z0), sf.fade_weight);
            }

            const float x_v = (i + 0.5f) * dx;
            const float y_v = j * dy;
            const float xp_v = (x_v - sf.x_start) * sf.cos_fd + (y_v - sf.y_start) * sf.sin_fd;
            const float yp_v = -(x_v - sf.x_start) * sf.sin_fd + (y_v - sf.y_start) * sf.cos_fd;
            const float tv = (half_Rcx - xp_v) * inv_half_Rcx;
            const float swc_v = 1.0f - tv * tv;
            const float sw_v = (swc_v > 0.0f) ? (vd * std::sqrt(swc_v)) : 0.0f;
            const float bl_v = y_pref * std::sqrt(xp_v);
            const float abs_yp_v = std::abs(yp_v);
            if (abs_yp_v <= sw_v) {
              if (id_exposed || faceExposed(WGD, sf.id, x_v, y_v, k))
                faded(WGD->v0, base_v, icell_face, -v0_side * std::abs((sw_v - abs_yp_v) * inv_vd), sf.fade_weight);
            } else if (abs_yp_v <= bl_v) {
              if (id_exposed || faceExposed(WGD, sf.id, x_v, y_v, k))
                faded(WGD->v0, base_v, icell_face, v0_side * std::log((abs_yp_v + WGD->z0) * inv_z0) / std::log((bl_v + WGD->z0) * inv_z0), sf.fade_weight);
            }

            const float xp_c = (x_v - sf.x_start) * sf.cos_fd + (y_u - sf.y_start) * sf.sin_fd;
            const float yp_c = -(x_v - sf.x_start) * sf.sin_fd + (y_u - sf.y_start) * sf.cos_fd;
            const float bl_c = y_pref * std::sqrt(xp_c);
            const float abs_yp_c = std::abs(yp_c);
            if (abs_yp_c <= sw_v || abs_yp_c <= bl_c) {
              if (sf.released_both) WGD->icellflag[icell_cent] = 9;
            }
          }
        }
      }
    }
  }
}
