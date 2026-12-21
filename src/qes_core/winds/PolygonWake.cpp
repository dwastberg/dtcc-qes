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
 * @file PolygonWake.cpp
 * @brief :document this:
 */

#include "PolyBuilding.h"
#include <algorithm>

// These take care of the circular reference
#include "WINDSGeneralData.h"

namespace {
// lee_cavity=reflected_gated_v1 (OBLIQUE_CAVITY_PLAN.md rev 3, section 3): the declared weak-obliquity boundary
// of the plan's strata, and the tolerance that keeps a face on the boundary legacy. Not parameters.
constexpr double kLeeCavityGateDeg = 22.5;
constexpr double kLeeCavityGateTolDeg = 0.01;
constexpr double kLeeCavityGateRad = (kLeeCavityGateDeg + kLeeCavityGateTolDeg) * M_PI / 180.0;
}// namespace

/**
 *
 * This function applies wake behind the building parameterization to buildings defined as polygons.
 * The parameterization has two parts: near wake and far wake. This function reads in building features
 * like nodes, building height and base height and uses features of the building defined in the class
 * constructor ans setCellsFlag function. It defines cells in each wake area and applies the approperiate
 * parameterization to them.
 *
 * @param WGD :document this:
 * @param building_id :document this:
 */
void PolyBuilding::polygonWake(WINDSGeneralData *WGD, int building_id)
{
  WakePreamble wake;
  prepareWake(WGD, wake);
  if (WGD->parameterizations.wakeBlend > 0)
    applyBlendedWake(WGD, building_id, wake);
  else
    applyWake(WGD, building_id, wake);
}

namespace {
struct WakeLength {
  float L_over_H, W_over_H, H_over_L, Lr;
};

// Clamped aspect ratios and cavity length (Fackrell 1984; tall form when tall_flag is set).
WakeLength fackrellLength(float length_eff, float width_eff, float wake_height, int high_rise_flag, int &tall_flag)
{
  WakeLength w;
  w.L_over_H = length_eff / wake_height;// Length over height
  w.W_over_H = width_eff / wake_height;// Width over height
  w.H_over_L = wake_height / length_eff;

  if (w.H_over_L >= 2.0 && high_rise_flag == 1) {
    tall_flag = 1;
  }

  // Checking bounds of length over height and width over height
  if (w.L_over_H > 3.0) {
    w.L_over_H = 3.0;
  }
  if (w.L_over_H < 0.3) {
    w.L_over_H = 0.3;
  }
  if (w.W_over_H > 10.0) {
    w.W_over_H = 10.0;
  }

  // If the building is not tall enough
  if (tall_flag == 0) {
    // Calculating length of the downwind wake based on Fackrell (1984) formulation
    w.Lr = 1.8 * wake_height * w.W_over_H / (pow(w.L_over_H, 0.3) * (1 + 0.24 * w.W_over_H));
  } else {// New tall building parameterization
    w.Lr = 2.34 * wake_height * w.W_over_H / (pow(w.L_over_H, -1.37) * (-0.27 + 1.86 * w.W_over_H));
  }
  return w;
}
}// namespace

void PolyBuilding::wakeLength(WINDSGeneralData *WGD, float wake_height, int &tall_flag)
{
  const WakeLength w = fackrellLength(length_eff, width_eff, wake_height, WGD->parameterizations.highRiseFlag, tall_flag);
  L_over_H = w.L_over_H;
  W_over_H = w.W_over_H;
  H_over_L = w.H_over_L;
  Lr = w.Lr;
}

float PolyBuilding::normalWakeLength(WINDSGeneralData *WGD, float cos_n, float sin_n) const
{
  // The footprint in the frame of the normal, measured as prepareWake measures it in the wind frame.
  float x_min = 0, x_max = 0, y_min = 0, y_max = 0;
  for (size_t id = 0; id < polygonVertices.size() - 1; id++) {
    if (!isFace(id)) continue;
    const float vx = polygonVertices[id].x_poly - building_cent_x;
    const float vy = polygonVertices[id].y_poly - building_cent_y;
    const float x = vx * cos_n + vy * sin_n;
    const float y = -vx * sin_n + vy * cos_n;
    x_min = std::min(x_min, x);
    x_max = std::max(x_max, x);
    y_min = std::min(y_min, y);
    y_max = std::max(y_max, y);
  }
  int tall_flag = 0;
  return fackrellLength(polygon_area / (y_max - y_min), polygon_area / (x_max - x_min), height_eff,
                        WGD->parameterizations.highRiseFlag, tall_flag).Lr;
}

void PolyBuilding::prepareWake(WINDSGeneralData *WGD, WakePreamble &wake)
{
  auto [nx, ny, nz] = WGD->domain.getDomainCellNum();
  const float dx = WGD->domain.dx(), dy = WGD->domain.dy();
  float dxy = WGD->domain.dxy();

  std::vector<float> Lr_face, Lr_node;
  std::vector<int> perpendicular_flag;
  Lr_face.resize(polygonVertices.size(), -1.0);// Length of wake for each face
  Lr_node.resize(polygonVertices.size(), 0.0);// Length of wake for each node
  perpendicular_flag.resize(polygonVertices.size(), 0);
  upwind_rel_dir.resize(polygonVertices.size(), 0.0);// Upwind reletive direction for each face
  float yc, xc;
  float x_wall;

  float Lr_ave;// Average length of Lr
  float total_seg_length;// Length of each edge
  int index_previous, index_next;// Indices of previous and next nodes
  int stop_id = polygonVertices.size()-2;
  const float tol = 0.01 * M_PI / 180.0;
  float R_scale, R_cx, vd, hd, shell_height;
  int tall_flag = 0;
  float z_s(0.0);// Saddle point height
  float x_sep(0.0);// In-canyon separation-point location
  int k_s(0);// Index of the saddle point in vetical dir


  long icell_cent;
  u0_h = incident_u;
  v0_h = incident_v;

  // Wind direction of initial velocity at the height of building at the centroid
  upwind_dir = incident_dir;

  x1 = x2 = y1 = y2 = 0.0;
  xi.resize(polygonVertices.size(), 0.0);// Difference of x values of the centroid and each node
  yi.resize(polygonVertices.size(), 0.0);// Difference of y values of the centroid and each node
  polygon_area = 0.0;

  projectVertices();

  // Loop to calculate polygon area, projections of x and y values of each point wrt upwind wind
  for (size_t id = 0; id < polygonVertices.size() - 1; id++) {
    if (!isFace(id)) continue;
    polygon_area += 0.5 * (polygonVertices[id].x_poly * polygonVertices[id + 1].y_poly - polygonVertices[id].y_poly * polygonVertices[id + 1].x_poly);
    // Find maximum and minimum x and y values in rotated coordinates
    if (xi[id] < x1) {
      x1 = xi[id];// Minimum x
    }
    if (xi[id] > x2) {
      x2 = xi[id];// Maximum x
    }
    if (yi[id] < y1) {
      y1 = yi[id];// Minimum y
    }
    if (yi[id] > y2) {
      y2 = yi[id];// Maximum y
    }
  }

  polygon_area = abs(polygon_area);
  width_eff = polygon_area / (x2 - x1);// Effective width of the building
  length_eff = polygon_area / (y2 - y1);// Effective length of the building
  float wake_height = height_eff;// effective top of the wake

  // Loop through points to find the height added to the effective height because of rooftop parameterization
  for (size_t id = 0; id < polygonVertices.size() - 1; id++) {
    if (!isFace(id)) continue;
    // Calculate upwind reletive direction for each face
    upwind_rel_dir[id] = atan2(yi[id + 1] - yi[id], xi[id + 1] - xi[id]) + 0.5 * M_PI;
    if (upwind_rel_dir[id] > M_PI + 0.0001) {
      upwind_rel_dir[id] -= 2 * M_PI;
    }
    if (abs(upwind_rel_dir[id]) < tol) {
      perpendicular_flag[id] = 1;
    }
  }

  wakeLength(WGD, wake_height, tall_flag);


  // if rectangular building and rooftop vortex, recalculate the top of the wake
  if (rectangular_flag && WGD->parameterizations.rooftopFlag == 2) {
    int id_valid = -1;
    int bldg_upwind = 0;

    // Rooftop applies if upcoming wind angle is in -/+30 degrees of perpendicular direction of the face
    const float tolRT = 30.0 * M_PI / 180.0;

    // search for valid face (can only have one here)
    for (size_t id = 0; id < polygonVertices.size() - 1; id++) {
    if (!isFace(id)) continue;
      if (abs(upwind_rel_dir[id]) >= M_PI - tolRT) {
        id_valid = id;
      }
    }

    // if valid face found
    if (id_valid >= 0) {
      const float cos_u = std::cos(upwind_dir);
      const float sin_u = std::sin(upwind_dir);
      const float dxi_dyi = (perpendicular_flag[id_valid] == 0)
                              ? ((xi[id_valid + 1] - xi[id_valid]) / (yi[id_valid + 1] - yi[id_valid]))
                              : 0.0f;

      // search for building upstream
      for (auto y_id = 0; y_id <= 2 * ceil(abs(yi[id_valid] - yi[id_valid + 1]) / dxy); y_id++) {
        yc = MIN_S(yi[id_valid], yi[id_valid + 1]) + 0.5 * y_id * dxy;

        // Checking to see whether the face is perpendicular to the wind direction
        if (perpendicular_flag[id_valid] == 1) {
          x_wall = xi[id_valid];
        } else {
          x_wall = dxi_dyi * (yc - yi[id_valid]) + xi[id_valid];
        }

        for (auto x_id = ceil(Lr / dxy) + 1; x_id >= 1; x_id--) {
          xc = -x_id * dxy;
          int i = ceil(((xc + x_wall) * cos_u - yc * sin_u + building_cent_x)) / dx - 1;
          int j = ceil(((xc + x_wall) * sin_u + yc * cos_u + building_cent_y)) / dy - 1;
          if (i < nx - 2 && i > 0 && j < ny - 2 && j > 0) {
            icell_cent = WGD->domain.cell(i, j, k_end - 1);
            if (WGD->icellflag[icell_cent] == 0) {
              // found building
              bldg_upwind++;
              break;
            }
          }
        }
      }

      // set rooftop_flag based on presence of building upstream
      if (bldg_upwind >= ceil(abs(yi[id_valid] - yi[id_valid + 1]) / dxy)) {
        rooftop_flag = 0;
      } else {
        rooftop_flag = 1;
      }

      if (rooftop_flag == 1) {
        // Smaller of the effective height (height_eff) and the effective cross-wind width (Weff)
        small_dimension = MIN_S(width_eff, height_eff);
        // Larger of the effective height (height_eff) and the effective cross-wind width (Weff)
        long_dimension = MAX_S(width_eff, height_eff);
        R_scale = pow(small_dimension, (2.0 / 3.0)) * pow(long_dimension, (1.0 / 3.0));// Scaling length
        R_cx = 0.9 * R_scale;// Normalized cavity length
        vd = 0.5 * 0.22 * R_scale;// Cavity height
        // Smaller of the effective length (length_eff) and the effective cross-wind width (Weff)
        hd = MIN_S(width_eff, length_eff);
        if (hd < R_cx) {
          const double rt = (0.5 * R_cx - hd) / (0.5 * R_cx);
          shell_height = vd * sqrt(1.0 - rt * rt);// Additional height because of the rooftop
          if (shell_height > 0.0) {
            wake_height += shell_height;
          }
        }

        // recaluclate based one new height
        wakeLength(WGD, wake_height, tall_flag);
      }
    }
  }

  if (tall_flag == 1) {
    // Caluculate the saddle point height and the in-canyon separation-point Location
    z_s = (-1.47 * L_over_H - 0.69 * W_over_H + 1.25) * wake_height;
    x_sep = 4.34 * wake_height * W_over_H / (pow(L_over_H, -0.16) * (2.99 - 0.81 * W_over_H));
    wake_height = (1.4077 * L_over_H - 1.5705 * W_over_H + 0.9297) * wake_height;
    for (auto k = k_start; k <= nz - 2; k++) {
      k_s = k;
      if (z_s <= WGD->domain.z[k]) {
        break;
      }
    }
  }

  for (size_t id = 0; id < polygonVertices.size() - 1; id++) {
    if (!isFace(id)) continue;
    // Finding faces that are eligible for applying the far-wake parameterizations
    // angle between two points should be in -180 to 0 degree
    if (abs(upwind_rel_dir[id]) < 0.5 * M_PI) {
      // Calculate length of the far wake zone for each face
      Lr_face[id] = Lr * cos(upwind_rel_dir[id]);
    }
  }

  Lr_ave = total_seg_length = 0.0;
  // This loop interpolates the value of Lr for eligible faces to nodes of those faces
  for (size_t id = 0; id < polygonVertices.size() - 1; id++) {
    if (!isFace(id)) continue;
    // If the face is eligible for parameterization
    if (Lr_face[id] > 0.0) {
      index_previous = previousFace(id);// Index of previous face
      index_next = nextFace(id);// Index of next face
      if (Lr_face[index_previous] < 0.0 && Lr_face[index_next] < 0.0) {
        Lr_node[id] = Lr_face[id];
        Lr_node[id + 1] = Lr_face[id];
      } else if (Lr_face[index_previous] < 0.0) {
        Lr_node[id] = Lr_face[id];
        Lr_node[id + 1] = ((yi[index_next] - yi[index_next + 1]) * Lr_face[index_next] + (yi[id] - yi[index_next]) * Lr_face[id])
                          / (yi[id] - yi[index_next + 1]);
      } else if (Lr_face[index_next] < 0.0) {
        Lr_node[id] = ((yi[id] - yi[index_next]) * Lr_face[id] + (yi[index_previous] - yi[id]) * Lr_face[index_previous])
                      / (yi[index_previous] - yi[index_next]);
        Lr_node[id + 1] = Lr_face[id];
      } else {
        Lr_node[id] = ((yi[id] - yi[index_next]) * Lr_face[id] + (yi[index_previous] - yi[id]) * Lr_face[index_previous])
                      / (yi[index_previous] - yi[index_next]);
        Lr_node[id + 1] = ((yi[index_next] - yi[index_next + 1]) * Lr_face[index_next] + (yi[id] - yi[index_next]) * Lr_face[id])
                          / (yi[id] - yi[index_next + 1]);
      }
      if (WGD->parameterizations.exposedFaces || WGD->parameterizations.canonicalFaces || ringOffsets.size()>2) {
        if (!std::isfinite(Lr_node[id])) Lr_node[id]=Lr_face[id];
        if (!std::isfinite(Lr_node[id+1])) Lr_node[id+1]=Lr_face[id];
      }
      if (id < ringOffsets[1]-1) {
        Lr_ave += Lr_face[id] * (yi[id] - yi[index_next]);
        total_seg_length += (yi[id] - yi[index_next]);
      }
    }

    if (!WGD->parameterizations.exposedFaces && !WGD->parameterizations.canonicalFaces && ringOffsets.size()==2
        && (polygonVertices[id + 1].x_poly > polygonVertices[0].x_poly - 0.1) && (polygonVertices[id + 1].x_poly < polygonVertices[0].x_poly + 0.1)
        && (polygonVertices[id + 1].y_poly > polygonVertices[0].y_poly - 0.1) && (polygonVertices[id + 1].y_poly < polygonVertices[0].y_poly + 0.1)) {
      stop_id = id;
      break;
    }
  }

  Lr = total_seg_length!=0 ? Lr_ave / total_seg_length : 0;
  if (!std::isfinite(Lr)) Lr=0;

  wake.Lr_node = std::move(Lr_node);
  wake.perpendicular_flag = std::move(perpendicular_flag);
  wake.wake_height = wake_height;
  wake.tall_flag = tall_flag;
  wake.z_s = z_s;
  wake.x_sep = x_sep;
  wake.k_s = k_s;
  wake.stop_id = stop_id;
}

SpreadingWakeFootprint PolyBuilding::spreadingWakeFootprint() const
{
  SpreadingWakeFootprint footprint;
  footprint.xi = &xi;
  footprint.yi = &yi;
  footprint.face.resize(polygonVertices.size(), 0);
  for (std::size_t id = 0; id + 1 < polygonVertices.size(); id++) footprint.face[id] = isFace(id);
  footprint.x1 = x1; footprint.x2 = x2; footprint.y1 = y1; footprint.y2 = y2;
  footprint.area = polygon_area;
  footprint.width = width_eff;
  footprint.height = H;
  footprint.base = base_height;
  footprint.top = height_eff;
  footprint.direction = upwind_dir;
  footprint.centre_x = building_cent_x;
  footprint.centre_y = building_cent_y;
  return footprint;
}

void PolyBuilding::applyWake(WINDSGeneralData *WGD, int building_id, const WakePreamble &wake, bool spreading)
{
  const int nx = WGD->domain.nx(), ny = WGD->domain.ny(), nz = WGD->domain.nz();
  const float dx = WGD->domain.dx(), dy = WGD->domain.dy();
  const float dxy = WGD->domain.dxy();
  const float inv_dxy = 1.0f / dxy;

  const std::vector<float> &Lr_node = wake.Lr_node;
  const std::vector<int> &perpendicular_flag = wake.perpendicular_flag;
  const float wake_height = wake.wake_height;// effective top of the wake
  const int tall_flag = wake.tall_flag;
  const float z_s = wake.z_s;// Saddle point height
  const float x_sep = wake.x_sep;// In-canyon separation-point location
  const int k_s = wake.k_s;// Index of the saddle point in vetical dir
  const int stop_id = wake.stop_id;

  const float farwake_factor = 3.0f;
  const float epsilon = 10e-10f;
  const float cos_u = std::cos(upwind_dir);
  const float sin_u = std::sin(upwind_dir);
  const bool exposed_faces = WGD->parameterizations.exposedFaces;
  const float wake_factor = WGD->wake_factor;
  const float cavity_factor = WGD->cavity_factor;
  const int *icell_init = WGD->icellflag_initial.data();
  const int *ibldg_flag = WGD->ibuilding_flag.data();

  int kk(1);
  int k_bottom(0), k_top(0);

  for (auto k = 1; k <= k_start; k++) {
    k_bottom = k;
    if (base_height <= WGD->domain.z[k]) {
      break;
    }
  }

  for (auto k = k_start; k < nz - 2; k++) {
    k_top = k;
    if (wake_height < WGD->domain.z[k + 1]) {
      break;
    }
  }

  for (auto k = k_start; k < k_end; k++) {
    kk = k;
    if (0.75 * H + base_height <= WGD->domain.z[k]) {
      break;
    }
  }

  if (k_top < k_bottom || wake_height <= epsilon) {
    return;
  }

#ifdef _OPENMP
#pragma omp parallel if (k_top > k_bottom)
#endif
  {
    std::vector<double> u0_modified, v0_modified;
    std::vector<long> u0_mod_id, v0_mod_id;

#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
    for (int k = k_top; k >= k_bottom; k--) {
      const float z_build = WGD->domain.z[k] - base_height;
      if (!(z_build < wake_height)) {
        continue;
      }

      u0_mod_id.clear();
      v0_mod_id.clear();
      u0_modified.clear();
      v0_modified.clear();

      // Precompute vertical terms for this k-plane
      double z_term_std = 0.0;
      double z_term_tall_hi = 0.0;
      double z_term_tall_lo = 0.0;
      double z_sqrt_tall_lo = 0.0;
      if (tall_flag == 0) {
        const double zr = static_cast<double>(z_build) / wake_height;
        z_term_std = 1.0 - zr * zr;
      } else {
        const double zr_hi = static_cast<double>(z_build - z_s) / (wake_height - z_s);
        z_term_tall_hi = 1.0 - zr_hi * zr_hi;
        const double zr_lo = static_cast<double>(z_build - z_s) / z_s;
        z_term_tall_lo = 1.0 - zr_lo * zr_lo;
        z_sqrt_tall_lo = std::sqrt(z_term_tall_lo);
      }
      const double z_w_factor = (tall_flag == 1) ? (std::abs(z_build - z_s) / wake_height) : 0.0;

      for (int id = 0; id <= stop_id; id++) {
        if (!isFace(id)) continue;
        if (!(std::abs(upwind_rel_dir[id]) < 0.5 * M_PI)) continue;

        const bool id_always_exposed = !exposed_faces || edgeAlwaysExposed(id, k, nz);
        const bool is_perp = (perpendicular_flag[id] > 0);
        const float dyi = yi[id + 1] - yi[id];
        const float inv_dyi = (dyi != 0.0f) ? (1.0f / dyi) : 0.0f;
        const float dxi_dyi = is_perp ? 0.0f : ((xi[id + 1] - xi[id]) * inv_dyi);
        const float dLr_dyi = (Lr_node[id + 1] - Lr_node[id]) * inv_dyi;
        const float xi_id = xi[id];
        const float yi_id = yi[id];
        const float yi_next = yi[id + 1];
        const float Lr_id = Lr_node[id];
        // lee_cavity=reflected_v1 (OBLIQUE_CAVITY_PLAN.md): the cavity carries the incident wind reflected in
        // this face, U - 2 (U.n) n = -(U.n) n + (U.t) t, instead of -U. With alpha the world angle of the face's
        // outward normal, the reflection is [[-cos 2a, -sin 2a], [-sin 2a, cos 2a]] U. Same speed as -U, and
        // equal to it for a face normal to the wind. A face within the perpendicular tolerance (0.01 degrees,
        // prepareWake) keeps the legacy expression, so a rounding-size tangent is not turned.
        // lee_cavity=reflected_gated_v1 (plan rev 3) reflects only faces turned more than 22.5 degrees from the
        // wind, |upwind_rel_dir|, plus 0.01 degrees so that a face on the boundary (a grid-aligned face under the
        // 16 directions) keeps the legacy expression whatever the rounding.
        const int lee_cavity = WGD->parameterizations.leeCavity;
        const bool reflect = (lee_cavity == 1 && !is_perp)
                             || (lee_cavity == 2 && std::abs(static_cast<double>(upwind_rel_dir[id])) > kLeeCavityGateRad);
        const double alpha2 = 2.0 * (static_cast<double>(upwind_dir) + upwind_rel_dir[id]);
        const double cavity_u = reflect ? -std::cos(alpha2) * u0_h - std::sin(alpha2) * v0_h : 0.0;
        const double cavity_v = reflect ? -std::sin(alpha2) * u0_h + std::cos(alpha2) * v0_h : 0.0;

        const int y_id_max = 2 * static_cast<int>(std::ceil(std::abs(yi_id - yi_next) * inv_dxy));
        for (int y_id = 0; y_id <= y_id_max; y_id++) {
          const float yc = yi_id - 0.5f * y_id * dxy;
          const float Lr_local = Lr_id + (yc - yi_id) * dLr_dyi;
          const float x_wall = is_perp ? xi_id : (dxi_dyi * (yc - yi_id) + xi_id);
          const float y_norm = (yc >= 0.0f) ? y2 : y1;
          const float abs_y_norm = std::abs(y_norm);
          const bool y_norm_valid = (abs_y_norm > epsilon);
          const double inv_y_norm = y_norm_valid ? (1.0 / y_norm) : 0.0;

          if (!id_always_exposed) {
            const double seed_x = x_wall * cos_u - yc * sin_u + building_cent_x;
            const double seed_y = x_wall * sin_u + yc * cos_u + building_cent_y;
            if (!faceExposed(WGD, id, seed_x, seed_y, k)) continue;
          }

          float canyon_factor = 1.0f;
          int x_id_min = -1;
          const int x_canyon_max = static_cast<int>(std::ceil(Lr_local * inv_dxy));
          for (int x_id = 1; x_id <= x_canyon_max; x_id++) {
            const float xc = x_id * dxy;
            const float xw_xc = xc + x_wall;
            const int i = static_cast<int>((xw_xc * cos_u - yc * sin_u + building_cent_x) / dx);
            const int j = static_cast<int>((xw_xc * sin_u + yc * cos_u + building_cent_y) / dy);
            if (i >= nx - 2 || i <= 0 || j >= ny - 2 || j <= 0) {
              break;
            }
            const long icell_cent = WGD->domain.cell(i, j, kk);
            const int flag_kk = icell_init[icell_cent];
            if (exposed_faces) {
              const bool solid = (flag_kk == 0 || flag_kk == 2 || flag_kk == 7);
              if (x_id_min < 0 && containsXY((i + .5) * dx, (j + .5) * dy)) continue;
              if (solid) {
                if (x_id_min > 0) canyon_factor = xc / Lr;
                break;
              }
            }
            if (flag_kk != 0 && flag_kk != 2 && x_id_min < 0) {
              x_id_min = x_id;
            }
            if ((flag_kk == 0 || flag_kk == 2) && x_id_min > 0) {
              canyon_factor = xc / Lr;
              break;
            }
          }

          x_id_min = -1;
          const int x_wake_max = 2 * static_cast<int>(std::ceil(farwake_factor * Lr_local * inv_dxy));
          for (int x_id = 1; x_id <= x_wake_max; x_id++) {
            int u_wake_flag = 1;
            int v_wake_flag = 1;
            int w_wake_flag = 1;
            const float xc = 0.5f * x_id * dxy;
            const float xw_xc = xc + x_wall;
            const float gx_step = xw_xc * cos_u - yc * sin_u + building_cent_x;
            const float gy_step = xw_xc * sin_u + yc * cos_u + building_cent_y;
            const float gx_div = gx_step / dx;
            const float gy_div = gy_step / dy;
            const int i = static_cast<int>(gx_div);
            const int j = static_cast<int>(gy_div);
            if (i >= nx - 2 || i <= 0 || j >= ny - 2 || j <= 0) {
              break;
            }
            const long icell_cent_k = WGD->domain.cell(i, j, k);
            const int flag_k = icell_init[icell_cent_k];
            const bool solid_k = (flag_k == 0 || flag_k == 2);
            if (exposed_faces) {
              if (x_id_min < 0 && containsXY((i + .5) * dx, (j + .5) * dy)) continue;
              if (solid_k) {
                const int upper_flag = icell_init[WGD->domain.cell(i, j, kk)];
                if (x_id_min < 0 || canyon_factor < 1.0f || upper_flag == 0 || upper_flag == 2) break;
              }
            }
            if (!solid_k && x_id_min < 0) {
              x_id_min = x_id;
            }
            if (solid_k) {
              if (x_id_min >= 0) {
                if (ibldg_flag[icell_cent_k] == building_id) {
                  x_id_min = -1;
                } else if (canyon_factor < 1.0f) {
                  break;
                } else {
                  const int upper_flag = icell_init[WGD->domain.cell(i, j, kk)];
                  if (upper_flag == 0 || upper_flag == 2) {
                    break;
                  }
                }
              }
            }

            if (!solid_k) {
              // u component
              const int i_u = static_cast<int>(std::round(gx_div));
              const int j_u = j;
              if (i_u < nx - 1 && i_u > 0 && j_u < ny - 1 && j_u > 0) {
                const float xp = i_u * dx - building_cent_x;
                const float yp = (j_u + 0.5f) * dy - building_cent_y;
                float xu = xp * cos_u + yp * sin_u;
                const float yu = -xp * sin_u + yp * cos_u;
                const float Lr_local_u = Lr_id + (yu - yi_id) * dLr_dyi;
                const float x_wall_u = is_perp ? xi_id : (dxi_dyi * (yu - yi_id) + xi_id);
                xu -= x_wall_u;

                float dn_u = 0.0f;
                if (y_norm_valid && std::abs(yu) < abs_y_norm) {
                  const double yr = yu * inv_y_norm;
                  const double y_term = 1.0 - yr * yr;
                  if (tall_flag == 0) {
                    const double cLr = canyon_factor * Lr_local_u;
                    dn_u = static_cast<float>(std::sqrt(y_term * z_term_std * (cLr * cLr)));
                  } else if (z_build > z_s) {
                    const double cLr = canyon_factor * Lr_local_u;
                    dn_u = static_cast<float>(std::sqrt(y_term * z_term_tall_hi * (cLr * cLr)));
                  } else {
                    dn_u = static_cast<float>(std::sqrt(y_term) * ((z_sqrt_tall_lo * (canyon_factor * (Lr_local_u - x_sep))) + x_sep));
                  }
                }

                if (xu > farwake_factor * dn_u) {
                  u_wake_flag = 0;
                } else if (!id_always_exposed && !faceExposed(WGD, id, i_u * dx, (j_u + .5) * dy, k)) {
                  u_wake_flag = 0;
                }
                if (dn_u > 0.0f && u_wake_flag == 1 && yu <= yi_id && yu >= yi_next) {
                  const long icell_cent = WGD->domain.cell(i_u, j_u, k);
                  const int f_u = icell_init[icell_cent];
                  if (f_u != 0 && f_u != 2) {
                    const long icell_face = WGD->domain.face(i_u, j_u, k);
                    if (xu > dn_u) {
                      const double r = static_cast<double>(dn_u) / (xu + wake_factor * dn_u);
                      const float farwake_vel = static_cast<float>(WGD->u0[icell_face] * (1.0 - r * std::sqrt(r)));
                      if (canyon_factor == 1.0f && !spreading) {
                        u0_modified.push_back(farwake_vel);
                        u0_mod_id.push_back(icell_face);
                        WGD->w0[icell_face] = 0.0f;
                      }
                    } else {
                      if (spreading) WGD->wakeCavity[icell_face] |= 1;
                      const double t_cav = 1.0 - xu / (cavity_factor * dn_u);
                      // Legacy expression kept literally (bitwise identical); the tall-form w reads it in both settings.
                      const float legacy_u = static_cast<float>(-u0_h * MIN_S(t_cav * t_cav, 1.0)
                                            * MIN_S(std::sqrt(1.0 - std::abs(yu * inv_y_norm)), 1.0));
                      WGD->u0[icell_face] = reflect ? static_cast<float>(cavity_u * MIN_S(t_cav * t_cav, 1.0)
                                            * MIN_S(std::sqrt(1.0 - std::abs(yu * inv_y_norm)), 1.0)) : legacy_u;
                      if (tall_flag == 1 && xu <= (dn_u * 0.5f) && z_build >= z_s) {
                        WGD->w0[icell_face] = static_cast<float>(-z_w_factor * legacy_u);
                      } else if (tall_flag == 1 && xu > (dn_u * 0.5f) && z_build >= z_s) {
                        WGD->w0[icell_face] = static_cast<float>(z_w_factor * legacy_u);
                      } else if (tall_flag == 1 && z_build < z_s) {
                        WGD->w0[icell_face] = static_cast<float>(-2.0 * z_w_factor * legacy_u);
                      } else {
                        WGD->w0[icell_face] = 0.0f;
                      }
                    }
                  }
                }
              }

              // v component
              const int i_v = i;
              const int j_v = static_cast<int>(std::round(gy_div));
              if (i_v < nx - 1 && i_v > 0 && j_v < ny - 1 && j_v > 0) {
                const float xp = (i_v + 0.5f) * dx - building_cent_x;
                const float yp = j_v * dy - building_cent_y;
                float xv = xp * cos_u + yp * sin_u;
                const float yv = -xp * sin_u + yp * cos_u;
                const float Lr_local_v = Lr_id + (yv - yi_id) * dLr_dyi;
                const float x_wall_v = is_perp ? xi_id : (dxi_dyi * (yv - yi_id) + xi_id);
                xv -= x_wall_v;

                float dn_v = 0.0f;
                if (y_norm_valid && std::abs(yv) < abs_y_norm) {
                  const double yr = yv * inv_y_norm;
                  const double y_term = 1.0 - yr * yr;
                  if (tall_flag == 0) {
                    const double cLr = canyon_factor * Lr_local_v;
                    dn_v = static_cast<float>(std::sqrt(y_term * z_term_std * (cLr * cLr)));
                  } else if (z_build >= z_s) {
                    const double cLr = canyon_factor * Lr_local_v;
                    dn_v = static_cast<float>(std::sqrt(y_term * z_term_tall_hi * (cLr * cLr)));
                  } else {
                    dn_v = static_cast<float>(std::sqrt(y_term) * ((z_sqrt_tall_lo * (canyon_factor * (Lr_local_v - x_sep))) + x_sep));
                  }
                }

                if (xv > farwake_factor * dn_v) {
                  v_wake_flag = 0;
                } else if (!id_always_exposed && !faceExposed(WGD, id, (i_v + .5) * dx, j_v * dy, k)) {
                  v_wake_flag = 0;
                }
                if (dn_v > 0.0f && v_wake_flag == 1 && yv <= yi_id && yv >= yi_next) {
                  const long icell_cent = WGD->domain.cell(i_v, j_v, k);
                  const int f_v = icell_init[icell_cent];
                  if (f_v != 0 && f_v != 2) {
                    const long icell_face = WGD->domain.face(i_v, j_v, k);
                    if (xv > dn_v) {
                      const double r = static_cast<double>(dn_v) / (xv + wake_factor * dn_v);
                      const float farwake_vel = static_cast<float>(WGD->v0[icell_face] * (1.0 - r * std::sqrt(r)));
                      if (canyon_factor == 1.0f && !spreading) {
                        v0_modified.push_back(farwake_vel);
                        v0_mod_id.push_back(icell_face);
                        WGD->w0[icell_face] = 0.0f;
                      }
                    } else {
                      if (spreading) WGD->wakeCavity[icell_face] |= 2;
                      const double t_cav = 1.0 - xv / (cavity_factor * dn_v);
                      const float legacy_v = static_cast<float>(-v0_h * MIN_S(t_cav * t_cav, 1.0)
                                            * MIN_S(std::sqrt(1.0 - std::abs(yv * inv_y_norm)), 1.0));
                      WGD->v0[icell_face] = reflect ? static_cast<float>(cavity_v * MIN_S(t_cav * t_cav, 1.0)
                                            * MIN_S(std::sqrt(1.0 - std::abs(yv * inv_y_norm)), 1.0)) : legacy_v;
                      if (tall_flag == 1 && xv <= (dn_v * 0.5f) && z_build >= z_s) {
                        WGD->w0[icell_face] = MAX_S(static_cast<float>(-z_w_factor * legacy_v), WGD->w0[icell_face]);
                      } else if (tall_flag == 1 && xv > (dn_v * 0.5f) && z_build >= z_s) {
                        WGD->w0[icell_face] = MIN_S(static_cast<float>(z_w_factor * legacy_v), WGD->w0[icell_face]);
                      } else if (tall_flag == 1 && z_build < z_s) {
                        WGD->w0[icell_face] = MAX_S(static_cast<float>(-2.0 * z_w_factor * legacy_v), WGD->w0[icell_face]);
                      } else {
                        WGD->w0[icell_face] = 0.0f;
                      }
                    }
                  }
                }
              }

              // w component / icellflag
              const int i_w = static_cast<int>(std::ceil(gx_div)) - 1;
              const int j_w = static_cast<int>(std::ceil(gy_div)) - 1;
              if (i_w < nx - 2 && i_w > 0 && j_w < ny - 2 && j_w > 0) {
                const float xp = (i_w + 0.5f) * dx - building_cent_x;
                const float yp = (j_w + 0.5f) * dy - building_cent_y;
                float xw = xp * cos_u + yp * sin_u;
                const float yw = -xp * sin_u + yp * cos_u;
                const float Lr_local_w = Lr_id + (yw - yi_id) * dLr_dyi;
                const float x_wall_w = is_perp ? xi_id : (dxi_dyi * (yw - yi_id) + xi_id);
                xw -= x_wall_w;

                float dn_w = 0.0f;
                if (y_norm_valid && std::abs(yw) < abs_y_norm) {
                  const double yr = yw * inv_y_norm;
                  const double y_term = 1.0 - yr * yr;
                  if (tall_flag == 0) {
                    const double cLr = canyon_factor * Lr_local_w;
                    dn_w = static_cast<float>(std::sqrt(y_term * z_term_std * (cLr * cLr)));
                  } else if (k >= k_s) {
                    const double cLr = canyon_factor * Lr_local_w;
                    dn_w = static_cast<float>(std::sqrt(y_term * z_term_tall_hi * (cLr * cLr)));
                  } else {
                    const double cLr = canyon_factor * (Lr_local_w - x_sep);
                    dn_w = static_cast<float>(std::sqrt(y_term * z_term_tall_lo * (cLr * cLr)) + x_sep);
                  }
                }

                if (xw > farwake_factor * dn_w) {
                  w_wake_flag = 0;
                } else if (!id_always_exposed && !faceExposed(WGD, id, (i_w + .5) * dx, (j_w + .5) * dy, k)) {
                  w_wake_flag = 0;
                }
                if (dn_w > 0.0f && w_wake_flag == 1 && yw <= yi_id && yw >= yi_next) {
                  const long icell_cent = WGD->domain.cell(i_w, j_w, k);
                  const int f_w = icell_init[icell_cent];
                  if (f_w != 0 && f_w != 2) {
                    if (xw > dn_w) {
                      if (canyon_factor == 1.0f && !spreading) {
                        WGD->icellflag[icell_cent] = 5;
                      }
                    } else {
                      WGD->icellflag[icell_cent] = 4;
                    }
                  }
                }
                if (u_wake_flag == 0 && v_wake_flag == 0 && w_wake_flag == 0) {
                  break;
                }
              }
            }
          }
        }
      }

      for (size_t idx = 0; idx < u0_mod_id.size(); idx++) {
        WGD->u0[u0_mod_id[idx]] = static_cast<float>(u0_modified[idx]);
      }
      for (size_t idx = 0; idx < v0_mod_id.size(); idx++) {
        WGD->v0[v0_mod_id[idx]] = static_cast<float>(v0_modified[idx]);
      }
    }
  }
}
