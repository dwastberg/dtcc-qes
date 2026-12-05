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

/** @file UpwindCavity.cpp */

#include "PolyBuilding.h"
#include "AngleFade.h"
#include "CavityFrame.h"

// These take care of the circular reference
#include "WINDSGeneralData.h"


/**
 *
 * This function applies the upwind cavity in front of the building to buildings defined as polygons.
 * This function reads in building features like nodes, building height and base height and uses
 * features of the building defined in the class constructor and setCellsFlag function. It defines
 * cells in the upwind area and applies the approperiate parameterization to them.
 * More information: "Improvements to a fast-response urban wind model, M. Nelson et al. (2008)"
 *
 * @param WGD :document this:
 */
bool PolyBuilding::upwindCavityBounds(const WINDSGeneralData *WGD, int &i0, int &i1, int &j0, int &j1) const
{
  const float tol = 10.0 * M_PI / 180.0;
  auto [nx, ny, nz] = WGD->domain.getDomainCellNum();
  (void)nz;
  const float dx = WGD->domain.dx(), dy = WGD->domain.dy();
  const float cos_u = std::cos(incident_dir);
  const float sin_u = std::sin(incident_dir);

  bool any = false;
  int min_i = nx, max_i = -1, min_j = ny, max_j = -1;
  for (size_t id = 0; id + 1 < polygonVertices.size(); id++) {
    if (!isFace(id)) continue;
    const float dx_p = polygonVertices[id + 1].x_poly - polygonVertices[id].x_poly;
    const float dy_p = polygonVertices[id + 1].y_poly - polygonVertices[id].y_poly;
    const float xf1_id = -0.5f * dx_p * cos_u - 0.5f * dy_p * sin_u;
    const float yf1_id = 0.5f * dx_p * sin_u - 0.5f * dy_p * cos_u;
    const float xf2_id = 0.5f * dx_p * cos_u + 0.5f * dy_p * sin_u;
    const float yf2_id = -0.5f * dx_p * sin_u + 0.5f * dy_p * cos_u;

    float rel = std::atan2(yf2_id - yf1_id, xf2_id - xf1_id) + static_cast<float>(0.5 * M_PI);
    if (rel > M_PI + 0.0001) {
      rel -= static_cast<float>(2.0 * M_PI);
    }
    const float fade_weight = angleFadeWeight(WGD->parameterizations.angleFade, float(M_PI) - std::abs(rel), tol,
                                              std::abs(rel) > M_PI - tol);
    if (fade_weight <= 0.0f) continue;

    const float flen = std::sqrt((xf2_id - xf1_id) * (xf2_id - xf1_id) + (yf2_id - yf1_id) * (yf2_id - yf1_id));
    const float lf = std::abs(WGD->lengthf_coeff * flen * std::cos(rel) / (1.0f + 0.8f * flen / H));
    const int ui_start = static_cast<int>(MAX_S(std::round(MIN_S(polygonVertices[id].x_poly, polygonVertices[id + 1].x_poly) / dx)
                                                  - std::round(1.5 * lf / dx) - 1,
                                                1));
    const int ui_end = static_cast<int>(MIN_S(std::round(MAX_S(polygonVertices[id].x_poly, polygonVertices[id + 1].x_poly) / dx)
                                                + std::round(1.5 * lf / dx),
                                              nx - 2));
    const int uj_start = static_cast<int>(MAX_S(std::round(MIN_S(polygonVertices[id].y_poly, polygonVertices[id + 1].y_poly) / dy)
                                                  - std::round(1.5 * lf / dy) - 1,
                                                1));
    const int uj_end = static_cast<int>(MIN_S(std::round(MAX_S(polygonVertices[id].y_poly, polygonVertices[id + 1].y_poly) / dy)
                                                + std::round(1.5 * lf / dy),
                                              ny - 2));
    if (ui_start < ui_end && uj_start < uj_end) {
      any = true;
      if (ui_start < min_i) min_i = ui_start;
      if (ui_end - 1 > max_i) max_i = ui_end - 1;
      if (uj_start < min_j) min_j = uj_start;
      if (uj_end - 1 > max_j) max_j = uj_end - 1;
    }
  }
  if (!any) return false;
  i0 = min_i;
  i1 = max_i;
  j0 = min_j;
  j1 = max_j;
  return true;
}

void PolyBuilding::upwindCavity(WINDSGeneralData *WGD)
{
  float tol = 10.0 * M_PI / 180.0;// Upwind cavity is applied if the angle
                                  // is in 10 degree of the perpendicular direction

  auto [nx, ny, nz] = WGD->domain.getDomainCellNum();
  const float dx = WGD->domain.dx(), dy = WGD->domain.dy();
  float dxy = WGD->domain.dxy();

  float retarding_factor = 0.4;// In the outer region, velocities are reduced by 40% (Bagal et al. (2004))
  float height_factor = 0.6;// Height of both elipsoids (inner and outer) extends to 0.6H
  float length_factor = 0.4;
  int k_top(1);// Index of top of the upwind area
  float uh_rotation, vh_rotation;// Velocity components at the height of the building after rotation
  float vortex_height;// Height of the vortex
  float retarding_height;// Height of the obstacle causes retardation in flow
  float x_average, y_average;// Average x and y locations of face
  int upwind_i_start, upwind_i_end, upwind_j_start, upwind_j_end;// Start and end indices of upwind area
  float z_front;// Vertical location inside upwind area
  float x_u, y_u, x_v, y_v, x_w, y_w;// x and y locations of parameterized velocity components
  float x_intersect_u, x_ellipse_u, xrz_u;
  float x_intersect_v, x_ellipse_v, xrz_v;
  float x_intersect_w, x_ellipse_w;
  float rz_end;
  float u_rotation, v_rotation;// Velocity components in rotated coordinates
  long icell_face, icell_cent;
  std::vector<float> perpendicular_dir;// Perpendicular angle to each face
  std::vector<float> effective_gamma;// Effective angle of each face in rotated coordinates
  std::vector<float> face_length;// Length of each face
  std::vector<float> Lf_face;// Length of upwind cavity for each face

  upwind_rel_dir.resize(polygonVertices.size(), 0.0);// Upwind reletive direction for each face
  xf1.resize(polygonVertices.size(), 0.0);
  xf2.resize(polygonVertices.size(), 0.0);
  yf1.resize(polygonVertices.size(), 0.0);
  yf2.resize(polygonVertices.size(), 0.0);
  perpendicular_dir.resize(polygonVertices.size(), 0.0);
  effective_gamma.resize(polygonVertices.size(), 0.0);
  int counter = 0;

  u0_h = incident_u;
  v0_h = incident_v;
  // Wind direction of initial velocity at the height of building at the centroid
  upwind_dir = incident_dir;
  const float cos_u = std::cos(upwind_dir);
  const float sin_u = std::sin(upwind_dir);
  const float u0_h_mag = std::sqrt(u0_h * u0_h + v0_h * v0_h);
  const float x_upper_lim = 0.1f * dxy;

  for (auto id = 0u; id < polygonVertices.size() - 1; id++) {
    if (!isFace(id)) continue;
    const float dx_01 = polygonVertices[id].x_poly - polygonVertices[id + 1].x_poly;
    const float dy_01 = polygonVertices[id].y_poly - polygonVertices[id + 1].y_poly;
    xf1[id] = 0.5f * dx_01 * cos_u + 0.5f * dy_01 * sin_u;
    yf1[id] = -0.5f * dx_01 * sin_u + 0.5f * dy_01 * cos_u;
    xf2[id] = -xf1[id];
    yf2[id] = -yf1[id];

    // Calculate upwind reletive direction for each face
    upwind_rel_dir[id] = atan2(yf2[id] - yf1[id], xf2[id] - xf1[id]) + 0.5 * M_PI;
    if (upwind_rel_dir[id] > M_PI + 0.0001) {
      upwind_rel_dir[id] -= 2 * M_PI;
    }

    const bool released_face = abs(upwind_rel_dir[id]) > M_PI - tol;
    const float fade_weight = angleFadeWeight(WGD->parameterizations.angleFade, float(M_PI) - abs(upwind_rel_dir[id]), tol,
                                                        released_face);
    if (fade_weight > 0.0f) {
      perpendicular_dir[id] = atan2(polygonVertices[id + 1].y_poly - polygonVertices[id].y_poly,
                                    polygonVertices[id + 1].x_poly - polygonVertices[id].x_poly)
                              + 0.5 * M_PI;
      effective_gamma[id] = cavityFrame(perpendicular_dir[id]);
      const float cos_g = std::cos(effective_gamma[id]);
      const float sin_g = std::sin(effective_gamma[id]);
      const float cos_ng = std::cos(-effective_gamma[id]);
      const float sin_ng = std::sin(-effective_gamma[id]);
      uh_rotation = u0_h * cos_g + v0_h * sin_g;
      vh_rotation = -u0_h * sin_g + v0_h * cos_g;
      const float dxf = xf2[id] - xf1[id];
      const float dyf = yf2[id] - yf1[id];
      face_length.push_back(std::sqrt(dxf * dxf + dyf * dyf));
      Lf_face.push_back(abs(WGD->lengthf_coeff * face_length[counter] * cos(upwind_rel_dir[id]) / (1 + 0.8 * face_length[counter] / H)));

      // High-rise Modified Vortex Parameterization (HMVP) (Bagal et al. (2004))
      if (WGD->parameterizations.upwindCavityFlag == 3) {
        vortex_height = MIN_S(face_length[counter], H);
        retarding_height = H;
      } else {
        vortex_height = H;
        retarding_height = H;
      }

      // Defining index related to the height that upwind cavity is being applied
      for (size_t k = k_start; k < WGD->domain.z.size(); k++) {
        k_top = k + 1;
        if (height_factor * retarding_height + base_height <= WGD->domain.z[k]) {
          break;
        }
      }
      // Defining limits of the upwind cavity in x and y directions
      upwind_i_start = MAX_S(std::round(MIN_S(polygonVertices[id].x_poly, polygonVertices[id + 1].x_poly) / dx)
                               - std::round(1.5 * Lf_face[counter] / dx) - 1,
                             1);
      upwind_i_end = MIN_S(std::round(MAX_S(polygonVertices[id].x_poly, polygonVertices[id + 1].x_poly) / dx)
                             + std::round(1.5 * Lf_face[counter] / dx),
                           nx - 2);
      upwind_j_start = MAX_S(std::round(MIN_S(polygonVertices[id].y_poly, polygonVertices[id + 1].y_poly) / dy)
                               - std::round(1.5 * Lf_face[counter] / dy) - 1,
                             1);
      upwind_j_end = MIN_S(std::round(MAX_S(polygonVertices[id].y_poly, polygonVertices[id + 1].y_poly) / dy)
                             + std::round(1.5 * Lf_face[counter] / dy),
                           ny - 2);

      x_average = 0.5 * (polygonVertices[id].x_poly + polygonVertices[id + 1].x_poly);// x-location of middle of the face
      y_average = 0.5 * (polygonVertices[id].y_poly + polygonVertices[id + 1].y_poly);// y-location of middle of the face

      const float abs_yf2 = abs(yf2[id]);
      const float inv_abs_yf2 = (abs_yf2 > 0.0f) ? (1.0f / abs_yf2) : 0.0f;
      const float slope_xy = dxf / dyf;
      const float lf = Lf_face[counter];
      const float inv_hv = 1.0f / (height_factor * vortex_height);
      const float inv_hr = 1.0f / (height_factor * retarding_height);
      const float inv_lf_pi = static_cast<float>(M_PI) / (length_factor * lf);
      const bool perp_in_band = (abs(perpendicular_dir[id]) >= 0.25 * M_PI && abs(perpendicular_dir[id]) <= 0.75 * M_PI);
      const int ucf = WGD->parameterizations.upwindCavityFlag;

      // Apply the upwind parameterization
      for (auto k = k_start; k < k_top; k++) {
        z_front = WGD->domain.z[k] - base_height;// Height from the base of the building
        if (!(height_factor * vortex_height > z_front)) {
          continue;
        }
        const float zv_ratio = z_front * inv_hv;
        const float zr_ratio = z_front * inv_hr;
        const float z_v_term = 1.0f - zv_ratio * zv_ratio;
        const float z_r_term = 1.0f - zr_ratio * zr_ratio;
        const float z_cos_vortex = -height_factor * std::cos(static_cast<float>(M_PI) * z_front / (0.5f * vortex_height)) + 0.05f;
        const bool id_exposed = edgeAlwaysExposed(id, k, nz);

        for (auto j = upwind_j_start; j < upwind_j_end; j++) {
          const float gy_c = (j + 0.5f) * dy;
          const float gy_v = j * dy;
          const float dgy_c = gy_c - y_average;
          const float dgy_v = gy_v - y_average;
          const float dgy_c_sin = dgy_c * sin_u;
          const float dgy_c_cos = dgy_c * cos_u;
          const float dgy_v_sin = dgy_v * sin_u;
          const float dgy_v_cos = dgy_v * cos_u;
          for (auto i = upwind_i_start; i < upwind_i_end; i++) {
            icell_cent = WGD->domain.cell(i, j, k);
            const int flag_c = WGD->icellflag[icell_cent];
            if (flag_c == 0 || flag_c == 2) continue;

            const float gx_u = i * dx;
            const float gx_c = (i + 0.5f) * dx;
            const float dgx_u = gx_u - x_average;
            const float dgx_c = gx_c - x_average;

            x_u = dgx_u * cos_u + dgy_c_sin;
            y_u = -dgx_u * sin_u + dgy_c_cos;
            x_v = dgx_c * cos_u + dgy_v_sin;
            y_v = -dgx_c * sin_u + dgy_v_cos;
            x_w = dgx_c * cos_u + dgy_c_sin;
            y_w = -dgx_c * sin_u + dgy_c_cos;

            if (abs(y_u) <= abs_yf2) {
              x_intersect_u = slope_xy * (y_u - yf1[id]) + xf1[id];
              const float dx_u = x_u - x_intersect_u;
              if (dx_u <= x_upper_lim && (id_exposed || faceExposed(WGD, id, gx_u, gy_c, k))) {
                const float yr_u = y_u * inv_abs_yf2;
                const float y_term_u = 1.0f - yr_u * yr_u;
                x_ellipse_u = -lf * std::sqrt(y_term_u * z_v_term);
                xrz_u = -lf * std::sqrt(y_term_u * z_r_term);
                rz_end = length_factor * x_ellipse_u;
                icell_face = WGD->domain.face(i, j, k);
                const float before_u = WGD->u0[icell_face];
                if (ucf == 1)// Rockle parameterization
                {
                  if (dx_u >= x_ellipse_u) {
                    WGD->u0[icell_face] = 0.0f;
                  }
                } else {
                  if (dx_u >= xrz_u && dx_u < rz_end) {
                    if (ucf == 3)// High-rise Modified Vortex Parameterization (HMVP) (Bagal et al. (2004))
                    {
                      WGD->u0[icell_face] *= ((dx_u - xrz_u) * (retarding_factor - 1.0f) / (rz_end - xrz_u) + 1.0f);
                    } else// Modified Vortex Parameterization (MVP)
                    {
                      WGD->u0[icell_face] *= retarding_factor;
                    }
                  }
                  if (dx_u >= rz_end) {
                    u_rotation = WGD->u0[icell_face] * cos_g;
                    v_rotation = WGD->u0[icell_face] * sin_g;
                    const float sin_x = -height_factor * std::sin(abs(dx_u) * inv_lf_pi);
                    if (perp_in_band) {
                      v_rotation = -vh_rotation * z_cos_vortex * sin_x;
                    } else {
                      u_rotation = -uh_rotation * z_cos_vortex * sin_x;
                    }
                    WGD->u0[icell_face] = u_rotation * cos_ng + v_rotation * sin_ng;
                  }
                }
                if (fade_weight < 1.0f) WGD->u0[icell_face] = before_u + fade_weight * (WGD->u0[icell_face] - before_u);
              }
            }
            // v velocity
            if (abs(y_v) <= abs_yf2) {
              x_intersect_v = slope_xy * (y_v - yf1[id]) + xf1[id];
              const float dx_v = x_v - x_intersect_v;
              if (dx_v <= x_upper_lim && (id_exposed || faceExposed(WGD, id, gx_c, gy_v, k))) {
                const float yr_v = y_v * inv_abs_yf2;
                const float y_term_v = 1.0f - yr_v * yr_v;
                x_ellipse_v = -lf * std::sqrt(y_term_v * z_v_term);
                xrz_v = -lf * std::sqrt(y_term_v * z_r_term);
                rz_end = length_factor * x_ellipse_v;
                icell_face = WGD->domain.face(i, j, k);
                const float before_v = WGD->v0[icell_face];
                if (ucf == 1)// Rockle parameterization
                {
                  if (dx_v >= x_ellipse_v) {
                    WGD->v0[icell_face] = 0.0f;
                  }
                } else {
                  if (dx_v >= xrz_v && dx_v < rz_end) {
                    if (ucf == 3)// High-rise Modified Vortex Parameterization (HMVP) (Bagal et al. (2004))
                    {
                      WGD->v0[icell_face] *= ((dx_v - xrz_v) * (retarding_factor - 1.0f) / (rz_end - xrz_v) + 1.0f);
                    } else// Modified Vortex Parameterization (MVP)
                    {
                      WGD->v0[icell_face] *= retarding_factor;
                    }
                  }
                  if (dx_v >= rz_end) {
                    u_rotation = WGD->v0[icell_face] * sin_g;
                    v_rotation = WGD->v0[icell_face] * cos_g;
                    const float sin_x = -height_factor * std::sin(abs(dx_v) * inv_lf_pi);
                    if (perp_in_band) {
                      v_rotation = -vh_rotation * z_cos_vortex * sin_x;
                    } else {
                      u_rotation = -uh_rotation * z_cos_vortex * sin_x;
                    }
                    WGD->v0[icell_face] = -u_rotation * sin_ng + v_rotation * cos_ng;
                  }
                }
                if (fade_weight < 1.0f) WGD->v0[icell_face] = before_v + fade_weight * (WGD->v0[icell_face] - before_v);
              }
            }

            // w velocity
            if (abs(y_w) <= abs_yf2) {
              x_intersect_w = slope_xy * (y_w - yf1[id]) + xf1[id];
              const float dx_w = x_w - x_intersect_w;
              if (dx_w <= x_upper_lim && (id_exposed || faceExposed(WGD, id, gx_c, gy_c, k))) {
                const float yr_w = y_w * inv_abs_yf2;
                x_ellipse_w = -lf * std::sqrt((1.0f - yr_w * yr_w) * z_v_term);
                icell_face = WGD->domain.face(i, j, k);
                const float before_w = WGD->w0[icell_face];
                const auto before_flag = WGD->icellflag[icell_cent];
                if (ucf == 1)// Rockle parameterization
                {
                  if (dx_w >= x_ellipse_w) {
                    WGD->w0[icell_face] = 0.0f;
                    if (i < nx - 1 && j < ny - 1 && k < nz - 2) {
                      WGD->icellflag[icell_cent] = 3;
                    }
                  }
                } else {
                  const float rz_end_w = length_factor * x_ellipse_w;
                  if (dx_w >= x_ellipse_w && dx_w < rz_end_w) {
                    WGD->w0[icell_face] *= retarding_factor;
                    if (i < nx - 1 && j < ny - 1 && k < nz - 2) {
                      WGD->icellflag[icell_cent] = 3;
                    }
                  }
                  if (dx_w >= rz_end_w) {
                    WGD->w0[icell_face] = -u0_h_mag * (0.1f * std::cos(abs(dx_w) * inv_lf_pi) - 0.05f);
                    if (i < nx - 1 && j < ny - 1 && k < nz - 2) {
                      WGD->icellflag[icell_cent] = 3;
                    }
                  }
                }
                if (fade_weight < 1.0f) {
                  WGD->w0[icell_face] = before_w + fade_weight * (WGD->w0[icell_face] - before_w);
                  // the flag keeps the released threshold, so later zones see the same cells
                  if (!released_face) WGD->icellflag[icell_cent] = before_flag;
                }
              }
            }
          }
        }
      }
      counter += 1;
    }
  }
}
