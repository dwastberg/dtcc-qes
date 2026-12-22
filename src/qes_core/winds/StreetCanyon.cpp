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

/** StreetCanyon.cpp */


#include "util/QESLog.h"
#include "PolyBuilding.h"

// These take care of the circular reference
#include "WINDSGeneralData.h"
#include "CanyonCirculation.h"
#include "AlongStreetProfile.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <initializer_list>

/**
 *
 * This function applies the street canyon parameterization to the qualified space between buildings defined as polygons.
 * This function reads in building features like nodes, building height and base height and uses
 * features of the building defined in the class constructor and setCellsFlag function. It defines
 * cells qualified in the space between buildings and applies the approperiate parameterization to them.
 * More information: "Improvements to a fast-response WINDSan wind model, M. Nelson et al. (2008)"
 *
 * @param WGD :document this:
 */
void PolyBuilding::streetCanyon(WINDSGeneralData *WGD)
{
  const bool observe=bool(WGD->canyon_decision_observer) && WGD->canyon_decision_buildings.count(ID);
  const auto event=[&](const char *name,std::initializer_list<double> values) {
    if(!observe)return;
    std::array<double,16> row;row.fill(std::numeric_limits<double>::quiet_NaN());
    std::copy(values.begin(),values.end(),row.begin());
    WGD->canyon_decision_observer(name,ID,row);
  };
  auto [nx, ny, nz] = WGD->domain.getDomainCellNum();
  const float dx = WGD->domain.dx(), dy = WGD->domain.dy();
  float dxy = WGD->domain.dxy();

  float tol = 0.01 * M_PI / 180.0;
  float angle_tol = 3.0 * M_PI / 4.0;
  float x_wall, x_wall_u, x_wall_v, x_wall_w;
  float xc, yc;
  int top_flag, canyon_flag;
  int k_ref;
  int reverse_flag;
  int x_id_min, x_id_max;
  int number_u, number_v;
  float u_component, v_component;
  float s;// Distance between two buildings
  float velocity_mag;
  float canyon_dir;
  int d_build;// Downwind building number
  int i_u, j_v;
  float x_u, y_u, x_v, y_v, x_w, y_w;
  float x_pos;
  float x_p, y_p;
  float x_ave, y_ave;
  float x_down, y_down;
  float segment_length;// Face length
  float downwind_rel_dir(0.0), along_dir(0.0), cross_dir(0.0), facenormal_dir(0.0);
  float cross_vel_mag, along_vel_mag;
  std::vector<int> perpendicular_flag;
  std::vector<float> perpendicular_dir;
  long icell_face, icell_cent;


  xi.resize(polygonVertices.size(), 0.0);// Difference of x values of the centroid and each node
  yi.resize(polygonVertices.size(), 0.0);// Difference of y values of the centroid and each node
  upwind_rel_dir.resize(polygonVertices.size(), 0.0);// Upwind reletive direction for each face
  perpendicular_flag.resize(polygonVertices.size(), 0);
  perpendicular_dir.resize(polygonVertices.size(), 0.0);

  // Wind direction of initial velocity at the height of building at the centroid
  useLaterReference();
  if(observe)event("incident",{double(i_building_cent),double(j_building_cent),double(k_end),u0_h,v0_h,upwind_dir,Lr,dx,dy,dxy});
  // Loop through to calculate projected location for each polygon node in rotated coordinates
  projectVertices();

  const float cos_w = std::cos(upwind_dir);
  const float sin_w = std::sin(upwind_dir);
  const float cos_angle_tol = std::cos(angle_tol);
  const bool exposed_faces = WGD->parameterizations.exposedFaces;
  // canyon_search=street_axis_v1 searches each face along its own outward normal, from every face at
  // most 90 degrees from the wind, as far as the wake length at normal incidence on that face. The
  // legacy search runs along the wind from faces strictly less than 90 degrees from it, as far as Lr.
  // along_street_profile=mw_cap_v1 (WGD->canyonPass): pass 1 is the legacy canyon stage and marks the
  // faces it writes; pass 2 is the street_axis_v1 search with the mw_v1 profile as a bound, and writes
  // nothing itself (see the bound branch below).
  const bool capped = WGD->parameterizations.alongStreetProfile == 2;
  const bool bound_pass = capped && WGD->canyonPass == 2;
  const bool axis_search = WGD->parameterizations.canyonSearch == 1 && (!capped || bound_pass);
  const bool signed_along = WGD->parameterizations.alongStreetProjection == 1 || (axis_search && !capped);
  const bool mw_profile = WGD->parameterizations.alongStreetProfile == 1 || bound_pass;
  const bool mark_writes = capped && WGD->canyonPass == 1;
  std::vector<float> axis_x, axis_y;// vertices in the frame of one face normal (street_axis_v1)

  // Loop over face of current building
  for (size_t id = 0; id < polygonVertices.size() - 1; id++) {
    if (!isFace(id)) continue;
    // Calculate upwind reletive direction for each face (out-facing normal)
    upwind_rel_dir[id] = atan2(yi[id + 1] - yi[id], xi[id + 1] - xi[id]) + 0.5 * M_PI;

    // Force the angle to be between (-pi;pi]
    if (upwind_rel_dir[id] > M_PI) {
      upwind_rel_dir[id] -= 2.0 * M_PI;
    }

    // valid only if relative angle between back face of building and wind angle is (-0.5*pi;0.5*pi)
    const bool eligible = axis_search ? abs(upwind_rel_dir[id]) <= 0.5 * M_PI + tol
                                      : abs(upwind_rel_dir[id]) < 0.5 * M_PI - 0.0001;
    if(observe)event("face",{double(id),upwind_rel_dir[id],double(eligible),xi[id],yi[id],xi[id+1],yi[id+1]});
    if (eligible) {
      // The search frame: x along the wind (legacy) or along this face's outward normal.
      float cos_u = cos_w, sin_u = sin_w, reach = Lr;
      const std::vector<float> *frame_x = &xi, *frame_y = &yi;
      // A face within the legacy perpendicular tolerance of the wind keeps the wind frame: the two
      // frames are the same there, and a rounding-level rotation would move search points that lie
      // on cell faces into the next cell.
      if (axis_search && !(abs(upwind_rel_dir[id]) < tol)) {
        const float normal = atan2(polygonVertices[id + 1].y_poly - polygonVertices[id].y_poly,
                                   polygonVertices[id + 1].x_poly - polygonVertices[id].x_poly) + 0.5 * M_PI;
        cos_u = std::cos(normal);
        sin_u = std::sin(normal);
        axis_x.resize(polygonVertices.size());
        axis_y.resize(polygonVertices.size());
        for (size_t v = 0; v < polygonVertices.size(); v++) {
          const float vx = polygonVertices[v].x_poly - building_cent_x;
          const float vy = polygonVertices[v].y_poly - building_cent_y;
          axis_x[v] = vx * cos_u + vy * sin_u;
          axis_y[v] = -vx * sin_u + vy * cos_u;
        }
        frame_x = &axis_x;
        frame_y = &axis_y;
        reach = normalWakeLength(WGD, cos_u, sin_u);
      } else if (axis_search) {
        reach = normalWakeLength(WGD, cos_u, sin_u);
      }
      const std::vector<float> &X = *frame_x, &Y = *frame_y;
      if(observe && axis_search)event("axis_frame",{double(id),double(std::atan2(sin_u,cos_u)),double(reach)});
      // Checking to see whether the face is perpendicular to the search direction
      if (axis_search) {
        perpendicular_flag[id] = 1;
        x_wall = X[id];
      } else if (abs(upwind_rel_dir[id]) > M_PI - tol || abs(upwind_rel_dir[id]) < tol) {
        perpendicular_flag[id] = 1;
        x_wall = X[id];
      }
      const float face_slope = (perpendicular_flag[id] == 0)
                                 ? ((X[id + 1] - X[id]) / (Y[id + 1] - Y[id]))
                                 : 0.0f;
      // Calculating perpendicula direction to each face (out-facing nomral)
      perpendicular_dir[id] = atan2(polygonVertices[id + 1].y_poly - polygonVertices[id].y_poly,
                                    polygonVertices[id + 1].x_poly - polygonVertices[id].x_poly)
                              + 0.5 * M_PI;

      // Force the angle to be between (-pi;pi]
      if (perpendicular_dir[id] > M_PI) {
        perpendicular_dir[id] -= 2.0 * M_PI;
      }
      // Loop through y locations along each face in rotated coordinates
      for (auto y_id = 0; y_id <= 2 * ceil(abs(Y[id] - Y[id + 1]) / dxy); y_id++) {
        // y locations along each face in rotated coordinates
        yc = MIN_S(Y[id], Y[id + 1]) + 0.5 * y_id * dxy;
        const float yc_sin_u = yc * sin_u;
        const float yc_cos_u = yc * cos_u;
        // reset flag for every y-location along the face (if inside the canyon)
        top_flag = 0;

        if (perpendicular_flag[id] == 0) {
          // x location of each yc point parallel to the face
          x_wall = face_slope * (yc - Y[id]) + X[id];
        } else {
          x_wall = X[id];
        }

        const float prewall_wx = (x_wall - dxy) * cos_u - yc_sin_u + building_cent_x;
        const float prewall_wy = (x_wall - dxy) * sin_u + yc_cos_u + building_cent_y;
        const int i1 = ceil(prewall_wx / dx) - 1;
        const int j1 = ceil(prewall_wy / dy) - 1;
        const bool prewall_in_bounds = !(i1 < 0 || j1 < 0 || i1 >= nx - 1 || j1 >= ny - 1);
        const bool prewall_contains = (exposed_faces && prewall_in_bounds)
                                        ? containsXY((i1 + 0.5) * dx, (j1 + 0.5) * dy)
                                        : false;

        for (auto k = k_end - 1; k >= k_start; k--) {
          if (exposed_faces && !edgeAlwaysExposed(id, k, nz)
              && !faceExposed(WGD, id, x_wall * cos_u - yc_sin_u + building_cent_x,
                              x_wall * sin_u + yc_cos_u + building_cent_y, k)) {
            if(observe)event("exposed_reject",{double(id),double(y_id),double(k),x_wall,yc});
            continue;
          }

          // checking that the cell before the wall is defined as building (loop if not)
          if (!prewall_in_bounds) {
            if(observe)event("prewall_bounds",{double(id),double(y_id),double(k),double(i1),double(j1)});
            continue;
          }
          icell_cent = WGD->domain.cell(i1, j1, k);
          if(observe)event("prewall",{double(id),double(y_id),double(k),double(i1),double(j1),double(WGD->icellflag[icell_cent]),x_wall,yc});
          if (exposed_faces) {
            const auto initial = WGD->icellflag_initial[icell_cent];
            if (!prewall_contains || (initial != 0 && initial != 2)) {
              if(observe)event("prewall_reject",{double(id),double(y_id),double(k),double(i1),double(j1),double(initial)});
              continue;
            }
          } else if (WGD->icellflag[icell_cent] != 0) {
            if(observe)event("prewall_reject",{double(id),double(y_id),double(k),double(i1),double(j1),double(WGD->icellflag[icell_cent])});
            continue;
          }

          // resting canyon parameters
          canyon_flag = 0;
          s = 0.0;
          reverse_flag = 0;
          x_id_min = -1;
          int observed_downstream=-1,observed_face=-1;
          // Geometry of the matched facing wall for along_street_profile=mw_v1: the distance from the
          // start of this search line to the facing face, along that face's normal, and the lower roof.
          float facing_width = -1.f, facing_height = -1.f;
          if(observe)event("search_begin",{double(id),double(y_id),double(k),reach,x_wall,yc,double(top_flag)});

          // (LoopX1) Loop through x locations along perpendicular direction of each face
          for (auto x_id = 1; x_id <= 2 * ceil(reach / dxy); x_id++) {
            // x locations along perpendicular direction of each face
            xc = 0.5 * x_id * dxy;
            // Finding i and j indices of the cell (xc, yc) located in
            int i = ceil(((xc + x_wall) * cos_u - yc_sin_u + building_cent_x) / dx) - 1;
            int j = ceil(((xc + x_wall) * sin_u + yc_cos_u + building_cent_y) / dy) - 1;
            // Making sure i and j are inside the domain
            if (i >= nx - 2 || i <= 0 || j >= ny - 2 || j <= 0) {
              if(observe)event("search_bounds",{double(id),double(y_id),double(k),double(x_id),double(i),double(j)});
              break;// exit LoopX1
            }
            icell_cent = WGD->domain.cell(i, j, k);
            if (exposed_faces && x_id_min < 0) {
              if (containsXY((i + .5) * dx, (j + .5) * dy)) continue;
              const auto initial = WGD->icellflag_initial[icell_cent];
              if (initial == 0 || initial == 2 || initial == 7) break;
            }
            // Finding id of the first cell in perpendicular direction of the face that is outside of the building
            if (WGD->icellflag[icell_cent] != 0 && WGD->icellflag[icell_cent] != 2 && x_id_min < 0) {
              x_id_min = x_id;
              if(observe)event("first_fluid",{double(id),double(y_id),double(k),double(x_id),double(i),double(j)});
            }
            // Finding id of the last cell in perpendicular direction of the face that is outside of the building
            if ((WGD->icellflag[icell_cent] == 0 || WGD->icellflag[icell_cent] == 2) && x_id_min >= 0) {
              canyon_flag = 1;
              // x_id_max is last x_id before hitting downstream building
              x_id_max = x_id - 1;
              // Distance between two buildings
              s = 0.5 * (x_id_max - x_id_min) * dxy;
              if(observe)event("downstream",{double(id),double(y_id),double(k),double(x_id),double(i),double(j),double(WGD->ibuilding_flag[icell_cent]),double(x_id_min),double(x_id_max),s,double(top_flag)});

              // If inside the street canyon
              if (top_flag == 0) {
                // k_ref is one cell above top of street canyon zone
                k_ref = k + 1;
                int ic = ceil(((0.5 * x_id_max * dxy + x_wall) * cos_u - yc_sin_u + building_cent_x - 0.001) / dx) - 1;
                int jc = ceil(((0.5 * x_id_max * dxy + x_wall) * sin_u + yc_cos_u + building_cent_y - 0.001) / dy) - 1;
                // reference cell (x_id_max,y,k_ref)
                icell_cent = WGD->domain.cell(ic, jc, k_ref);
                icell_face = WGD->domain.face(ic, jc, k_ref);
                if(observe)event("reference",{double(id),double(y_id),double(k),double(ic),double(jc),double(k_ref),double(WGD->icellflag[icell_cent])});
                if (WGD->icellflag[icell_cent] != 0 && WGD->icellflag[icell_cent] != 2) {
                  // compute average velocity at reference cell.
                  number_u = 0;
                  number_v = 0;
                  u_component = 0.0;
                  v_component = 0.0;
                  if (WGD->icellflag[icell_cent - 1] != 0 && WGD->icellflag[icell_cent - 1] != 2) {
                    number_u += 1;
                    u_component += WGD->u0[icell_face];
                  }
                  if (WGD->icellflag[icell_cent + 1] != 0 && WGD->icellflag[icell_cent + 1] != 2) {
                    number_u += 1;
                    u_component += WGD->u0[WGD->domain.faceAdd(icell_face, 1, 0, 0)];
                  }
                  if (WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, -1, 0)] != 0 && WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, -1, 0)] != 2) {
                    number_v += 1;
                    v_component += WGD->v0[icell_face];
                  }
                  if (WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, +1, 0)] != 0 && WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, +1, 0)] != 2) {
                    number_v += 1;
                    v_component += WGD->v0[WGD->domain.faceAdd(icell_face, 0, 1, 0)];
                  }

                  // compute average velocity at reference cell.
                  if (u_component != 0.0 && number_u > 0) {
                    u_component /= number_u;
                  } else {
                    u_component = 0.0;
                  }
                  if (v_component != 0.0 && number_v > 0) {
                    v_component /= number_v;
                  } else {
                    v_component = 0.0;
                  }

                  // compute velocity in polar coord (u_mag,u_dir)
                  if (number_u == 0 && number_v == 0) {
                    if(observe)event("reference_no_components",{double(id),double(y_id),double(k),double(k_ref)});
                    // break (LoopX1) if no valid velocit at reference cell
                    canyon_flag = 0;
                    top_flag = 0;
                    s = 0.0;
                    break;// exit LoopX1
                  } else if (number_u > 0 && number_v > 0) {
                    // 2D velocity
                    velocity_mag = std::sqrt(u_component * u_component + v_component * v_component);
                    canyon_dir = atan2(v_component, u_component);
                  } else if (number_u > 0) {
                    // mean velocity along +/-x
                    velocity_mag = abs(u_component);
                    if (u_component > 0.0) {
                      canyon_dir = 0.0;
                    } else {
                      canyon_dir = M_PI;
                    }
                  } else {
                    // mean velocity along +/- y
                    velocity_mag = abs(v_component);
                    if (v_component > 0.0) {
                      canyon_dir = 0.5 * M_PI;
                    } else {
                      canyon_dir = -0.5 * M_PI;
                    }
                  }

                  // flag=1 -> top of canyon set, velocity and direction set
                  // this if-block will not be executed unless flag is reset
                  top_flag = 1;
                  if(observe)event("reference_velocity",{double(id),double(y_id),double(k),double(k_ref),double(number_u),double(number_v),u_component,v_component,velocity_mag,canyon_dir,s});

                  // icell_cent set to cell inside the downstream building
                  icell_cent = WGD->domain.cell(i, j, k);

                  if (abs(s) > 0.0) {
                    if ((WGD->ibuilding_flag[icell_cent] >= 0)
                        && (WGD->allBuildingsV[WGD->ibuilding_flag[icell_cent]]->height_eff < height_eff)
                        && (WGD->domain.z_face[k + 1] / s < 0.65)) {
                      // break if downstream building sorter than current building and H/S < 0.65 (WILL NOT WORK ABOVE TERRAIN)
                      if(observe)event("short_downstream_reject",{double(id),double(y_id),double(k),double(WGD->ibuilding_flag[icell_cent]),WGD->domain.z_face[k+1],s});
                      canyon_flag = 0;
                      top_flag = 0;
                      s = 0.0;
                      break;// exit LoopX1
                    }
                  }
                } else {
                  // break if reference cell is building or terrain (x_id_max==0,2)
                  if(observe)event("reference_solid_reject",{double(id),double(y_id),double(k),double(ic),double(jc),double(k_ref),double(WGD->icellflag[icell_cent])});
                  canyon_flag = 0;
                  top_flag = 0;
                  s = 0.0;
                  break;// exit LoopX1
                }
                if (velocity_mag > WGD->max_velmag) {
                  // break if velocity above threshold
                  if(observe)event("reference_speed_reject",{double(id),double(y_id),double(k),velocity_mag,WGD->max_velmag});
                  canyon_flag = 0;
                  top_flag = 0;
                  s = 0.0;
                  break;// exit LoopX1
                }
              }

              // icell_cent set to cell (xc,yc,zc) (inside the downstream building if present)
              icell_cent = WGD->domain.cell(i, j, k);
              if (WGD->ibuilding_flag[icell_cent] >= 0) {
                d_build = WGD->ibuilding_flag[icell_cent];
                observed_downstream=d_build;
                int ic = ceil(((xc - 0.5 * dxy + x_wall) * cos_u - yc_sin_u + building_cent_x - 0.001) / dx) - 1;
                int jc = ceil(((xc - 0.5 * dxy + x_wall) * sin_u + yc_cos_u + building_cent_y - 0.001) / dy) - 1;

                if (WGD->ibuilding_flag[WGD->domain.cell(ic, jc, k)] >= 0) {
                  if(observe)event("downstream_previous_owned",{double(id),double(y_id),double(k),double(d_build),double(ic),double(jc)});
                  continue;
                }

                bool found_face = false;
                const auto *db = WGD->allBuildingsV[d_build];
                const bool has_edge_geom = (db->edgeGeom.size() + 1 == db->polygonVertices.size());
                const float cell_cx = (ic + 0.5f) * dx;
                const float cell_cy = (jc + 0.5f) * dy;
                // (LoopDB) Loop through each polygon node of the downstream buildings
                for (size_t j_id = 0; j_id < db->polygonVertices.size() - 1; j_id++) {
                  if (!db->isFace(j_id)) continue;
                  float cos_fn, sin_fn;
                  if (has_edge_geom) {
                    const auto &eg = db->edgeGeom[j_id];
                    facenormal_dir = eg.normal_dir;
                    x_ave = eg.mid_x;
                    y_ave = eg.mid_y;
                    cos_fn = eg.cos_normal;
                    sin_fn = eg.sin_normal;
                  } else {
                    facenormal_dir = atan2(db->polygonVertices[j_id + 1].y_poly - db->polygonVertices[j_id].y_poly,
                                           db->polygonVertices[j_id + 1].x_poly - db->polygonVertices[j_id].x_poly)
                                     + 0.5 * M_PI;
                    if (facenormal_dir > M_PI + 0.001) {
                      facenormal_dir -= 2.0 * M_PI;
                    }
                    if (facenormal_dir <= -M_PI) {
                      facenormal_dir += 2.0 * M_PI;
                    }
                    x_ave = 0.5f * (db->polygonVertices[j_id + 1].x_poly + db->polygonVertices[j_id].x_poly);
                    y_ave = 0.5f * (db->polygonVertices[j_id + 1].y_poly + db->polygonVertices[j_id].y_poly);
                    cos_fn = std::cos(facenormal_dir);
                    sin_fn = std::sin(facenormal_dir);
                  }

                  // x-/y-componants of segment between current location (center of cell) and mid-point of bd-face
                  // -> relative to the normal of current face  (facenormal_dir)
                  const float dx_down = cell_cx - x_ave;
                  const float dy_down = cell_cy - y_ave;
                  x_down = dx_down * cos_fn + dy_down * sin_fn;
                  y_down = -dx_down * sin_fn + dy_down * cos_fn;
                  if(observe)event("downstream_face",{double(id),double(y_id),double(k),double(d_build),double(j_id),x_down,y_down,facenormal_dir,perpendicular_dir[id]});

                  // checking distance to face of down-wind building
                  if (std::abs(x_down) < 1.0f * dxy) {
                    // length of current face
                    if (has_edge_geom) {
                      segment_length = db->edgeGeom[j_id].length;
                    } else {
                      const float edx = db->polygonVertices[j_id + 1].x_poly - db->polygonVertices[j_id].x_poly;
                      const float edy = db->polygonVertices[j_id + 1].y_poly - db->polygonVertices[j_id].y_poly;
                      segment_length = std::sqrt(edx * edx + edy * edy);
                    }
                    if (std::abs(y_down) <= 0.5f * segment_length) {
                      downwind_rel_dir = canyon_dir - facenormal_dir;
                      // forcing downwind_rel_dir to be in [-pi,pi] and check for round-off error
                      if (downwind_rel_dir > M_PI + 0.001) {
                        downwind_rel_dir -= 2.0 * M_PI;
                        if (abs(downwind_rel_dir) < 0.001) {
                          downwind_rel_dir = 0.0;
                        }
                      }
                      // forcing downwind_rel_dir to be in [-pi,pi] and check for round-off error
                      if (downwind_rel_dir <= -M_PI) {
                        downwind_rel_dir += 2.0 * M_PI;
                        if (abs(downwind_rel_dir) < 0.001) {
                          downwind_rel_dir = 0.0;
                        }
                      }
                      // checking relative wind direction (define reverse flow)
                      if (abs(downwind_rel_dir) < 0.5 * M_PI) {
                        // out-facing normal and wind at reference cell 'same' direction
                        reverse_flag = 1;
                        cross_dir = facenormal_dir + M_PI;
                      } else {
                        // out-facing normal and wind at reference cell 'opposite' direction
                        reverse_flag = 0;
                        cross_dir = facenormal_dir;
                      }
                      // define along direction
                      if (downwind_rel_dir >= 0.0) {
                        along_dir = facenormal_dir - 0.5 * M_PI;
                      } else {
                        along_dir = facenormal_dir + 0.5 * M_PI;
                      }

                      // continue if wall found not valid (avoid false detection of concave corner)
                      if (std::cos(facenormal_dir - perpendicular_dir[id]) > cos_angle_tol) {
                        continue;
                      } else {
                        found_face = true;
                        observed_face = int(j_id);
                        const float start_x = x_wall * cos_u - yc_sin_u + building_cent_x;
                        const float start_y = x_wall * sin_u + yc_cos_u + building_cent_y;
                        facing_width = std::abs((start_x - x_ave) * cos_fn + (start_y - y_ave) * sin_fn);
                        facing_height = std::min(height_eff, db->height_eff);
                        if(observe)event("face_match",{double(id),double(y_id),double(k),double(d_build),double(j_id),facenormal_dir,perpendicular_dir[id],double(reverse_flag),canyon_dir,cross_dir,along_dir,s});
                        break;// exit LoopDB
                      }
                    }
                  }
                }

                if (exposed_faces && !found_face) {
                  if(observe)event("no_face_reject",{double(id),double(y_id),double(k),double(d_build)});
                  canyon_flag=0; top_flag=0; s=0; continue;
                }
                // check angle between the face of current and downstream buildings.
                // angle need to be (-pi;-0.75*pi) or (0.75*pi;pi)
                if (std::cos(facenormal_dir - perpendicular_dir[id]) > cos_angle_tol) {
                  if(observe)event("angle_reject",{double(id),double(y_id),double(k),double(d_build),double(found_face),facenormal_dir,perpendicular_dir[id],cos(facenormal_dir-perpendicular_dir[id]),cos_angle_tol});
                  canyon_flag = 0;
                  s = 0;
                  top_flag = 0;
                }
                break;// exit LoopX1
              }
            }
          }

          if(observe)event("decision",{double(id),double(y_id),double(k),double(canyon_flag),s,double(x_id_min),double(top_flag),double(observed_downstream),double(observed_face)});
          // forcing along_dir to be in [-pi,pi]
          if (cross_dir > M_PI + 0.001) {
            cross_dir -= 2.0 * M_PI;
          }
          if (cross_dir <= -M_PI) {
            cross_dir += 2.0 * M_PI;
          }

          // forcing along_dir to be in [-pi,pi]
          if (along_dir > M_PI + 0.001) {
            along_dir -= 2.0 * M_PI;
          }
          if (along_dir <= -M_PI) {
            along_dir += 2.0 * M_PI;
          }

          if (canyon_flag == 1 && s > 0.9 * dxy) {
            // along velocity adjusted for height (assuming log profile) (WILL NOT WORK OVER TERRAIN)
            if (mw_profile) {
              // along_street_profile=mw_v1 (AlongStreetProfile.h): phi between the reference wind and the
              // street axis; H the lower roof and W the wall-to-wall distance normal to the street, from
              // the building geometry (the search's s spans fluid samples and depends on the grid).
              // Without a matched facing face: the canyon top and s, no less than one grid spacing.
              const double phi = std::acos(std::min(1.0, std::abs(double(std::cos(canyon_dir - along_dir)))));
              const double H = facing_height > 0.f ? double(facing_height) : double(WGD->domain.z_face[k_ref]);
              const double W = std::max(facing_width > 0.f ? double(facing_width) : double(s), double(dxy));
              const double profile = along_street_profile::factor(WGD->domain.z[k], H, W, phi, WGD->z0);
              along_vel_mag = abs(velocity_mag * std::cos(canyon_dir - along_dir)) * profile;
              if(observe)event("profile",{double(id),double(y_id),double(k),double(WGD->domain.z[k]),H,W,phi,profile,double(facing_width > 0.f)});
            } else {
              along_vel_mag = abs(velocity_mag * std::cos(canyon_dir - along_dir)) * log(WGD->domain.z[k] / WGD->z0) / log(WGD->domain.z[k_ref] / WGD->z0);
            }
            cross_vel_mag = abs(velocity_mag * std::cos(canyon_dir - cross_dir));
            // along_street_projection=signed: f (U.t) t. The legacy abs() takes the magnitude of
            // a quantity that is always -|sin|, so the legacy tangent always points against U.t.
            // street_axis_v1 implies it.
            if (signed_along)
              along_vel_mag = std::copysign(along_vel_mag, std::cos(canyon_dir - along_dir));
            // canyon_vortex=closed_loop_v1: write only the tangent here (and zero on the vertical
            // faces), and record the stream function for canyon_circulation::apply.
            const bool closed_loop = WGD->parameterizations.canyonVortex == 1;
            const float cross_speed = cross_vel_mag;
            if (closed_loop) cross_vel_mag = 0.f;
            const auto collect = [&](long face, int axis, float normal, float r) {
              if (closed_loop)
                canyon_circulation::collect(WGD->canyonCirculationEdges, face, axis, cross_speed, normal,
                                            WGD->domain.z_face[k_ref], WGD->domain.z_face[k], s, r);
            };
            const float cos_along = std::cos(along_dir);
            const float sin_along = std::sin(along_dir);
            const float cos_cross = std::cos(cross_dir);
            const float sin_cross = std::sin(cross_dir);
            const float along_u = along_vel_mag * cos_along;
            const float along_v = along_vel_mag * sin_along;
            const float cross_u = cross_vel_mag * cos_cross;
            const float cross_v = cross_vel_mag * sin_cross;
            const float inv_s = 1.0f / s;
            if(observe)event("qualified",{double(id),double(y_id),double(k),s,double(x_id_min),double(x_id_max),double(k_ref),double(reverse_flag),velocity_mag,canyon_dir,cross_dir,along_dir,along_vel_mag,cross_speed});
            // Bound pass: on a horizontal face the pass-1 field (u0/v0, which pass 2 never writes) is split
            // into a part along the street axis t and the rest; |a| is capped at the profile speed
            // B = along_vel_mag and the rest kept. The transverse component is the mean of the four neighbouring faces. Faces written by
            // pass 1 are left alone; of several candidates for one face the smallest |a'| is kept.
            const auto bound = [&](long face, int axis, float own, float other, int x_id_obs, int fi, int fj) {
              const bool legacy = (axis == 0 ? WGD->canyonWrittenU : WGD->canyonWrittenV)[face];
              const float u = axis == 0 ? own : other, v = axis == 0 ? other : own;
              const float a = u * cos_along + v * sin_along;
              const float B = std::abs(along_vel_mag);
              const float a_new = std::copysign(std::min(std::abs(a), B), a);
              // The cap may only move the face toward zero: never raise or reverse a face component.
              const float value = std::clamp(own + (a_new - a) * (axis == 0 ? cos_along : sin_along),
                                             std::min(0.0f, own), std::max(0.0f, own));
              if(observe)event("bound",{double(id),double(y_id),double(k),double(face),double(axis),own,value,a,B,double(legacy),double(x_id_obs),other,double(fi),double(fj)});
              if (legacy) return;
              auto &candidates = axis == 0 ? WGD->canyonBoundU : WGD->canyonBoundV;
              const auto entry = std::make_pair(std::abs(a_new), value);
              const auto [it, inserted] = candidates.emplace(face, entry);
              if (!inserted && entry < it->second) it->second = entry;
            };
            for (auto x_id = x_id_min; x_id <= x_id_max + 2; x_id++) {
              xc = 0.5 * x_id * dxy;
              const float wx_base = (xc + x_wall) * cos_u - yc_sin_u + building_cent_x;
              const float wy_base = (xc + x_wall) * sin_u + yc_cos_u + building_cent_y;

              int i = ceil((wx_base - 0.001) / dx) - 1;
              int j = ceil((wy_base - 0.001) / dy) - 1;

              /* u-velocity parameterization (face) */
              i_u = std::round(wx_base / dx);
              x_p = i_u * dx - building_cent_x;
              y_p = (j + 0.5) * dy - building_cent_y;
              x_u = x_p * cos_u + y_p * sin_u;
              y_u = -x_p * sin_u + y_p * cos_u;

              if (perpendicular_flag[id] == 0) {
                x_wall_u = face_slope * (y_u - Y[id]) + X[id];
              } else {
                x_wall_u = X[id];
              }
              x_pos = x_u - x_wall_u;
              if (bound_pass && x_pos > -0.5 * dxy && x_pos <= s + 0.5 * dxy) {
                icell_face = WGD->domain.face(i_u, j, k);
                const auto &V = WGD->v0;
                const float v_mean = 0.25f * (V[WGD->domain.face(i_u - 1, j, k)] + V[WGD->domain.face(i_u, j, k)]
                                              + V[WGD->domain.face(i_u - 1, j + 1, k)] + V[WGD->domain.face(i_u, j + 1, k)]);
                bound(icell_face, 0, WGD->u0[icell_face], v_mean, x_id, i_u, j);
              } else if (x_pos > -0.5 * dxy && x_pos <= s + 0.5 * dxy) {
                icell_face = WGD->domain.face(i_u, j, k);
                if (mark_writes) WGD->canyonWrittenU[icell_face] = 1;
                const float observed_before=observe?WGD->u0[icell_face]:0.f;
                const float x_norm = x_pos * inv_s;
                WGD->u0[icell_face] = along_u + (4.0f * x_norm * (1.0f - x_norm)) * cross_u;
                collect(icell_face, 0, cos_cross, x_norm);
                if (!WGD->canyonWidthU.empty()) WGD->canyonWidthU[icell_face] = s;
                if(observe)event("write_u",{double(id),double(y_id),double(k),double(i_u),double(j),double(icell_face),observed_before,WGD->u0[icell_face],x_pos,s,double(x_id),double(k_ref),double(reverse_flag)});
              }
              // end of u-velocity parameterization

              /* v-velocity parameterization (face) */
              j_v = std::round(wy_base / dy);
              x_p = (i + 0.5) * dx - building_cent_x;
              y_p = j_v * dy - building_cent_y;
              x_v = x_p * cos_u + y_p * sin_u;
              y_v = -x_p * sin_u + y_p * cos_u;

              if (perpendicular_flag[id] == 0) {
                x_wall_v = face_slope * (y_v - Y[id]) + X[id];
              } else {
                x_wall_v = X[id];
              }
              x_pos = x_v - x_wall_v;
              if (bound_pass && x_pos > -0.5 * dxy && x_pos <= s + 0.5 * dxy) {
                icell_face = WGD->domain.face(i, j_v, k);
                const auto &U = WGD->u0;
                const float u_mean = 0.25f * (U[WGD->domain.face(i, j_v - 1, k)] + U[WGD->domain.face(i + 1, j_v - 1, k)]
                                              + U[WGD->domain.face(i, j_v, k)] + U[WGD->domain.face(i + 1, j_v, k)]);
                bound(icell_face, 1, WGD->v0[icell_face], u_mean, x_id, i, j_v);
              } else if (x_pos > -0.5 * dxy && x_pos <= s + 0.5 * dxy) {
                icell_face = WGD->domain.face(i, j_v, k);
                if (mark_writes) WGD->canyonWrittenV[icell_face] = 1;
                const float observed_before=observe?WGD->v0[icell_face]:0.f;
                const float x_norm = x_pos * inv_s;
                WGD->v0[icell_face] = along_v + (4.0f * x_norm * (1.0f - x_norm)) * cross_v;
                collect(icell_face, 1, sin_cross, x_norm);
                if (!WGD->canyonWidthV.empty()) WGD->canyonWidthV[icell_face] = s;
                if(observe)event("write_v",{double(id),double(y_id),double(k),double(i),double(j_v),double(icell_face),observed_before,WGD->v0[icell_face],x_pos,s,double(x_id),double(k_ref),double(reverse_flag)});
              }
              // end of v-velocity parameterization

              /* w-velocity parameterization (face) and cellflag (cell) */
              if (bound_pass) continue;// the bound pass writes no w and no flag
              x_p = (i + 0.5) * dx - building_cent_x;
              y_p = (j + 0.5) * dy - building_cent_y;
              x_w = x_p * cos_u + y_p * sin_u;
              y_w = -x_p * sin_u + y_p * cos_u;

              if (perpendicular_flag[id] == 0) {
                x_wall_w = face_slope * (y_w - Y[id]) + X[id];
              } else {
                x_wall_w = X[id];
              }
              x_pos = x_w - x_wall_w;

              if (x_pos > -0.5 * dxy && x_pos <= s + 0.5 * dxy) {
                icell_cent = WGD->domain.cell(i, j, k);
                if (WGD->icellflag[icell_cent] != 0 && WGD->icellflag[icell_cent] != 2
                    && WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, 0, -1)] != 0
                    && WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, 0, -1)] != 2) {
                  icell_face = WGD->domain.face(i, j, k);
                  const float observed_before=observe?WGD->w0[icell_face]:0.f;
                  if (reverse_flag == 0) {
                    // flow go up along front face - down along back face
                    WGD->w0[icell_face] = -abs(0.5 * cross_vel_mag * (1 - 2 * x_pos * inv_s)) * (1 - 2 * (s - x_pos) * inv_s);
                  } else {
                    // flow go down along front face - up along back face
                    WGD->w0[icell_face] = abs(0.5 * cross_vel_mag * (1 - 2 * x_pos * inv_s)) * (1 - 2 * (s - x_pos) * inv_s);
                  }
                  if(observe)event("write_w",{double(id),double(y_id),double(k),double(i),double(j),double(icell_face),observed_before,WGD->w0[icell_face],x_pos,s,double(x_id),double(k_ref),double(reverse_flag)});
                }
                // Condition labels classify existing fluid; the prepared wall
                // operator and solid-owned faces must keep the geometry mask.
                if (WGD->icellflag[icell_cent] != 0 && WGD->icellflag[icell_cent] != 2) {
                  WGD->icellflag[icell_cent] = 6;
                }
              }
              // end of w-velocity parameterization
            }
          }
        }
      }
    }
  }
}
