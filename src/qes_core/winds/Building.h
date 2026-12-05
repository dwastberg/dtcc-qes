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

/** @file Building.h */

#pragma once
#include <algorithm>

#include "util/PolygonVertex.h"
#include <memory>
#include <vector>

using namespace std;

// forward declaration of WINDSGeneralData, which will be used by the
// derived classes and thus included there in the C++ files
class WINDSGeneralData;
class TURBGeneralData;

/**
 * @class Building
 * @brief An abstract representation of a building.
 *
 * Holds the basic information and funcitons that every building should have.
 *
 * @sa PolyBuilding
 * @sa WINDSGeneralData
 * @sa TURBGeneralData
 */
class Building
{
protected:
public:
  int ID{}; /**< :document this: */

  ///@{
  /** index of start and end of building in stair-step method */
  int i_start{}, i_end{}, j_start{}, j_end{}, k_end{}, k_start{};
  ///@}

  float H{}; /**< Height of the building */
  float base_height{}; /**< Base height of the building */

  double incident_u{}, incident_v{};
  float incident_dir{};
  void useLaterReference() { u0_h=incident_u; v0_h=incident_v; upwind_dir=incident_dir; }

  float upwind_dir{}; /**< Wind direction of initial velocity at the height of building at the centroid */
  float height_eff{}; /**< Effective height of the building */
  float building_cent_x{}; /**< x coordinate of buildings' centroid */
  float building_cent_y{}; /**< y coordinate of buildings' centorid */
  int i_building_cent{}; /**< :document this: */
  int j_building_cent{}; /**< :document this: */


  double u0_h{}; /**< u velocity at the height of building at the centroid */
  double v0_h{}; /**< v velocity at the height of building at the centroid */

  float width_eff{}; /**< Effective width of the building */
  float length_eff{}; /**< Effective length of the building */
  float small_dimension{}; /**< Smaller of the height (H) and the effective cross-wind width (Weff) */
  float long_dimension{}; /**< Larger of the height (H) and the effective cross-wind width (Weff) */

  float L_over_H{}; /**< Length over height of the building */
  float H_over_L{}; /**< Height over length of the building */
  float W_over_H{}; /**< Width over height of the building */
  float Lr{}; /**< Length of far wake zone */

  std::vector<polyVert> polygonVertices; /**< :document this: */

  std::vector<std::size_t> ringOffsets;
  std::vector<polyVert> maskVertices;
  std::vector<std::size_t> maskRingOffsets;

  struct EdgeGeom {
    float mid_x{};
    float mid_y{};
    float length{};
    float normal_dir{};
    float cos_normal{};
    float sin_normal{};
  };
  std::vector<EdgeGeom> edgeGeom;

  bool hasMaskBounds = false;
  float mask_x_min{}, mask_x_max{}, mask_y_min{}, mask_y_max{};

  void updateMaskBounds() {
    const auto &vertices = maskVertices.empty() ? polygonVertices : maskVertices;
    if (vertices.empty()) {
      hasMaskBounds = false;
      return;
    }
    float xmin = vertices[0].x_poly, xmax = xmin;
    float ymin = vertices[0].y_poly, ymax = ymin;
    for (std::size_t i = 1; i < vertices.size(); ++i) {
      const float vx = vertices[i].x_poly;
      const float vy = vertices[i].y_poly;
      if (vx < xmin) xmin = vx;
      if (vx > xmax) xmax = vx;
      if (vy < ymin) ymin = vy;
      if (vy > ymax) ymax = vy;
    }
    mask_x_min = xmin;
    mask_x_max = xmax;
    mask_y_min = ymin;
    mask_y_max = ymax;
    hasMaskBounds = true;
  }

  bool isFace(std::size_t edge) const {
    if (edge + 1 >= polygonVertices.size())
      return false;
    if (ringOffsets.size() <= 2)
      return true;
    return !std::binary_search(ringOffsets.begin(), ringOffsets.end(), edge + 1);
  }
  std::size_t previousFace(std::size_t edge) const {
    if (ringOffsets.empty())
      return (edge + polygonVertices.size() - 2) % (polygonVertices.size() - 1);
    const auto end = std::upper_bound(ringOffsets.begin(), ringOffsets.end(), edge);
    return edge == *(end - 1) ? *end - 2 : edge - 1;
  }
  std::size_t nextFace(std::size_t edge) const {
    if (ringOffsets.empty())
      return (edge + 1) % (polygonVertices.size() - 1);
    const auto end = std::upper_bound(ringOffsets.begin(), ringOffsets.end(), edge);
    return edge + 2 == *end ? *(end - 1) : edge + 1;
  }
  bool containsXY(double x, double y) const {
    const float px = static_cast<float>(x), py = static_cast<float>(y);
    if (hasMaskBounds && (px < mask_x_min || px > mask_x_max || py < mask_y_min || py > mask_y_max))
      return false;
    const auto &vertices = maskVertices.empty() ? polygonVertices : maskVertices;
    const auto &offsets = maskVertices.empty() ? ringOffsets : maskRingOffsets;
    bool inside = false;
    if (offsets.size() <= 2) {
      for (std::size_t edge = 0; edge + 1 < vertices.size(); ++edge) {
        const auto &a = vertices[edge], &b = vertices[edge + 1];
        if ((a.y_poly <= py && b.y_poly > py) || (a.y_poly > py && b.y_poly <= py)) {
          const float fraction = (py - a.y_poly) / (b.y_poly - a.y_poly);
          if (px < a.x_poly + fraction * (b.x_poly - a.x_poly))
            inside = !inside;
        }
      }
    } else {
      for (std::size_t r = 0; r + 1 < offsets.size(); ++r) {
        const std::size_t end = offsets[r + 1];
        for (std::size_t edge = offsets[r]; edge + 1 < end; ++edge) {
          const auto &a = vertices[edge], &b = vertices[edge + 1];
          if ((a.y_poly <= py && b.y_poly > py) || (a.y_poly > py && b.y_poly <= py)) {
            const float fraction = (py - a.y_poly) / (b.y_poly - a.y_poly);
            if (px < a.x_poly + fraction * (b.x_poly - a.x_poly))
              inside = !inside;
          }
        }
      }
    }
    return inside;
  }

  Building() {}

  virtual ~Building() {}

  // It would be nice if someone explained the function of each method below at the most abstract level.
  // using doxygen syntax

  /** Clear decisions that are specific to the next wind condition. */
  virtual void resetConditionState() {}
  virtual std::unique_ptr<Building> clone() const { return nullptr; }

  virtual void setPolyBuilding(WINDSGeneralData *WGD)
  {
  }

  // Need to finalize the parameters here...
  virtual void setCellFlags(WINDSGeneralData *WGD, int building_number)
  {
  }

  virtual void upwindCavity(WINDSGeneralData *WGD)
  {
  }

  virtual void polygonWake(WINDSGeneralData *WGD, int building_id)
  {
  }

  virtual void streetCanyon(WINDSGeneralData *WGD)
  {
  }

  virtual void streetCanyonModified(WINDSGeneralData *WGD)
  {
  }

  virtual void sideWall(WINDSGeneralData *WGD)
  {
  }

  virtual void rooftop(WINDSGeneralData *WGD)
  {
  }

};
