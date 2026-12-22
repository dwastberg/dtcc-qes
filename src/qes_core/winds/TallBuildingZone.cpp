// SPDX-License-Identifier: GPL-3.0-only
// Tall-building zone (Parameterizations.tall_buildings; docs/tall-buildings.md).
//
// Around a building that is much taller than its neighbours the air near the ground is faster beside the
// building (corner streams) and reversed in front of it (standing vortex). The zone blends the initial field
// toward a target built from published speed ratios, after every other zone and before the projection.
// The ratios are scalar speeds, so a share of the target goes to the mean flow here and the rest is added
// as turbulence after the solve (wind_runner.cpp). Constants: TallBuildingModel (wake_model.h).
//
// - Eligibility: by the ratio of the roof height to the area-weighted mean roof height of the other
//   buildings nearby; a building without neighbours is not eligible, so isolated buildings are unchanged.
// - Reach: from the walls, cosine decay. Height: full weight near the ground, none above half the height.
// - Reach: measured from the outer ring only, so a courtyard enclosed by the tower is not in the zone.
// - Sector: the angle theta from the upwind direction about the vertex mean of the outer ring. The ratio runs from the vortex
//   value at 0 to the corner value at 90 degrees; the zone fades out between 90 and 150 degrees, so the
//   near wake is not touched. Faces a cavity wrote are skipped (wake code 3: the cavity mask; wake code 2:
//   faces next to a cavity cell, flag 4).
// - Direction: reversed on the upwind axis, tangential around the building beside it.
#include "WINDSGeneralData.h"
#include "PolyBuilding.h"
#include "PolygonRings.h"
#include "../dtcc/api/wake_model.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace {
const double kPi = 3.14159265358979323846;
using dtcc_qes::TallBuildingModel;

double interpolate(const double *x, const double *y, int n, double at)
{
  if (at <= x[0]) return y[0];
  for (int i = 1; i < n; i++)
    if (at <= x[i]) return y[i - 1] + (y[i] - y[i - 1]) * (at - x[i - 1]) / (x[i] - x[i - 1]);
  return y[n - 1];
}

double smoothstep(double t)
{
  t = std::clamp(t, 0.0, 1.0);
  return t * t * (3.0 - 2.0 * t);
}

struct Footprint
{
  std::vector<double> x, y;// flattened closed rings: each ring repeats its first vertex
  std::vector<std::size_t> ring_offsets;
  std::vector<std::size_t> outer_ring;// { 0, end of the outer ring }
  double area = 0, roof = 0, height = 0, base = 0, cx = 0, cy = 0;
  double x0 = 1e30, x1 = -1e30, y0 = 1e30, y1 = -1e30;

  double distanceSq(double px, double py) const// 0 inside
  {
    return polygon_rings::distanceSqToRings(
      x.size(), ring_offsets,
      [&](std::size_t i) { return x[i]; },
      [&](std::size_t i) { return y[i]; },
      px, py);
  }

  // Distance to the outer ring only: 0 inside it, courtyards included. The zone lies outside the building,
  // so a courtyard enclosed by the tower is not part of it.
  double outerDistance(double px, double py) const
  {
    const double d2 = polygon_rings::distanceSqToRings(
      outer_ring[1], outer_ring,
      [&](std::size_t i) { return x[i]; },
      [&](std::size_t i) { return y[i]; },
      px, py);
    return d2 > 0.0 ? std::sqrt(d2) : 0.0;
  }
};

double aabbDistanceSq(const Footprint &a, const Footprint &b)
{
  const double dx = std::max({ 0.0, a.x0 - b.x1, b.x0 - a.x1 });
  const double dy = std::max({ 0.0, a.y0 - b.y1, b.y0 - a.y1 });
  return dx * dx + dy * dy;
}
}// namespace

void WINDSGeneralData::applyTallBuildings(const std::vector<float> &inflow_u, const std::vector<float> &inflow_v)
{
  const double ratio_low = TallBuildingModel::ratio_low, ratio_high = TallBuildingModel::ratio_high;
  const double reach_factor = TallBuildingModel::reach, full_height = TallBuildingModel::full_height, top_height = TallBuildingModel::top_height;
  const double gamma = TallBuildingModel::mean_share;
  const int nx = domain.nx(), ny = domain.ny(), nz = domain.nz();
  const double dx = domain.dx(), dy = domain.dy();
  std::vector<Footprint> prints;
  prints.reserve(allBuildingsV.size());
  for (auto *building : allBuildingsV) {
    Footprint p;
    p.x.reserve(building->polygonVertices.size());
    p.y.reserve(building->polygonVertices.size());
    for (const auto &v : building->polygonVertices) {
      const double vx = v.x_poly, vy = v.y_poly;
      p.x.push_back(vx);
      p.y.push_back(vy);
      if (vx < p.x0) p.x0 = vx;
      if (vx > p.x1) p.x1 = vx;
      if (vy < p.y0) p.y0 = vy;
      if (vy > p.y1) p.y1 = vy;
    }
    if (p.x.size() < 4) continue;
    p.ring_offsets = building->ringOffsets.size() >= 2
      ? building->ringOffsets
      : std::vector<std::size_t>{ 0, p.x.size() };
    p.area = polygon_rings::footprintArea(
      p.x.size(), p.ring_offsets,
      [&](std::size_t i) { return p.x[i]; },
      [&](std::size_t i) { return p.y[i]; });
    if (!(p.area > 0.0)) continue;
    p.base = building->base_height;
    p.height = building->H;
    p.roof = p.base + p.height;
    p.outer_ring = { 0, p.ring_offsets[1] };
    // Sector origin: the vertex mean of the outer ring. PolyBuilding's reference point moves to an interior
    // point for concave and courtyard rings (it must lie in the solid); the sectors need the geometric centre.
    const std::size_t outer_vertices = p.ring_offsets[1] - 1;// the closing vertex repeats the first
    for (std::size_t i = 0; i < outer_vertices; i++) {
      p.cx += p.x[i];
      p.cy += p.y[i];
    }
    p.cx /= double(outer_vertices);
    p.cy /= double(outer_vertices);
    prints.push_back(std::move(p));
  }
  const bool has_wake = !wakeDeficitU.empty();
  tallBuildingWeight.assign(u0.size(), 0.0f);

  struct PatchSample
  {
    double w;
    double target;
  };
  std::vector<PatchSample> u_patch, v_patch;

  for (std::size_t n = 0; n < prints.size(); n++) {
    const Footprint &tower = prints[n];
    const double H = tower.roof;
    if (tower.base > 0 || H <= 0) continue;
    const double max_gap = TallBuildingModel::neighbourhood * H;
    const double max_gap_sq = max_gap * max_gap;
    double weighted = 0, total = 0;
    for (std::size_t m = 0; m < prints.size(); m++) {
      if (m == n) continue;
      const Footprint &other = prints[m];
      if (aabbDistanceSq(tower, other) > max_gap_sq) continue;
      bool near = false;
      polygon_rings::forEachRing(other.x.size(), other.ring_offsets, [&](std::size_t, std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; !near && i + 1 < end; i++) {
          if (tower.distanceSq(other.x[i], other.y[i]) <= max_gap_sq) near = true;
        }
      });
      if (!near) {
        polygon_rings::forEachRing(tower.x.size(), tower.ring_offsets, [&](std::size_t, std::size_t begin, std::size_t end) {
          for (std::size_t i = begin; !near && i + 1 < end; i++) {
            if (other.distanceSq(tower.x[i], tower.y[i]) <= max_gap_sq) near = true;
          }
        });
      }
      if (!near) continue;
      weighted += other.area * other.roof;
      total += other.area;
    }
    if (total <= 0) continue;// isolated: inactive
    const double eligibility = smoothstep((H / (weighted / total) - ratio_low) / (ratio_high - ratio_low));
    if (eligibility <= 0) continue;
    const double corner = interpolate(TallBuildingModel::corner_height, TallBuildingModel::corner_ratio, TallBuildingModel::corner_count, H);
    const double vortex = interpolate(TallBuildingModel::vortex_height, TallBuildingModel::vortex_ratio, TallBuildingModel::vortex_count, H);
    const double reach = reach_factor * H;
    // incident direction: the inflow at the reference height
    int k_ref = 1;
    for (int k = 1; k < nz - 1; k++)
      if (std::abs(domain.z[k] - TallBuildingModel::reference_height * H) < std::abs(domain.z[k_ref] - TallBuildingModel::reference_height * H)) k_ref = k;
    const double ref = std::hypot(inflow_u[k_ref], inflow_v[k_ref]);
    if (!(ref > 0)) continue;
    const double fx = inflow_u[k_ref] / ref, fy = inflow_v[k_ref] / ref;
    const int i0 = std::max(1, int((tower.x0 - reach) / dx)), i1 = std::min(nx - 2, int((tower.x1 + reach) / dx) + 1);
    const int j0 = std::max(1, int((tower.y0 - reach) / dy)), j1 = std::min(ny - 2, int((tower.y1 + reach) / dy) + 1);
    if (i0 > i1 || j0 > j1) continue;

    int k_limit = 1;
    while (k_limit < nz - 1 && domain.z[k_limit] < top_height * H) ++k_limit;
    if (k_limit <= 1) continue;

    // weight and target unit vector at a point; returns the horizontal weight (0 outside the zone)
    auto zone = [&](double px, double py, double &ratio, double &tx, double &ty) {
      const double d = tower.outerDistance(px, py);
      if (d <= 0 || d >= reach) return 0.0;
      const double rx = px - tower.cx, ry = py - tower.cy, r = std::hypot(rx, ry);
      if (!(r > 0)) return 0.0;
      const double along = rx * fx + ry * fy, cross = rx * fy - ry * fx;
      const double theta = std::atan2(std::abs(cross), -along);// 0 upwind, pi downwind
      double angular = 1.0;
      if (theta > 0.5 * kPi) {
        const double s = (theta - 0.5 * kPi) / (kPi / 3.0);
        if (s >= 1.0) return 0.0;
        const double cs = std::cos(0.5 * kPi * s);
        angular = cs * cs;
      }
      const double sine = std::sin(std::min(theta, 0.5 * kPi));
      ratio = vortex + (corner - vortex) * sine * sine;
      // tangent around the building with a downstream component; reversed flow on the upwind axis
      double px_t = -ry / r, py_t = rx / r;
      if (px_t * fx + py_t * fy < 0) { px_t = -px_t; py_t = -py_t; }
      const double blend = smoothstep(theta / (0.25 * kPi));
      tx = blend * px_t - (1.0 - blend) * fx;
      ty = blend * py_t - (1.0 - blend) * fy;
      const double norm = std::hypot(tx, ty);
      if (!(norm > 0)) return 0.0;
      tx /= norm;
      ty /= norm;
      return 0.5 * (1.0 + std::cos(kPi * d / reach)) * angular;
    };

    const int ni = i1 - i0 + 1;
    const int nj = j1 - j0 + 1;
    u_patch.resize(std::size_t(ni) * nj);
    v_patch.resize(std::size_t(ni) * nj);
#pragma omp parallel for schedule(static) if (nj > 8)
    for (int j = j0; j <= j1; j++) {
      const double y_u = (j + 0.5) * dy;
      const double y_v = j * dy;
      const std::size_t row = std::size_t(j - j0) * ni;
      for (int i = i0; i <= i1; i++) {
        double ratio = 0, tx = 0, ty = 0;
        const double wu = eligibility * zone(i * dx, y_u, ratio, tx, ty);
        u_patch[row + (i - i0)] = { wu, wu > 0.0 ? gamma * ratio * tx : 0.0 };
        const double wv = eligibility * zone((i + 0.5) * dx, y_v, ratio, tx, ty);
        v_patch[row + (i - i0)] = { wv, wv > 0.0 ? gamma * ratio * ty : 0.0 };
      }
    }

    auto solid = [&](int i, int j, int k) {
      const auto flag = icellflag[domain.cell(i, j, k)];
      return flag == 0 || flag == 2;
    };
    auto cavity = [&](int i, int j, int k) { return icellflag[domain.cell(i, j, k)] == 4; };
#pragma omp parallel for schedule(static) if (k_limit > 2)
    for (int k = 1; k < k_limit; k++) {
      const double z = domain.z[k];
      const double vertical = z <= full_height * H ? 1.0 : smoothstep((top_height * H - z) / ((top_height - full_height) * H));
      // The reference is the undisturbed approach flow at this height, also inside a dense district: the
      // published ratios are relative to it, and the corner streams bring down air from above the canopy.
      const double speed = std::hypot(inflow_u[k], inflow_v[k]);
      for (int j = j0; j <= j1; j++) {
        const std::size_t row = std::size_t(j - j0) * ni;
        const long f_row = domain.face(0, j, k);
        for (int i = i0; i <= i1; i++) {
          const PatchSample &su = u_patch[row + (i - i0)];
          const PatchSample &sv = v_patch[row + (i - i0)];
          if (!(su.w > 0.0) && !(sv.w > 0.0)) continue;
          const long f = f_row + i;
          const bool cell_solid = solid(i, j, k);
          if (cell_solid) continue;
          const bool code2_cavity_u = !has_wake && (cavity(i, j, k) || cavity(i - 1, j, k));
          const bool code2_cavity_v = !has_wake && (cavity(i, j, k) || cavity(i, j - 1, k));
          if (su.w > 0.0 && !solid(i - 1, j, k) && !(has_wake && (wakeCavity[f] & 1)) && !code2_cavity_u) {
            const double w = vertical * su.w;
            u0[f] += float(w * (su.target * speed - u0[f]));
            tallBuildingWeight[f] = std::max(tallBuildingWeight[f], float(w));
            if (has_wake) wakeDeficitU[f] *= float(1.0 - w);
          }
          if (sv.w > 0.0 && !solid(i, j - 1, k) && !(has_wake && (wakeCavity[f] & 2)) && !code2_cavity_v) {
            const double w = vertical * sv.w;
            v0[f] += float(w * (sv.target * speed - v0[f]));
            if (has_wake) wakeDeficitV[f] *= float(1.0 - w);
          }
        }
      }
    }
  }
}
