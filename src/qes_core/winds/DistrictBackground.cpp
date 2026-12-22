// SPDX-License-Identifier: GPL-3.0-only
// District background; see DistrictBackground.h and docs/district-background.md.
#include "DistrictBackground.h"
#include "WINDSGeneralData.h"
#include "Building.h"
#include "PolygonRings.h"
#include "util/QESLog.h"

#include <algorithm>
#include <cmath>

namespace district_background {
namespace {
double smoothstep(double t)
{
  t = std::clamp(t, 0.0, 1.0);
  return t * t * (3.0 - 2.0 * t);
}
}  // namespace

Field build(const WINDSGeneralData &wind)
{
  const auto &d = wind.domain;
  const double lx = (d.nx() - 1) * double(d.dx()), ly = (d.ny() - 1) * double(d.dy());
  Field f;
  f.nx = std::max(1, int(std::ceil(lx / coarse)));
  f.ny = std::max(1, int(std::ceil(ly / coarse)));
  const std::size_t cells = std::size_t(f.nx) * f.ny;
  std::vector<double> area(cells, 0.0), height_area(cells, 0.0), frontal(cells, 0.0);
  const double ex = std::cos(wind.profileDirection), ey = std::sin(wind.profileDirection);
  const double qx = -ey, qy = ex;
  for (const auto *b : wind.allBuildingsV) {
    const auto &v = b->polygonVertices;
    if (v.size() < 4) continue;
    const double a = polygon_rings::footprintArea(
      v.size(), b->ringOffsets,
      [&](std::size_t i) { return double(v[i].x_poly); },
      [&](std::size_t i) { return double(v[i].y_poly); });
    double lo = 1e30, hi = -1e30;
    polygon_rings::forEachRing(v.size(), b->ringOffsets, [&](std::size_t, std::size_t begin, std::size_t end) {
      for (std::size_t i = begin; i + 1 < end; ++i) {
        const double across = double(v[i].x_poly) * qx + double(v[i].y_poly) * qy;
        lo = std::min(lo, across), hi = std::max(hi, across);
      }
    });
    const double roof = double(b->base_height) + b->H;
    if (!(a > 0) || !(roof > 0) || !(hi >= lo)) continue;
    const int ci = std::clamp(int(b->building_cent_x / coarse), 0, f.nx - 1);
    const int cj = std::clamp(int(b->building_cent_y / coarse), 0, f.ny - 1);
    const std::size_t c = ci + std::size_t(cj) * f.nx;
    area[c] += a, height_area[c] += a * roof, frontal[c] += (hi - lo) * roof;
  }
  const int reach = int(std::ceil(radius / coarse));
  std::vector<std::pair<int, int>> disk;
  for (int dj = -reach; dj <= reach; ++dj)
    for (int di = -reach; di <= reach; ++di)
      if (std::hypot(di * coarse, dj * coarse) <= radius) disk.emplace_back(di, dj);
  f.weight.assign(cells, 0.f);
  f.height.assign(cells, 0.f);
  const double disk_area = M_PI * radius * radius;
#pragma omp parallel for schedule(static)
  for (int j = 0; j < f.ny; ++j)
    for (int i = 0; i < f.nx; ++i) {
      double a = 0, ha = 0, fr = 0;
      for (const auto &[di, dj] : disk) {
        const int ii = i + di, jj = j + dj;
        if (ii < 0 || jj < 0 || ii >= f.nx || jj >= f.ny) continue;
        const std::size_t c = ii + std::size_t(jj) * f.nx;
        a += area[c], ha += height_area[c], fr += frontal[c];
      }
      const std::size_t c = i + std::size_t(j) * f.nx;
      if (!(a > 0)) continue;
      f.height[c] = float(ha / a);
      f.weight[c] = float(smoothstep((fr / disk_area - low) / (high - low)));
    }
  f.active = std::any_of(f.weight.begin(), f.weight.end(), [](float w) { return w > 0; });
  f.approach.resize(d.nz());
  for (int k = 0; k < d.nz(); ++k) {
    const long face = d.face(0, 0, k);
    f.approach[k] = float(std::hypot(double(wind.u0[face]), double(wind.v0[face])));
  }
  return f;
}

double factor(const Field &f, const WINDSGeneralData &wind, double x, double y, int k)
{
  if (!f.active) return 1.0;
  const int ci = std::clamp(int(x / coarse), 0, f.nx - 1), cj = std::clamp(int(y / coarse), 0, f.ny - 1);
  const std::size_t c = ci + std::size_t(cj) * f.nx;
  const double w = f.weight[c], h = f.height[c];
  if (!(w > 0) || !(h > 0)) return 1.0;
  const auto &z = wind.domain.z;
  const double zb = blending * h, z0 = roughness * h, zk = z[k];
  if (!(zk < zb) || !(zk > 0)) return 1.0;
  const double ua = f.approach[k];
  if (!(ua > 0)) return 1.0;
  // the approach speed at z_b, linear in height between layer centres (physical layers 1 .. nz-2)
  const int top = int(z.size()) - 2;
  double ub = f.approach[top];
  for (int n = 1; n < top; ++n)
    if (z[n + 1] >= zb) {
      const double t = std::clamp((zb - z[n]) / (z[n + 1] - z[n]), 0.0, 1.0);
      ub = f.approach[n] + t * (f.approach[n + 1] - f.approach[n]);
      break;
    }
  const double canopy = ub * std::log1p(zk / z0) / std::log1p(zb / z0);
  return (1.0 - w) + w * canopy / ua;
}

void apply(WINDSGeneralData &wind, const Field &f)
{
  if (!f.active) return;
  const auto &d = wind.domain;
  const int nx = d.nx(), ny = d.ny();
  const double dx = d.dx(), dy = d.dy();
  long changed = 0;
#pragma omp parallel for schedule(static) reduction(+ : changed)
  for (int k = 1; k < d.nz() - 1; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const long face = d.face(i, j, k);
        const double fu = factor(f, wind, i * dx, (j + 0.5) * dy, k);
        const double fv = factor(f, wind, (i + 0.5) * dx, j * dy, k);
        if (fu != 1.0) wind.u0[face] = float(wind.u0[face] * fu), ++changed;
        if (fv != 1.0) wind.v0[face] = float(wind.v0[face] * fv);
      }
  qes::log::info() << "[QES-WINDS]\t district background: " << changed << " u faces scaled\n";
}
}  // namespace district_background
