// SPDX-License-Identifier: GPL-3.0-only
#include "CanyonCirculation.h"
#include "WINDSGeneralData.h"
#include "solver/solver.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <queue>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace canyon_circulation {

void collect(Edges &edges, long face, int axis, double speed, double normal, double H, double z_edge,
             double s, double r)
{
  if (!(std::isfinite(speed) && std::isfinite(normal) && std::isfinite(r) && std::isfinite(z_edge)))
    throw std::runtime_error("canyon_vortex: nonfinite canyon input");
  if (!(H > 0 && s > 0 && std::isfinite(H) && std::isfinite(s)))
    throw std::runtime_error("canyon_vortex: canyon height and width must be positive");
  const double eta = z_edge / H;
  if (!(eta >= 0 && eta <= 1))
    throw std::runtime_error("canyon_vortex: edge above the canyon reference height");
  const double shape = eta * (1. - eta) * (1. + eta);
  const double lateral = std::max(0., 4. * r * (1. - r));
  const double size = amplitude * speed * normal;
  const double mag = std::abs(size) * std::min(H, s);
  // Largest slopes of the continuous profile: 4 M g / s across, 2 M / H in height.
  edges[2 * face + axis] = {size * lateral * std::min(H, s) * shape, 4. * mag * shape / s, mag * 2. / H, 0.};
}

namespace {

/** Largest sign-preserving potential at most the collected one that satisfies the slope bounds
 *  (factor 1). A missing neighbour imposes zero one step away, an opposing sign zero halfway; the
 *  bounds propagate as multi-source shortest paths in physical metres. Returns the edges cut. */
std::size_t limit(const qes::Domain &d, Edges &active)
{
  const long nx = d.nx(), plane = nx * d.ny();
  using Item = std::pair<double, long>;
  std::priority_queue<Item, std::vector<Item>, std::greater<Item>> queue;
  // Horizontal steps bound w, vertical steps u or v. A u loop never meets a v loop.
  const auto neighbours = [&](long key, const auto &visit) {
    const auto &edge = active.at(key);
    const int axis = key % 2, k = int((key / 2) / plane);
    const long step = axis ? nx : 1;
    for (int sign : {-1, 1}) {
      visit(key + sign * 2 * step, double(axis ? d.dy() : d.dx()), edge.slope_across, false);
      visit(key + sign * 2 * plane, double(d.dz_array[k - (sign < 0)]), edge.slope_height, true);
    }
  };
  for (auto &[key, edge] : active) {
    double value = std::abs(edge.psi);
    neighbours(key, [&](long next, double distance, double slope, bool) {
      const auto it = active.find(next);
      if (it == active.end())
        value = std::min(value, slope * distance);
      else if (std::signbit(it->second.psi) != std::signbit(edge.psi))
        value = std::min(value, 0.5 * slope * distance);
    });
    edge.limit = value;
    queue.emplace(value, key);
  }
  while (!queue.empty()) {
    const auto [value, key] = queue.top();
    queue.pop();
    const auto &edge = active.at(key);
    if (value > edge.limit)
      continue;
    neighbours(key, [&](long next, double distance, double slope, bool vertical) {
      const auto it = active.find(next);
      if (it == active.end())
        return;
      auto &other = it->second;
      if (std::signbit(edge.psi) != std::signbit(other.psi))
        return;
      const double cap = value + distance * std::max(slope, vertical ? other.slope_height : other.slope_across);
      if (cap < other.limit) {
        other.limit = cap;
        queue.emplace(cap, next);
      }
    });
  }
  std::size_t changed = 0;
  for (auto &entry : active) {
    auto &edge = entry.second;
    if (edge.limit < std::abs(edge.psi))
      ++changed;
    edge.psi = std::copysign(edge.limit, edge.psi);
  }
  return changed;
}

}  // namespace

bool flat_ground(const WINDSGeneralData &wind)
{
  return std::all_of(wind.terrain.begin(), wind.terrain.end(), [](float h) { return h == 0.f; })
         && std::all_of(wind.terrain_face_id.begin(), wind.terrain_face_id.end(), [](int k) { return k == 1; });
}

Stats apply(WINDSGeneralData &wind, const dtcc_qes::solver::PoissonOperator &op)
{
  using clock = std::chrono::steady_clock;
  const auto seconds = [](clock::time_point since) {
    return std::chrono::duration<double>(clock::now() - since).count();
  };
  auto started = clock::now();
  Edges edges;
  edges.swap(wind.canyonCirculationEdges);  // consumed whatever happens below
  Stats stats;
  if (edges.empty())
    return stats;
  if (!flat_ground(wind))
    throw std::invalid_argument("canyon_vortex and along_street_projection require flat ground");
  const auto &d = wind.domain;
  const long nx = d.nx(), ny = d.ny(), plane = nx * ny;
  const double dx = d.dx(), dy = d.dy();
  const auto &flags = wind.icellflag_initial;
  const auto open = [&](long c) { return flags[c] != 0 && flags[c] != 2; };

  // 1. Filter: a loop needs its lower partner, four fluid cells and every connecting face open
  //    in the prepared stencil, away from the ghost layers and the outer boundary.
  Edges active;
  std::set<long> cells;
  for (const auto &[key, edge] : edges) {
    if (edge.psi == 0)
      continue;
    const int axis = key % 2;
    const long f = key / 2;
    const int k = int(f / plane), i = int(f % nx), j = int((f % plane) / nx);
    if (k < 2 || k >= d.nz() - 2 || i < 1 + (axis == 0) || j < 1 + (axis == 1) || i >= nx - 2 || j >= ny - 2)
      continue;
    if (!edges.count(key - 2 * plane))
      continue;
    const long R = d.cell(i, j, k), L = d.cell(i - (axis == 0), j - (axis == 1), k);
    const long l = d.cellAdd(L, 0, 0, -1), r = d.cellAdd(R, 0, 0, -1);
    if (!open(l) || !open(r) || !open(L) || !open(R))
      continue;
    const auto a = op.stencil(l, k - 1), b = op.stencil(r, k - 1);
    const auto A = op.stencil(L, k), B = op.stencil(R, k);
    if (!(a.m && b.m && A.n && B.n))
      continue;
    if (axis ? !(a.g && b.h && A.g && B.h) : !(a.e && b.f && A.e && B.f))
      continue;
    active.emplace(key, edge);
    cells.insert({l, r, L, R});
  }
  stats.loops = active.size();
  stats.cells = cells.size();
  stats.filter_seconds = seconds(started);
  if (active.empty())
    return stats;

  // 2. Limit the potential (the 1x bound).
  started = clock::now();
  stats.limited = limit(d, active);
  stats.limit_seconds = seconds(started);
  started = clock::now();

  // 3. The discrete curl of each loop: +psi/dz below, -psi/dz above, -psi/dx on the low side and
  //    +psi/dx on the high side. Shared faces accumulate in double in key order.
  std::map<long, double> delta;
  for (const auto &[key, edge] : active) {
    const int axis = key % 2;
    const long f = key / 2;
    const int k = int(f / plane);
    delta[3 * (f - plane) + axis] += edge.psi / d.dz_array[k - 1];
    delta[3 * f + axis] -= edge.psi / d.dz_array[k];
    const double vertical = edge.psi / (axis ? dy : dx);
    delta[3 * (f - (axis ? nx : 1)) + 2] -= vertical;
    delta[3 * f + 2] += vertical;
  }
  // Round once per face and keep the increment actually stored.
  std::vector<double> vertical;
  double sum_h = 0;
  for (auto &[key, value] : delta) {
    const int axis = int(key % 3);
    float &v = (axis == 0 ? wind.u0 : axis == 1 ? wind.v0 : wind.w0)[key / 3];
    const double before = v;
    v = static_cast<float>(before + value);
    value = double(v) - before;
    if (!std::isfinite(value))
      throw std::runtime_error("canyon_vortex: nonfinite circulation velocity");
    if (axis == 2) {
      vertical.push_back(std::abs(value));
      stats.peak_vertical = std::max(stats.peak_vertical, std::abs(value));
      stats.vertical_above_2 += std::abs(value) > 2.;
    } else {
      sum_h += value * value;
      stats.peak_horizontal = std::max(stats.peak_horizontal, std::abs(value));
    }
  }
  stats.vertical_faces = vertical.size();
  stats.horizontal_faces = delta.size() - vertical.size();
  stats.rms_horizontal = stats.horizontal_faces ? std::sqrt(sum_h / stats.horizontal_faces) : 0.;
  std::sort(vertical.begin(), vertical.end());
  const auto quantile = [&](double q) {
    return vertical.empty() ? 0. : vertical[static_cast<std::size_t>(q * (vertical.size() - 1))];
  };
  stats.p99_vertical = quantile(.99);
  stats.p999_vertical = quantile(.999);

  // 4. Local conservation of the stored increment, with the prepared stencil's open areas
  //    (as solver/mass_diagnostics.h).
  const auto field = [&](long f, int axis) {
    const auto it = delta.find(3 * f + axis);
    return it == delta.end() ? 0. : it->second;
  };
  double squares = 0, volumes = 0;
  for (long c : cells) {
    const auto [i, j, k] = d.getCellIdx(c);
    const long f = d.face(i, j, k);
    const auto a = op.stencil(c, k);
    const double dz = d.dz_array[k];
    const double div = (a.e * field(f + 1, 0) - a.f * field(f, 0)) * dx
                       + (a.g * field(f + nx, 1) - a.h * field(f, 1)) * dy
                       + a.m * field(f + plane, 2) * 0.5 * (dz + d.dz_array[k + 1])
                       - a.n * field(f, 2) * 0.5 * (dz + d.dz_array[k - 1]);
    if (!std::isfinite(div))
      throw std::runtime_error("canyon_vortex: nonfinite circulation divergence");
    stats.max_divergence = std::max(stats.max_divergence, std::abs(div));
    squares += div * div * dz;
    volumes += dz;
  }
  stats.rms_divergence = volumes ? std::sqrt(squares / volumes) : 0.;
  stats.accumulate_seconds = seconds(started);
  if (stats.max_divergence > 1.e-5)
    throw std::runtime_error("canyon_vortex: circulation failed the local conservation check");
  return stats;
}

}  // namespace canyon_circulation
