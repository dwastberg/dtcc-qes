// SPDX-License-Identifier: GPL-3.0-only
// Shear-layer diffusion of the parameterized perturbation; see EdgeDiffusion.h and
// docs/edge-diffusion.md.
#include "EdgeDiffusion.h"
#include "WINDSGeneralData.h"
#include "util/QESLog.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <utility>

namespace edge_diffusion {
namespace {
constexpr float infinite = std::numeric_limits<float>::infinity();

// One face type (u or v) of a layer: which faces take part, their width and how far each can
// reach across (+q, -q) and along (+e, -e) the wind before a solid or the domain edge.
struct Faces
{
  std::vector<unsigned char> ok, keep_across;
  std::vector<float> sigma;
  std::array<std::vector<float>, 4> reach;
};

// Whether a box of a w x h grid holds any marked entry, in constant time (a summed-area table).
class BoxAny
{
public:
  template <class Marked> void build(int width, int height, Marked marked)
  {
    w = width, h = height;
    const std::size_t stride = std::size_t(w) + 1;
    sum.assign(stride * (h + 1), 0);
#pragma omp parallel for schedule(static)
    for (int j = 0; j < h; ++j) {
      int *row = &sum[(j + 1) * stride];
      int run = 0;
      for (int i = 0; i < w; ++i) row[i + 1] = run += marked(i, j) ? 1 : 0;
    }
    constexpr int block = 64;  // columns per task, so that each task walks rows contiguously
#pragma omp parallel for schedule(static)
    for (int first = 1; first <= w; first += block)
      for (int j = 1; j <= h; ++j)
        for (int i = first; i < std::min(first + block, w + 1); ++i) sum[j * stride + i] += sum[(j - 1) * stride + i];
  }
  // Any marked entry with i0 <= i <= i1 and j0 <= j <= j1, clamped to the grid.
  bool any(int i0, int j0, int i1, int j1) const
  {
    i0 = std::max(i0, 0), j0 = std::max(j0, 0), i1 = std::min(i1, w - 1), j1 = std::min(j1, h - 1);
    if (i0 > i1 || j0 > j1) return false;
    const std::size_t stride = std::size_t(w) + 1;
    const auto at = [&](int i, int j) { return sum[j * stride + i]; };
    return at(i1 + 1, j1 + 1) - at(i0, j1 + 1) - at(i1 + 1, j0) + at(i0, j0) != 0;
  }

private:
  int w = 0, h = 0;
  std::vector<int> sum;
};

// Everything that depends only on the solid mask of a layer and the wind direction, so that
// layers between two roof heights share it.
struct Band
{
  std::vector<unsigned char> solid;     // cells
  std::vector<unsigned char> far_wake;  // cells flagged 5, when the far wake is kept
  double ex = 0, ey = 0;
  bool valid = false;
  Faces u, v;
};

class Layer
{
public:
  Layer(const WINDSGeneralData &wind, double rate, double floor_cells)
      : d(wind.domain), nx(d.nx()), ny(d.ny()), cx(nx - 1), cy(ny - 1), dx(d.dx()), dy(d.dy()),
        h(0.5 * std::min(dx, dy)), rate(rate), floor_cells(floor_cells)
  {
  }

  // Kernel samples: every quarter sigma (at least every half cell) out to 3 sigma, so at most
  // max_samples per side.
  static constexpr int max_samples = 12;
  // The same exp as in pass, at run time: a compiler folding exp of a constant may round
  // differently from the library.
  static inline const std::array<double, max_samples> quarter_weights = [] {
    std::array<double, max_samples> t{};
    volatile double quarter = 0.25;
    for (int m = 1; m <= max_samples; ++m) {
      const double r = quarter * m;
      t[m - 1] = std::exp(-0.5 * r * r);
    }
    return t;
  }();
  std::pair<double, int> stencil(double sigma) const
  {
    const double step = std::max(h, sigma / 4);
    return {step, std::min(int(std::ceil(3 * sigma / step - 1e-9)), max_samples)};
  }

  bool solid(const Band &b, int i, int j) const { return b.solid[i + std::size_t(j) * cx]; }
  bool inside(int i, int j) const { return i >= 0 && j >= 0 && i < cx && j < cy; }
  bool solid_at(const Band &b, double x, double y) const
  {
    if (x < 0 || y < 0) return false;
    const int i = int(x / dx), j = int(y / dy);
    return inside(i, j) && solid(b, i, j);
  }

  // Distance from (x, y) along the unit vector (ux, uy) to the first solid cell or the
  // domain edge, at most limit. Exact grid traversal; a step through a cell corner counts as
  // blocked when either side cell is solid, so a diagonal wall does not leak.
  double free_run(const Band &b, double x, double y, double ux, double uy, double limit) const
  {
    const double nudge = 1e-6 * std::min(dx, dy);
    int i = int(std::floor((x + nudge * ux) / dx)), j = int(std::floor((y + nudge * uy) / dy));
    if (!inside(i, j) || solid(b, i, j)) return 0;
    const int si = ux > 0 ? 1 : -1, sj = uy > 0 ? 1 : -1;
    const double tiny = 1e-12;
    double tx = std::fabs(ux) < tiny ? infinite : ((ux > 0 ? i + 1 : i) * dx - x) / ux;
    double ty = std::fabs(uy) < tiny ? infinite : ((uy > 0 ? j + 1 : j) * dy - y) / uy;
    const double step_x = std::fabs(ux) < tiny ? infinite : dx / std::fabs(ux);
    const double step_y = std::fabs(uy) < tiny ? infinite : dy / std::fabs(uy);
    for (;;) {
      const double t = std::min(tx, ty);
      if (t >= limit) return limit;
      if (std::fabs(tx - ty) <= 1e-9 * (dx + dy)) {
        if (!inside(i + si, j) || !inside(i, j + sj) || solid(b, i + si, j) || solid(b, i, j + sj)) return t;
        i += si, j += sj, tx += step_x, ty += step_y;
      } else if (tx < ty) {
        i += si, tx += step_x;
      } else {
        j += sj, ty += step_y;
      }
      if (!inside(i, j) || solid(b, i, j)) return t;
    }
  }

  // sigma per cell: rate times the age s of the youngest shear layer at the cell. A layer
  // leaving a solid spreads across the wind at tan(alpha) = 2 rate (its +-2 sigma edge), so it
  // reaches a point xi along and eta across the wind from the solid at the age
  // max(xi, |eta| / tan(alpha)); s is the smallest such age over all solids, looking
  // upstream and, for the upwind cavity, downstream. Beside a wall parallel to the wind this
  // gives sigma = d / 2 at distance d. The front is swept on a wind-aligned lattice whose
  // rows are h / tan(alpha) apart: one lateral node per row, and one row of age per lateral
  // node within a row.
  std::vector<float> cell_sigma(const Band &b) const
  {
    const double tana = 2 * rate, hx = h / tana;
    const double qx = -b.ey, qy = b.ex;
    const double lx = cx * dx, ly = cy * dy, xc = 0.5 * lx, yc = 0.5 * ly;
    const double radius = 0.5 * std::hypot(lx, ly) + 2 * h;
    const int lateral = int(std::ceil(2 * radius / h)) + 1;
    const int rows = int(std::ceil(2 * radius / hx)) + 2;
    const int sub = int(std::ceil(hx / h));
    // Both sweeps, looking upstream (sx = 1) and downstream (sx = -1), side by side.
    constexpr std::array<double, 2> directions{1.0, -1.0};
    const std::size_t nodes = std::size_t(rows) * lateral;
    std::vector<float> sigma(std::size_t(cx) * cy, infinite);
    std::array<std::vector<float>, 2> age{std::vector<float>(nodes), std::vector<float>(nodes)};
    std::array<std::vector<float>, 2> hit{std::vector<float>(nodes), std::vector<float>(nodes)};
    const auto solid_lattice = [&](double sx, double xi, double eta) {
      return solid_at(b, xc + sx * xi * b.ex + eta * qx, yc + sx * xi * b.ey + eta * qy);
    };
    const auto upstream = [&](const std::vector<float> &a, int n, int t) {
      float up = a[std::size_t(n) * lateral + t];
      if (t > 0) up = std::min(up, a[std::size_t(n) * lateral + t - 1]);
      if (t + 1 < lateral) up = std::min(up, a[std::size_t(n) * lateral + t + 1]);
      return double(up);
    };
    // The solid lookups do not depend on the age, so they are done for every node at once;
    // hit is the age at the row end when the segment from the previous row meets a solid,
    // else negative. Only the cheap recurrence from row to row stays serial (one thread per
    // sweep): a parallel region per row costs more than a row's work.
#pragma omp parallel for collapse(2) schedule(dynamic)
    for (int k = 0; k < 2; ++k)
      for (int n = 1; n < rows; ++n) {
        const double sx = directions[k], previous = -radius + (n - 1) * hx, row = previous + hx;
        for (int t = 0; t < lateral; ++t) {
          const double eta = -radius + t * h;
          double last = 0;
          bool found = false;
          for (int m = 1; m <= sub; ++m) {
            const double xi = previous + std::min(m * h, hx);
            if (solid_lattice(sx, xi, eta)) last = xi, found = true;
          }
          hit[k][std::size_t(n) * lateral + t] = found ? float(row - last) : -1.0f;
        }
      }
#pragma omp parallel for schedule(static, 1)
    for (int k = 0; k < 2; ++k) {
      std::vector<float> &ages = age[k];
      std::fill(ages.begin(), ages.begin() + lateral, float(max_fetch));
      for (int n = 1; n < rows; ++n) {
        const float *found = &hit[k][std::size_t(n) * lateral];
        float *a = &ages[std::size_t(n) * lateral];
        for (int t = 0; t < lateral; ++t)
          a[t] = found[t] >= 0 ? found[t] : float(std::min(max_fetch, hx + upstream(ages, n - 1, t)));
        for (int t = 1; t < lateral; ++t) a[t] = std::min(a[t], float(a[t - 1] + hx));
        for (int t = lateral - 2; t >= 0; --t) a[t] = std::min(a[t], float(a[t + 1] + hx));
      }
    }
#pragma omp parallel for schedule(static)
    for (int j = 0; j < cy; ++j)
      for (int i = 0; i < cx; ++i) {
        const std::size_t c = i + std::size_t(j) * cx;
        if (solid(b, i, j)) {
          sigma[c] = 0;
          continue;
        }
        for (int k = 0; k < 2; ++k) {
          const double sx = directions[k];
          const double x = (i + 0.5) * dx - xc, y = (j + 0.5) * dy - yc;
          const double xi = sx * (x * b.ex + y * b.ey), eta = x * qx + y * qy;
          const int n = std::clamp(int(std::floor((xi + radius) / hx)), 0, rows - 1);
          const int t = std::clamp(int(std::lround((eta + radius) / h)), 0, lateral - 1);
          const double row = -radius + n * hx;
          double last = 0;
          bool found = false;
          for (double z = row + h; z < xi; z += h)
            if (solid_lattice(sx, z, eta)) last = z, found = true;
          const double s = found ? xi - last : (xi - row) + upstream(age[k], n, t);
          sigma[c] = std::min(sigma[c], float(rate * std::min(s, max_fetch)));
        }
      }
    return sigma;
  }

  // previous: the solid mask the band was last built from, for the same wind direction, or
  // null. A face keeps its reaches when its sigma is unchanged and no cell within its longest
  // run (plus the cells beside a diagonal step) changed: free_run would visit the same cells.
  void build(Band &b, const std::vector<unsigned char> *previous) const
  {
    const auto sigma = cell_sigma(b);
    const double qx = -b.ey, qy = b.ex;
    const std::array<std::array<double, 2>, 4> directions{{{qx, qy}, {-qx, -qy}, {b.ex, b.ey}, {-b.ex, -b.ey}}};
    const double lowest = floor_cells * std::min(dx, dy), skip = min_sigma_cells * std::min(dx, dy);
    BoxAny changed;
    if (previous) changed.build(cx, cy, [&](int i, int j) {
      const std::size_t c = i + std::size_t(j) * cx;
      return (*previous)[c] != b.solid[c];
    });
    for (const bool is_u : {true, false}) {
      Faces &f = is_u ? b.u : b.v;
      const std::size_t n = std::size_t(nx) * ny;
      Faces old;
      const bool reuse = previous && f.sigma.size() == n;
      if (reuse) std::swap(old, f);
      f.ok.assign(n, 0);
      f.keep_across.assign(n, 0);
      f.sigma.assign(n, 0);
      for (auto &r : f.reach) r.assign(n, 0);
#pragma omp parallel for schedule(dynamic, 8)
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
          const std::size_t p = i + std::size_t(j) * nx;
          const bool ok = is_u ? (i >= 1 && i <= cx - 1 && j < cy && !solid(b, i - 1, j) && !solid(b, i, j))
                               : (j >= 1 && j <= cy - 1 && i < cx && !solid(b, i, j - 1) && !solid(b, i, j));
          if (!ok) continue;
          f.ok[p] = 1;
          const std::size_t c1 = is_u ? (i - 1) + std::size_t(j) * cx : i + std::size_t(j - 1) * cx;
          f.keep_across[p] = !b.far_wake.empty() && b.far_wake[c1] && b.far_wake[i + std::size_t(j) * cx];
          const float s1 = is_u ? sigma[(i - 1) + std::size_t(j) * cx] : sigma[i + std::size_t(j - 1) * cx];
          const double s = std::max(double(std::min(s1, sigma[i + std::size_t(j) * cx])), lowest);
          if (s < skip) continue;
          f.sigma[p] = float(s);
          // Look past the farthest sample, so that an unobstructed run is never taken for a wall.
          const auto [step, samples] = stencil(s);
          const double limit = samples * step + h;
          if (reuse && old.sigma[p] == f.sigma[p]) {
            const int ri = int(std::ceil(limit / dx)) + 2, rj = int(std::ceil(limit / dy)) + 2;
            if (!changed.any(i - ri, j - rj, i + ri, j + rj)) {
              for (int r = 0; r < 4; ++r) f.reach[r][p] = old.reach[r][p];
              continue;
            }
          }
          const double x = is_u ? i * dx : (i + 0.5) * dx, y = is_u ? (j + 0.5) * dy : j * dy;
          for (int r = 0; r < 4; ++r)
            f.reach[r][p] = float(free_run(b, x, y, directions[r][0], directions[r][1], limit));
        }
    }
    b.valid = true;
  }

  // One directional Gaussian pass (axis 0 across, 1 along the wind) from src into dst.
  void pass(const Band &b, const Faces &f, bool is_u, int axis, const std::vector<float> &src,
            std::vector<float> &dst) const
  {
    const double ux = axis == 0 ? -b.ey : b.ex, uy = axis == 0 ? b.ex : b.ey;
    const auto sample = [&](double x, double y, double &out) {
      const double fi = is_u ? x / dx : x / dx - 0.5, fj = is_u ? y / dy - 0.5 : y / dy;
      const int i0 = int(std::floor(fi)), j0 = int(std::floor(fj));
      const double ax = fi - i0, ay = fj - j0;
      double sum = 0, weight = 0;
      for (int bj = 0; bj < 2; ++bj)
        for (int bi = 0; bi < 2; ++bi) {
          const int ii = i0 + bi, jj = j0 + bj;
          if (ii < 0 || jj < 0 || ii >= nx || jj >= ny) continue;
          const std::size_t p = ii + std::size_t(jj) * nx;
          if (!f.ok[p]) continue;
          const double w = (bi ? ax : 1 - ax) * (bj ? ay : 1 - ay);
          sum += w * src[p], weight += w;
        }
      if (weight <= 1e-9) return false;
      out = sum / weight;
      return true;
    };
    // Most of a layer is unperturbed. Where every value a face can sample is +0 the result is
    // +0 too, the value it already has; -0 counts as nonzero, so this holds bit for bit.
    BoxAny nonzero;
    nonzero.build(nx, ny, [&](int i, int j) {
      const float v = src[i + std::size_t(j) * nx];
      return v != 0 || std::signbit(v);
    });
#pragma omp parallel for schedule(dynamic, 8)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const std::size_t p = i + std::size_t(j) * nx;
        dst[p] = src[p];
        const double sigma = f.sigma[p];
        if (!f.ok[p] || sigma <= 0 || (axis == 0 && f.keep_across[p])) continue;
        const double x = is_u ? i * dx : (i + 0.5) * dx, y = is_u ? (j + 0.5) * dy : j * dy;
        const auto [step, samples] = stencil(sigma);
        // Samples lie within samples * step of the face, and each reads the four faces around it.
        const int ri = int(std::ceil(samples * step / dx)) + 2, rj = int(std::ceil(samples * step / dy)) + 2;
        if (!nonzero.any(i - ri, j - rj, i + ri, j + rj)) continue;
        double sum = src[p], weight = 1;
        // The weight of sample m depends only on sigma and m, so both sides share it: each is
        // computed the first time either side reaches it.
        std::array<double, max_samples> w;
        int known = 0;
        // No flux through solids or the domain edge: a sample beyond the free run is taken
        // at its mirror image in the wall (the image method), not dropped.
        for (int side = 0; side < 2; ++side) {
          const double sign = side == 0 ? 1 : -1, reach = f.reach[2 * axis + side][p];
          for (int m = 1; m <= samples; ++m) {
            const double offset = m * step, at = offset < reach ? offset : 2 * reach - offset;
            double value;
            if (at < 0 || !sample(x + sign * at * ux, y + sign * at * uy, value)) break;
            if (m > known) {
              // With step = sigma / 4 the ratio is usually exactly m / 4, whose weight is tabled.
              const double r = offset / sigma;
              w[m - 1] = r == 0.25 * m ? quarter_weights[m - 1] : std::exp(-0.5 * r * r);
              known = m;
            }
            sum += w[m - 1] * value, weight += w[m - 1];
          }
        }
        dst[p] = float(sum / weight);
      }
  }

  const qes::Domain &d;
  const int nx, ny, cx, cy;
  const double dx, dy, h, rate, floor_cells;
};
}  // namespace

Inflow capture(const WINDSGeneralData &wind)
{
  const auto &d = wind.domain;
  Inflow inflow;
  inflow.layer_u.resize(d.nz());
  inflow.layer_v.resize(d.nz());
  bool uniform = true;
  for (int k = 0; k < d.nz() && uniform; ++k) {
    const float u = wind.u0[d.face(0, 0, k)], v = wind.v0[d.face(0, 0, k)];
    inflow.layer_u[k] = u, inflow.layer_v[k] = v;
    for (int j = 0; j < d.ny() && uniform; ++j)
      for (int i = 0; i < d.nx(); ++i) {
        const long f = d.face(i, j, k);
        if (wind.u0[f] != u || wind.v0[f] != v) {
          uniform = false;
          break;
        }
      }
  }
  if (!uniform) inflow.u = wind.u0, inflow.v = wind.v0;
  return inflow;
}

double apply(WINDSGeneralData &wind, const Inflow &inflow, double rate, double floor_cells, bool keep_far_wake)
{
  const auto started = std::chrono::steady_clock::now();
  if (!(rate > 0)) return 0;
  const Layer layer(wind, rate, floor_cells);
  const auto &d = wind.domain;
  const int nx = layer.nx, ny = layer.ny, cx = layer.cx, cy = layer.cy;
  const bool whole = !inflow.u.empty();
  const std::size_t plane = std::size_t(nx) * ny;
  std::vector<float> du(plane), dv(plane), tu(plane), tv(plane);
  std::vector<float> base_u(plane), base_v(plane);
  Band band, next;
  int layers = 0, bands = 0;
  for (int k = 1; k <= d.nz() - 2; ++k) {
    bool perturbed = false;
#pragma omp parallel for schedule(static) reduction(|| : perturbed)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const std::size_t p = i + std::size_t(j) * nx;
        const long f = d.face(i, j, k);
        base_u[p] = whole ? inflow.u[f] : inflow.layer_u[k];
        base_v[p] = whole ? inflow.v[f] : inflow.layer_v[k];
        du[p] = wind.u0[f] - base_u[p];
        dv[p] = wind.v0[f] - base_v[p];
        perturbed = perturbed || du[p] != 0 || dv[p] != 0;
      }
    if (!perturbed) continue;
    ++layers;

    // The wind direction of this layer's inflow; the profile direction when it is calm.
    double ex = std::cos(wind.profileDirection), ey = std::sin(wind.profileDirection);
    if (!whole && (inflow.layer_u[k] != 0 || inflow.layer_v[k] != 0)) {
      const double speed = std::hypot(double(inflow.layer_u[k]), double(inflow.layer_v[k]));
      ex = inflow.layer_u[k] / speed, ey = inflow.layer_v[k] / speed;
    }
    next.solid.resize(std::size_t(cx) * cy);
    next.far_wake.assign(keep_far_wake ? std::size_t(cx) * cy : 0, 0);
#pragma omp parallel for schedule(static)
    for (int j = 0; j < cy; ++j)
      for (int i = 0; i < cx; ++i) {
        const int flag = wind.icellflag[d.cell(i, j, k)];
        next.solid[i + std::size_t(j) * cx] = flag == 0 || flag == 2;
        if (keep_far_wake) next.far_wake[i + std::size_t(j) * cx] = flag == 5;
      }
    if (!band.valid || band.solid != next.solid || band.far_wake != next.far_wake || band.ex != ex || band.ey != ey) {
      // Reaches and widths depend on the solids and the direction only: an unchanged direction
      // lets build keep those that no changed cell can affect.
      const bool same_direction = band.valid && band.ex == ex && band.ey == ey;
      std::swap(band.solid, next.solid);
      std::swap(band.far_wake, next.far_wake);
      band.ex = ex, band.ey = ey;
      layer.build(band, same_direction ? &next.solid : nullptr);
      ++bands;
    }

    layer.pass(band, band.u, true, 0, du, tu);
    layer.pass(band, band.u, true, 1, tu, du);
    layer.pass(band, band.v, false, 0, dv, tv);
    layer.pass(band, band.v, false, 1, tv, dv);
#pragma omp parallel for schedule(static)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const std::size_t p = i + std::size_t(j) * nx;
        const long f = d.face(i, j, k);
        // Faces with no width are left bit-for-bit as the zones wrote them.
        if (band.u.sigma[p] > 0) wind.u0[f] = base_u[p] + du[p];
        if (band.v.sigma[p] > 0) wind.v0[f] = base_v[p] + dv[p];
      }
  }
  const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  qes::log::info() << "[QES-WINDS]\t edge diffusion: " << layers << " layers, " << bands << " bands, "
                   << seconds << " s\n";
  return seconds;
}
}  // namespace edge_diffusion
