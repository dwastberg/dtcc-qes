// Included only by the disposable comparison build. Face fluxes use QES axis order.
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <map>
#include <queue>
#include <set>

namespace dtcc_qes {
#include "smooth_edges.h"
static void apply_curl(WINDSGeneralData &data, const solver::PoissonOperator &op) {
  const auto &d = data.domain;
  const long nx = d.nx(), ny = d.ny(), plane = nx * ny;
  const double dx = d.dx(), dy = d.dy();
  std::map<long, double> delta;
  std::set<long> cells;
  long loops = 0;
  auto open = [&](long c) { return data.icellflag_initial[c] != 0 && data.icellflag_initial[c] != 2; };
  decltype(data.experimentEdges) active;
  for (const auto &[key, edge] : data.experimentEdges) {
    if (edge.psi == 0)
      continue;
    const int axis = key % 2;
    const long f = key / 2;
    const int k = f / plane, i = f % nx, j = (f % plane) / nx;
    if (k < 2 || k >= d.nz() - 2 || i < 1 + (axis == 0) || j < 1 + (axis == 1) || i >= nx - 2 ||
        j >= ny - 2)
      continue;
    if (!data.experimentEdges.count(key - 2 * plane))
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
  const char *smooth = std::getenv("QES_CURL_SMOOTH");
  const auto changed = smooth ? taper_potential(d, active, std::atof(smooth)) : 0L;
  for (const auto &[key, edge] : active) {
    const int axis = key % 2;
    const long f = key / 2;
    const int k = f / plane;
    const double psi = edge.psi;
    // One closed path through the lower and upper pair of neighbouring cells.
    // psi has units m^2/s. Divide by the local transverse length on each face.
    delta[3 * (f - plane) + axis] += psi / d.dz_array[k - 1];
    delta[3 * f + axis] -= psi / d.dz_array[k];
    const double vertical = psi / (axis ? dy : dx);
    delta[3 * (f - (axis ? nx : 1)) + 2] -= vertical;
    delta[3 * f + 2] += vertical;
    ++loops;
  }
  // Recover the actually stored float increment, including rounding on addition.
  double peak_h = 0, peak_w = 0, sum_h = 0;
  std::vector<double> vertical;
  long above2 = 0;
  for (auto &[key, value] : delta) {
    const int axis = key % 3;
    float &v = (axis == 0 ? data.u0 : axis == 1 ? data.v0 : data.w0)[key / 3];
    const double before = v;
    v = static_cast<float>(before + value);
    value = double(v) - before;
    if (!std::isfinite(value))
      throw std::runtime_error("Nonfinite curl velocity");
    double &peak = axis == 2 ? peak_w : peak_h;
    peak = std::max(peak, std::abs(value));
    if (axis == 2) {
      vertical.push_back(std::abs(value));
      if (std::abs(value) > 2.)
        ++above2;
    } else {
      sum_h += value * value;
    }
  }
  auto field = [&](long f, int axis) {
    const auto it = delta.find(3 * f + axis);
    return it == delta.end() ? 0. : it->second;
  };
  // Reconstruct flux differences independently with the prepared Poisson stencil,
  // using the same open areas as solver/mass_diagnostics.h.
  double maximum = 0, squares = 0, volumes = 0;
  for (long c : cells) {
    const auto [i, j, k] = d.getCellIdx(c);
    const long f = d.face(i, j, k);
    const auto a = op.stencil(c, k);
    const double dz = d.dz_array[k];
    const double div = (a.e * field(f + 1, 0) - a.f * field(f, 0)) * dx +
                       (a.g * field(f + nx, 1) - a.h * field(f, 1)) * dy +
                       a.m * field(f + plane, 2) * 0.5 * (dz + d.dz_array[k + 1]) -
                       a.n * field(f, 2) * 0.5 * (dz + d.dz_array[k - 1]);
    if (!std::isfinite(div))
      throw std::runtime_error("Nonfinite curl divergence");
    maximum = std::max(maximum, std::abs(div));
    squares += div * div * dz;
    volumes += dz;
  }
  if (const char *path = std::getenv("QES_CURL_AUDIT")) {
    std::sort(vertical.begin(), vertical.end());
    auto quantile = [&](double q) {
      return vertical.empty() ? 0. : vertical[static_cast<size_t>(q * (vertical.size() - 1))];
    };
    const auto count_h = delta.size() - vertical.size();
    std::ofstream out(path);
    out << std::setprecision(16) << loops << " " << cells.size() << " " << maximum << " "
        << (volumes ? std::sqrt(squares / volumes) : 0.) << " " << peak_h << " " << peak_w << " "
        << changed << " " << vertical.size() << " " << above2 << " " << quantile(.99) << " "
        << quantile(.999) << " " << (count_h ? std::sqrt(sum_h / count_h) : 0.) << "\n";
    if (!out)
      throw std::runtime_error("Cannot save curl audit");
  }
  if (maximum > 1.e-5)
    throw std::runtime_error("Curl failed local conservation test");
}
} // namespace dtcc_qes
