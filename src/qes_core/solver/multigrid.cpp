// SPDX-License-Identifier: GPL-3.0-only
#include "multigrid.h"
#include "mass_diagnostics.h"
#include "util/QESException.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace dtcc_qes::solver {
namespace {

double steady_now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

template<class Real>
static inline double spmv0_interior8_dot(const Real *__restrict__ x,
                                         Real *__restrict__ y,
                                         const Real *__restrict__ xn,
                                         const Real *__restrict__ xs,
                                         const Real *__restrict__ xu,
                                         const Real *__restrict__ xd,
                                         Real diag, Real kx, Real ky, Real ku, Real kd) {
  double acc = 0.0;
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#elif defined(__GNUC__)
#pragma GCC ivdep
#endif
  for (int u = 0; u < 8; ++u) {
    const Real yu = diag * x[u]
                    - (kx * (x[u + 1] + x[u - 1])
                       + ky * (xn[u] + xs[u])
                       + ku * xu[u] + kd * xd[u]);
    y[u] = yu;
    acc += double(x[u]) * double(yu);
  }
  return acc;
}

#if (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__)) && !defined(__AVX2__)
#define DTCC_QES_HAS_AVX2_DISPATCH 1

static inline bool cpu_supports_avx2() {
  static const bool supported = (__builtin_cpu_supports("avx2") != 0);
  return supported;
}

template<class Real>
__attribute__((noinline, target("avx2")))
static int spmv0_interior8_dot_run_avx2(int ix, int nx,
                                        const std::uint8_t *__restrict__ mnr,
                                        const Real *__restrict__ xr,
                                        Real *__restrict__ yr,
                                        const Real *__restrict__ xn,
                                        const Real *__restrict__ xs,
                                        const Real *__restrict__ xu,
                                        const Real *__restrict__ xd,
                                        Real diag, Real kx, Real ky, Real ku, Real kd,
                                        double &row_dot) {
  double acc = row_dot;
  for (; ix + 8 <= nx; ix += 8) {
    std::uint64_t m8;
    std::memcpy(&m8, mnr + ix, 8);
    if (m8 != 0x3F3F3F3F3F3F3F3FULL) break;
    const Real *__restrict__ x = xr + ix;
    Real *__restrict__ y = yr + ix;
    const Real *__restrict__ xni = xn + ix;
    const Real *__restrict__ xsi = xs + ix;
    const Real *__restrict__ xui = xu + ix;
    const Real *__restrict__ xdi = xd + ix;
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#elif defined(__GNUC__)
#pragma GCC ivdep
#endif
    for (int u = 0; u < 8; ++u) {
      const Real yu = diag * x[u]
                      - (kx * (x[u + 1] + x[u - 1])
                         + ky * (xni[u] + xsi[u])
                         + ku * xui[u] + kd * xdi[u]);
      y[u] = yu;
      acc += double(x[u]) * double(yu);
    }
  }
  row_dot = acc;
  return ix;
}
#endif

template<class Real>
static inline void smooth0_interior4(Real *__restrict__ x,
                                     const Real *__restrict__ b,
                                     const Real *__restrict__ xn,
                                     const Real *__restrict__ xs,
                                     const Real *__restrict__ xu,
                                     const Real *__restrict__ xd,
                                     Real id63, Real kx, Real ky, Real ku, Real kd) {
  for (int u = 0; u < 8; u += 2) {
    x[u] = id63 * (b[u]
                   + kx * (x[u + 1] + x[u - 1])
                   + ky * (xn[u] + xs[u])
                   + ku * xu[u] + kd * xd[u]);
  }
}

template<class Real>
static inline double smooth0_interior4_dot(Real *__restrict__ x,
                                           const Real *__restrict__ b,
                                           const Real *__restrict__ xn,
                                           const Real *__restrict__ xs,
                                           const Real *__restrict__ xu,
                                           const Real *__restrict__ xd,
                                           Real id63, Real kx, Real ky, Real ku, Real kd) {
  double acc = 0.0;
  for (int u = 0; u < 8; u += 2) {
    const Real bu = b[u];
    const Real xv = id63 * (bu
                            + kx * (x[u + 1] + x[u - 1])
                            + ky * (xn[u] + xs[u])
                            + ku * xu[u] + kd * xd[u]);
    x[u] = xv;
    acc += double(bu) * double(xv);
  }
  return acc;
}

// Sums are taken per row of `row_length` values and added in row order by the
// caller (ordered_row_sum), so they do not depend on the thread team or schedule.
template<class Real>
static inline void axpy_dot_update(std::size_t rows, std::size_t row_length, Real *__restrict__ x,
                                   Real *__restrict__ r, const Real *__restrict__ p,
                                   const Real *__restrict__ ap, Real alpha, double *row_partials,
                                   double &max_p_abs) {
  double mp = 0.0;
#pragma omp parallel for schedule(static) reduction(max : mp)
  for (std::size_t row = 0; row < rows; ++row) {
    double rn2 = 0.0;
    for (std::size_t i = row * row_length, end = i + row_length; i < end; ++i) {
      const Real pi = p[i];
      x[i] += alpha * pi;
      const Real ri = r[i] - alpha * ap[i];
      r[i] = ri;
      const double rd = double(ri);
      rn2 += rd * rd;
      const double pa = std::abs(double(pi));
      if (pa > mp) mp = pa;
    }
    row_partials[row] = rn2;
  }
  max_p_abs = mp;
}

} // namespace

template<class Real>
MGCGSolver<Real>::MGCGSolver(const PoissonOperator &op, const std::vector<int> &solid_flags)
    : operator_(op), domain_(op.domain) {
  if (solid_flags.size() != std::size_t(domain_.numCellCentered()))
    throw qes::InputError("MGCG solid flags length mismatch");
  build_hierarchy(solid_flags);
  allocate_iterates();
}

template<class Real>
std::size_t MGCGSolver<Real>::workspace_bytes() const {
  std::size_t bytes = (mask_full_.capacity() + mask_nbr_.capacity()) * sizeof(std::uint8_t);
  bytes += (kx_.capacity() + ky_.capacity() + ku_.capacity() + kd_.capacity()
            + diag_tbl_.capacity() + inv_diag_tbl_.capacity() + dz_scale_.capacity()
            + fe_.capacity() + fn_.capacity() + fu_.capacity() + fdiag_.capacity() + finv_diag_.capacity()
            + x_.capacity() + r_.capacity() + p_.capacity() + z_ap_.capacity()) * sizeof(Real);
  bytes += row_partials_.capacity() * sizeof(double);
  for (const auto &lv : coarse_) {
    bytes += (lv.ce.capacity() + lv.cn.capacity() + lv.cu.capacity()
              + lv.diag.capacity() + lv.inv_diag.capacity()
              + lv.b.capacity() + lv.x.capacity()) * sizeof(Real);
  }
  return bytes;
}

template<class Real>
double MGCGSolver<Real>::ordered_row_sum() const {
  double sum = 0.0;
  for (const double v : row_partials_) sum += v;
  return sum;
}

template<class Real>
void MGCGSolver<Real>::build_hierarchy(const std::vector<int> &solid_flags) {
  const int cx = domain_.nx() - 1;
  const int cy = domain_.ny() - 1;
  const int cz = domain_.nz() - 1;
  nx0_ = std::max(0, cx - 2);
  ny0_ = std::max(0, cy - 2);
  nz0_ = std::max(0, cz - 2);
  const std::size_t n0 = std::size_t(nx0_) * ny0_ * nz0_;
  const std::size_t plane0 = std::size_t(nx0_) * ny0_;
  pad0_ = std::max<std::size_t>(plane0, 1);

  if (n0 == 0) return;

  row_partials_.assign(std::size_t(ny0_) * nz0_, 0.0);

  const double dx = double(domain_.dx());
  const double dy = double(domain_.dy());
  const double inv_dx2 = 1.0 / (dx * dx);
  const double inv_dy2 = 1.0 / (dy * dy);

  dz_scale_.resize(nz0_);
  std::vector<double> dz_l(nz0_);
  for (int iz = 0; iz < nz0_; ++iz) {
    const double dz = double(domain_.dz_array[iz + 1]);
    dz_scale_[iz] = Real(dz);
    dz_l[iz] = dz;
  }

  // Active interior fluid mask: true iff cell is fluid and has nonzero diagonal.
  std::vector<std::uint8_t> active(n0, 0);
  for (int iz = 0; iz < nz0_; ++iz) {
    const int k = iz + 1;
    for (int iy = 0; iy < ny0_; ++iy) {
      const int j = iy + 1;
      for (int ix = 0; ix < nx0_; ++ix) {
        const int i = ix + 1;
        const int fl = solid_flags[domain_.cell(i, j, k)];
        if (fl != 0 && fl != 2) {
          active[(std::size_t(iz) * ny0_ + iy) * nx0_ + ix] = 1;
        }
      }
    }
  }

  compact_fine_ = operator_.compact();

  // Build level-0 operator representation.
  // Temporary fine conductances/dirichlet for Galerkin coarsening to level 1 (avoided on compact?
  // No, computing level 1 directly from mask_full_/mask_nbr_ is even faster and uses zero extra RAM!).
  if (compact_fine_) {
    kx_.resize(nz0_);
    ky_.resize(nz0_);
    ku_.resize(nz0_);
    kd_.resize(nz0_);
    diag_tbl_.resize(std::size_t(nz0_) * 64);
    inv_diag_tbl_.resize(std::size_t(nz0_) * 64);
    for (int iz = 0; iz < nz0_; ++iz) {
      const int k = iz + 1;
      const double dzk = double(domain_.dz_array[k]);
      const double kx = dzk * inv_dx2;
      const double ky = dzk * inv_dy2;
      const double ku = 1.0 / (0.5 * (dzk + double(domain_.dz_array[k + 1])));
      const double kd = (iz > 0) ? (1.0 / (0.5 * (dzk + double(domain_.dz_array[k - 1])))) : 0.0;
      kx_[iz] = Real(kx);
      ky_[iz] = Real(ky);
      ku_[iz] = Real(ku);
      kd_[iz] = Real(kd);
      for (unsigned m = 0; m < 64; ++m) {
        const double d = ((m & 1u) ? kx : 0.0) + ((m & 2u) ? kx : 0.0)
                         + ((m & 4u) ? ky : 0.0) + ((m & 8u) ? ky : 0.0)
                         + ((m & 16u) ? ku : 0.0) + ((m & 32u) ? kd : 0.0);
        diag_tbl_[std::size_t(iz) * 64 + m] = Real(d);
        inv_diag_tbl_[std::size_t(iz) * 64 + m] = (d > 0.0) ? Real(1.0 / d) : Real(0);
      }
    }

    mask_full_.assign(n0, 0);
    mask_nbr_.assign(n0, 0);

#pragma omp parallel for collapse(2) schedule(static)
    for (int iz = 0; iz < nz0_; ++iz) {
      for (int iy = 0; iy < ny0_; ++iy) {
        const int k = iz + 1;
        const int j = iy + 1;
        for (int ix = 0; ix < nx0_; ++ix) {
          const std::size_t idx = (std::size_t(iz) * ny0_ + iy) * nx0_ + ix;
          if (!active[idx]) continue;
          const int i = ix + 1;
          const std::size_t c = domain_.cell(i, j, k);
          const Stencil a = operator_.stencil<true>(c, k);
          std::uint8_t mf = 0;
          std::uint8_t mn = 0;
          if (a.e > 0.0f) {
            if (ix + 1 < nx0_) {
              if (active[idx + 1]) { mf |= 1u; mn |= 1u; }
            } else {
              mf |= 1u; // Open east Dirichlet boundary
            }
          }
          if (a.f > 0.0f) {
            if (ix > 0) {
              if (active[idx - 1]) { mf |= 2u; mn |= 2u; }
            } else {
              mf |= 2u; // Open west Dirichlet boundary
            }
          }
          if (a.g > 0.0f) {
            if (iy + 1 < ny0_) {
              if (active[idx + nx0_]) { mf |= 4u; mn |= 4u; }
            } else {
              mf |= 4u; // Open north Dirichlet boundary
            }
          }
          if (a.h > 0.0f) {
            if (iy > 0) {
              if (active[idx - nx0_]) { mf |= 8u; mn |= 8u; }
            } else {
              mf |= 8u; // Open south Dirichlet boundary
            }
          }
          if (a.m > 0.0f) {
            if (iz + 1 < nz0_) {
              if (active[idx + plane0]) { mf |= 16u; mn |= 16u; }
            } else {
              mf |= 16u; // Open top Dirichlet boundary
            }
          }
          // Ground layer (iz == 0) has Neumann mirror lambda[k=0] == lambda[k=1], so n_eff = 0.
          if (iz > 0 && a.n > 0.0f && active[idx - plane0]) {
            mf |= 32u;
            mn |= 32u;
          }
          mask_full_[idx] = mf;
          mask_nbr_[idx] = mn;
        }
      }
    }
  } else {
    fe_.assign(n0, Real(0));
    fn_.assign(n0, Real(0));
    fu_.assign(n0, Real(0));
    fdiag_.assign(n0, Real(0));
    finv_diag_.assign(n0, Real(0));

    // Symmetrized explicit face conductances.
    for (int iz = 0; iz < nz0_; ++iz) {
      const int k = iz + 1;
      const double dzk = double(domain_.dz_array[k]);
      const double dzu = double(domain_.dz_array[k + 1]);
      for (int iy = 0; iy < ny0_; ++iy) {
        const int j = iy + 1;
        for (int ix = 0; ix < nx0_; ++ix) {
          const std::size_t idx = (std::size_t(iz) * ny0_ + iy) * nx0_ + ix;
          if (!active[idx]) continue;
          const int i = ix + 1;
          const Stencil a = operator_.stencil<false>(domain_.cell(i, j, k), k);
          if (ix + 1 < nx0_ && active[idx + 1]) {
            const Stencil ae = operator_.stencil<false>(domain_.cell(i + 1, j, k), k);
            fe_[idx] = Real(0.5 * dzk * (double(a.e) + double(ae.f)));
          }
          if (iy + 1 < ny0_ && active[idx + nx0_]) {
            const Stencil an = operator_.stencil<false>(domain_.cell(i, j + 1, k), k);
            fn_[idx] = Real(0.5 * dzk * (double(a.g) + double(an.h)));
          }
          if (iz + 1 < nz0_ && active[idx + plane0]) {
            const Stencil au = operator_.stencil<false>(domain_.cell(i, j, k + 1), k + 1);
            fu_[idx] = Real(0.5 * (dzk * double(a.m) + dzu * double(au.n)));
          }
        }
      }
    }
    for (int iz = 0; iz < nz0_; ++iz) {
      const int k = iz + 1;
      const double dzk = double(domain_.dz_array[k]);
      for (int iy = 0; iy < ny0_; ++iy) {
        const int j = iy + 1;
        for (int ix = 0; ix < nx0_; ++ix) {
          const std::size_t idx = (std::size_t(iz) * ny0_ + iy) * nx0_ + ix;
          if (!active[idx]) continue;
          const int i = ix + 1;
          const Stencil a = operator_.stencil<false>(domain_.cell(i, j, k), k);
          double dir = 0.0;
          if (ix == 0) dir += dzk * double(a.f);
          if (ix == nx0_ - 1) dir += dzk * double(a.e);
          if (iy == 0) dir += dzk * double(a.h);
          if (iy == ny0_ - 1) dir += dzk * double(a.g);
          if (iz == nz0_ - 1) dir += dzk * double(a.m);
          const double d = dir
                           + double(fe_[idx]) + (ix > 0 ? double(fe_[idx - 1]) : 0.0)
                           + double(fn_[idx]) + (iy > 0 ? double(fn_[idx - nx0_]) : 0.0)
                           + double(fu_[idx]) + (iz > 0 ? double(fu_[idx - plane0]) : 0.0);
          fdiag_[idx] = Real(d);
          finv_diag_[idx] = (d > 0.0) ? Real(1.0 / d) : Real(0);
        }
      }
    }
  }

  // Build Galerkin coarse levels with anisotropy-aware semi-coarsening.
  coarse_.clear();
  double cur_dx = dx;
  double cur_dy = dy;
  int cur_nx = nx0_, cur_ny = ny0_, cur_nz = nz0_;
  std::vector<double> cur_dz = dz_l;

  auto median_dz = [](const std::vector<double> &v) -> double {
    if (v.empty()) return 1.0;
    std::vector<double> tmp = v;
    std::nth_element(tmp.begin(), tmp.begin() + tmp.size() / 2, tmp.end());
    return tmp[tmp.size() / 2];
  };

  while (std::max({cur_nx, cur_ny, cur_nz}) > 8 && std::size_t(cur_nx) * cur_ny * cur_nz > 512) {
    const double dz_med = median_dz(cur_dz);
    const double dh = 0.5 * (cur_dx + cur_dy);
    int sx = (cur_nx > 2) ? 2 : 1;
    int sy = (cur_ny > 2) ? 2 : 1;
    int sz = (cur_nz > 2) ? 2 : 1;

    // Anisotropy-aware semi-coarsening: avoid coarsening weak-coupling directions first.
    if (dh > 2.2 * dz_med && cur_nz > 4) {
      sx = 1;
      sy = 1;
      sz = 2;
    } else if (dz_med > 2.2 * dh && (cur_nx > 4 || cur_ny > 4)) {
      sx = (cur_nx > 2) ? 2 : 1;
      sy = (cur_ny > 2) ? 2 : 1;
      sz = 1;
    }

    const int next_nx = (cur_nx + sx - 1) / sx;
    const int next_ny = (cur_ny + sy - 1) / sy;
    const int next_nz = (cur_nz + sz - 1) / sz;
    if (next_nx == cur_nx && next_ny == cur_ny && next_nz == cur_nz) break;

    CoarseLevel lv;
    lv.nx = next_nx;
    lv.ny = next_ny;
    lv.nz = next_nz;
    lv.sx = sx;
    lv.sy = sy;
    lv.sz = sz;
    const std::size_t nc = std::size_t(next_nx) * next_ny * next_nz;
    const std::size_t plane_c = std::size_t(next_nx) * next_ny;
    lv.pad = std::max<std::size_t>(plane_c, 1);
    lv.ce.assign(nc, Real(0));
    lv.cn.assign(nc, Real(0));
    lv.cu.assign(nc, Real(0));
    lv.diag.assign(nc, Real(0));
    lv.inv_diag.assign(nc, Real(0));

    std::vector<double> next_dz(next_nz, 0.0);
    for (int cz_i = 0; cz_i < next_nz; ++cz_i) {
      const int fz0 = cz_i * sz, fz1 = std::min(fz0 + sz, cur_nz);
      for (int fz = fz0; fz < fz1; ++fz) next_dz[cz_i] += cur_dz[fz];
    }

    std::vector<double> dir_c(nc, 0.0);

    if (coarse_.empty()) {
      // Exact Galerkin coarsening A_c = P^T A_f P from fine level 0 -> coarse_[0].
      const std::size_t pf = plane0;
#pragma omp parallel for collapse(2) schedule(static)
      for (int cz_i = 0; cz_i < next_nz; ++cz_i) {
        for (int cy_i = 0; cy_i < next_ny; ++cy_i) {
          const int fz0 = cz_i * sz, fz1 = std::min(fz0 + sz, cur_nz);
          const int fy0 = cy_i * sy, fy1 = std::min(fy0 + sy, cur_ny);
          for (int cx_i = 0; cx_i < next_nx; ++cx_i) {
            const int fx0 = cx_i * sx, fx1 = std::min(fx0 + sx, cur_nx);
            double sum_e = 0.0, sum_n = 0.0, sum_u = 0.0, sum_dir = 0.0;
            for (int fz = fz0; fz < fz1; ++fz) {
              const double kxv = compact_fine_ ? double(kx_[fz]) : 0.0;
              const double kyv = compact_fine_ ? double(ky_[fz]) : 0.0;
              const double kuv = compact_fine_ ? double(ku_[fz]) : 0.0;
              for (int fy = fy0; fy < fy1; ++fy) {
                for (int fx = fx0; fx < fx1; ++fx) {
                  const std::size_t fidx = (std::size_t(fz) * cur_ny + fy) * cur_nx + fx;
                  if (compact_fine_) {
                    const std::uint8_t mf = mask_full_[fidx];
                    if (mf == 0) continue;
                    const std::uint8_t mn = mask_nbr_[fidx];
                    // Dirichlet faces are bits present in mf but not in mn.
                    const std::uint8_t md = mf ^ mn;
                    if (md) {
                      if (md & 1u) sum_dir += kxv;
                      if (md & 2u) sum_dir += kxv;
                      if (md & 4u) sum_dir += kyv;
                      if (md & 8u) sum_dir += kyv;
                      if (md & 16u) sum_dir += kuv;
                    }
                    if (fx == fx1 - 1 && (mn & 1u)) sum_e += kxv;
                    if (fy == fy1 - 1 && (mn & 4u)) sum_n += kyv;
                    if (fz == fz1 - 1 && (mn & 16u)) sum_u += kuv;
                  } else {
                    if (finv_diag_[fidx] == Real(0)) continue;
                    const double fe = double(fe_[fidx]);
                    const double fw = (fx > 0) ? double(fe_[fidx - 1]) : 0.0;
                    const double fn = double(fn_[fidx]);
                    const double fs = (fy > 0) ? double(fn_[fidx - cur_nx]) : 0.0;
                    const double fu = double(fu_[fidx]);
                    const double fd = (fz > 0) ? double(fu_[fidx - pf]) : 0.0;
                    const double dir_f = std::max(0.0, double(fdiag_[fidx]) - (fe + fw + fn + fs + fu + fd));
                    sum_dir += dir_f;
                    if (fx == fx1 - 1) sum_e += fe;
                    if (fy == fy1 - 1) sum_n += fn;
                    if (fz == fz1 - 1) sum_u += fu;
                  }
                }
              }
            }
            const std::size_t cidx = (std::size_t(cz_i) * next_ny + cy_i) * next_nx + cx_i;
            lv.ce[cidx] = Real(sum_e);
            lv.cn[cidx] = Real(sum_n);
            lv.cu[cidx] = Real(sum_u);
            dir_c[cidx] = sum_dir;
          }
        }
      }
    } else {
      // Exact Galerkin coarsening from coarse_.back() -> lv.
      const auto &prev = coarse_.back();
      const std::size_t pf = std::size_t(prev.nx) * prev.ny;
#pragma omp parallel for collapse(2) schedule(static) if(nc >= 4096)
      for (int cz_i = 0; cz_i < next_nz; ++cz_i) {
        for (int cy_i = 0; cy_i < next_ny; ++cy_i) {
          const int fz0 = cz_i * sz, fz1 = std::min(fz0 + sz, prev.nz);
          const int fy0 = cy_i * sy, fy1 = std::min(fy0 + sy, prev.ny);
          for (int cx_i = 0; cx_i < next_nx; ++cx_i) {
            const int fx0 = cx_i * sx, fx1 = std::min(fx0 + sx, prev.nx);
            double sum_e = 0.0, sum_n = 0.0, sum_u = 0.0, sum_dir = 0.0;
            for (int fz = fz0; fz < fz1; ++fz) {
              for (int fy = fy0; fy < fy1; ++fy) {
                for (int fx = fx0; fx < fx1; ++fx) {
                  const std::size_t fidx = (std::size_t(fz) * prev.ny + fy) * prev.nx + fx;
                  if (prev.inv_diag[fidx] == Real(0)) continue;
                  const double fe = double(prev.ce[fidx]);
                  const double fw = (fx > 0) ? double(prev.ce[fidx - 1]) : 0.0;
                  const double fn = double(prev.cn[fidx]);
                  const double fs = (fy > 0) ? double(prev.cn[fidx - prev.nx]) : 0.0;
                  const double fu = double(prev.cu[fidx]);
                  const double fd = (fz > 0) ? double(prev.cu[fidx - pf]) : 0.0;
                  const double dir_f = std::max(0.0, double(prev.diag[fidx]) - (fe + fw + fn + fs + fu + fd));
                  sum_dir += dir_f;
                  if (fx == fx1 - 1) sum_e += fe;
                  if (fy == fy1 - 1) sum_n += fn;
                  if (fz == fz1 - 1) sum_u += fu;
                }
              }
            }
            const std::size_t cidx = (std::size_t(cz_i) * next_ny + cy_i) * next_nx + cx_i;
            lv.ce[cidx] = Real(sum_e);
            lv.cn[cidx] = Real(sum_n);
            lv.cu[cidx] = Real(sum_u);
            dir_c[cidx] = sum_dir;
          }
        }
      }
      // prev.diag is only needed to build the next coarser level's Dirichlet terms.
      std::vector<Real>().swap(coarse_.back().diag);
    }

    // Finalize exact Galerkin coarse diagonals from symmetric face conductances + Dirichlet terms.
#pragma omp parallel for collapse(2) schedule(static) if(nc >= 4096)
    for (int cz_i = 0; cz_i < next_nz; ++cz_i) {
      for (int cy_i = 0; cy_i < next_ny; ++cy_i) {
        for (int cx_i = 0; cx_i < next_nx; ++cx_i) {
          const std::size_t cidx = (std::size_t(cz_i) * next_ny + cy_i) * next_nx + cx_i;
          const double d = dir_c[cidx]
                           + double(lv.ce[cidx]) + (cx_i > 0 ? double(lv.ce[cidx - 1]) : 0.0)
                           + double(lv.cn[cidx]) + (cy_i > 0 ? double(lv.cn[cidx - next_nx]) : 0.0)
                           + double(lv.cu[cidx]) + (cz_i > 0 ? double(lv.cu[cidx - plane_c]) : 0.0);
          lv.diag[cidx] = Real(d);
          lv.inv_diag[cidx] = (d > 0.0) ? Real(1.0 / d) : Real(0);
        }
      }
    }

    cur_dx *= sx;
    cur_dy *= sy;
    cur_dz.swap(next_dz);
    cur_nx = next_nx;
    cur_ny = next_ny;
    cur_nz = next_nz;
    coarse_.push_back(std::move(lv));
  }
  if (!coarse_.empty()) std::vector<Real>().swap(coarse_.back().diag);
}

// Per-solve vectors: the fine PCG iterates and the coarse right-hand sides and
// corrections. Zero, as after construction; every solve also leaves zeros wherever
// it does not write (inactive cells, halos), so a fresh allocation and a reused
// one hold the same values when a solve starts.
template<class Real>
void MGCGSolver<Real>::allocate_iterates() {
  const std::size_t n0 = std::size_t(nx0_) * ny0_ * nz0_;
  if (n0 > 0 && x_.empty()) {
    x_.assign(n0 + 2 * pad0_, Real(0));
    r_.assign(n0 + 2 * pad0_, Real(0));
    p_.assign(n0 + 2 * pad0_, Real(0));
    z_ap_.assign(n0 + 2 * pad0_, Real(0));
  }
  for (auto &lv : coarse_) {
    const std::size_t nc = std::size_t(lv.nx) * lv.ny * lv.nz;
    if (lv.b.empty()) lv.b.assign(nc + 2 * lv.pad, Real(0));
    if (lv.x.empty()) lv.x.assign(nc + 2 * lv.pad, Real(0));
  }
  resources_.set_bytes(workspace_bytes());
}

template<class Real>
void MGCGSolver<Real>::release_iterates(bool keep_x) {
  if (!keep_x) std::vector<Real>().swap(x_);
  std::vector<Real>().swap(r_);
  std::vector<Real>().swap(p_);
  std::vector<Real>().swap(z_ap_);
  for (auto &lv : coarse_) {
    std::vector<Real>().swap(lv.b);
    std::vector<Real>().swap(lv.x);
  }
  resources_.set_bytes(workspace_bytes());
}

template<class Real>
double MGCGSolver<Real>::apply_A0_dot(const Real *x_in, Real *y_out) const {
  const int nx = nx0_, ny = ny0_, nz = nz0_;
  const std::size_t plane = std::size_t(nx) * ny;
  if (compact_fine_) {
    const std::uint8_t *mf = mask_full_.data();
    const std::uint8_t *mn = mask_nbr_.data();
    const Real *dtbl = diag_tbl_.data();
#ifdef DTCC_QES_HAS_AVX2_DISPATCH
    const bool use_avx2 = cpu_supports_avx2();
#endif
#pragma omp parallel for collapse(2) schedule(guided, 4)
    for (int iz = 0; iz < nz; ++iz) {
      for (int iy = 0; iy < ny; ++iy) {
        const Real kx = kx_[iz], ky = ky_[iz], ku = ku_[iz], kd = kd_[iz];
        const Real *dt = dtbl + std::size_t(iz) * 64;
        const Real d63 = dt[63];
        const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
        const Real *xr = x_in + row;
        const Real *xn = xr + nx;
        const Real *xs = xr - nx;
        const Real *xu = xr + plane;
        const Real *xd = xr - plane;
        Real *yr = y_out + row;
        const std::uint8_t *mnr = mn + row;
        const std::uint8_t *mfr = mf + row;
        double row_dot = 0.0;
        int ix = 0;
        while (ix + 8 <= nx) {
          std::uint64_t m8;
          std::memcpy(&m8, mnr + ix, 8);
          if (m8 == 0x3F3F3F3F3F3F3F3FULL) {
#ifdef DTCC_QES_HAS_AVX2_DISPATCH
            if (use_avx2) {
              ix = spmv0_interior8_dot_run_avx2(ix, nx, mnr, xr, yr, xn, xs, xu, xd, d63, kx, ky, ku, kd, row_dot);
              continue;
            }
#endif
            row_dot += spmv0_interior8_dot(xr + ix, yr + ix, xn + ix, xs + ix, xu + ix, xd + ix, d63, kx, ky, ku, kd);
            ix += 8;
          } else {
            for (int u = 0; u < 8; ++u) {
              const int i = ix + u;
              const std::uint8_t fmask = mfr[i];
              if (fmask == 0) { yr[i] = Real(0); continue; }
              const std::uint8_t nmask = mnr[i];
              Real sum = Real(0);
              if (nmask & 1u) sum += kx * xr[i + 1];
              if (nmask & 2u) sum += kx * xr[i - 1];
              if (nmask & 4u) sum += ky * xn[i];
              if (nmask & 8u) sum += ky * xs[i];
              if (nmask & 16u) sum += ku * xu[i];
              if (nmask & 32u) sum += kd * xd[i];
              const Real yv = dt[fmask] * xr[i] - sum;
              yr[i] = yv;
              row_dot += double(xr[i]) * double(yv);
            }
            ix += 8;
          }
        }
        for (; ix < nx; ++ix) {
          const std::uint8_t fmask = mfr[ix];
          if (fmask == 0) { yr[ix] = Real(0); continue; }
          const std::uint8_t nmask = mnr[ix];
          Real sum = Real(0);
          if (nmask & 1u) sum += kx * xr[ix + 1];
          if (nmask & 2u) sum += kx * xr[ix - 1];
          if (nmask & 4u) sum += ky * xn[ix];
          if (nmask & 8u) sum += ky * xs[ix];
          if (nmask & 16u) sum += ku * xu[ix];
          if (nmask & 32u) sum += kd * xd[ix];
          const Real yv = dt[fmask] * xr[ix] - sum;
          yr[ix] = yv;
          row_dot += double(xr[ix]) * double(yv);
        }
        row_partials_[std::size_t(iz) * ny + iy] = row_dot;
      }
    }
  } else {
#pragma omp parallel for collapse(2) schedule(guided, 4)
    for (int iz = 0; iz < nz; ++iz) {
      for (int iy = 0; iy < ny; ++iy) {
        const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
        double row_dot = 0.0;
        for (int ix = 0; ix < nx; ++ix) {
          const std::size_t idx = row + ix;
          if (finv_diag_[idx] == Real(0)) { y_out[idx] = Real(0); continue; }
          Real sum = fe_[idx] * x_in[idx + 1]
                     + (ix > 0 ? fe_[idx - 1] * x_in[idx - 1] : Real(0))
                     + fn_[idx] * x_in[idx + nx]
                     + (iy > 0 ? fn_[idx - nx] * x_in[idx - nx] : Real(0))
                     + fu_[idx] * x_in[idx + plane]
                     + (iz > 0 ? fu_[idx - plane] * x_in[idx - plane] : Real(0));
          const Real yv = fdiag_[idx] * x_in[idx] - sum;
          y_out[idx] = yv;
          row_dot += double(x_in[idx]) * double(yv);
        }
        row_partials_[std::size_t(iz) * ny + iy] = row_dot;
      }
    }
  }
  return ordered_row_sum();
}

template<class Real>
void MGCGSolver<Real>::smooth0(int color, const Real *b_in, Real *x_io) const {
  const int nx = nx0_, ny = ny0_, nz = nz0_;
  const std::size_t plane = std::size_t(nx) * ny;
  if (compact_fine_) {
    const std::uint8_t *mf = mask_full_.data();
    const std::uint8_t *mn = mask_nbr_.data();
    const Real *idtbl = inv_diag_tbl_.data();
#pragma omp parallel for collapse(2) schedule(guided, 4)
    for (int iz = 0; iz < nz; ++iz) {
      for (int iy = 0; iy < ny; ++iy) {
        const Real kx = kx_[iz], ky = ky_[iz], ku = ku_[iz], kd = kd_[iz];
        const Real *idt = idtbl + std::size_t(iz) * 64;
        const Real id63 = idt[63];
        const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
        Real *xr = x_io + row;
        const Real *br = b_in + row;
        const Real *xn = xr + nx;
        const Real *xs = xr - nx;
        const Real *xu = xr + plane;
        const Real *xd = xr - plane;
        const std::uint8_t *mnr = mn + row;
        const std::uint8_t *mfr = mf + row;
        int ix = (iy + iz + color) & 1;
        for (; ix + 8 <= nx; ix += 8) {
          std::uint64_t m8;
          std::memcpy(&m8, mnr + ix, 8);
          if (m8 == 0x3F3F3F3F3F3F3F3FULL) {
            smooth0_interior4(xr + ix, br + ix, xn + ix, xs + ix, xu + ix, xd + ix, id63, kx, ky, ku, kd);
          } else {
            for (int u = 0; u < 8; u += 2) {
              const int i = ix + u;
              const std::uint8_t nmask = mnr[i];
              if (nmask == 63) {
                xr[i] = id63 * (br[i]
                                + kx * (xr[i + 1] + xr[i - 1])
                                + ky * (xn[i] + xs[i])
                                + ku * xu[i] + kd * xd[i]);
              } else {
                const std::uint8_t fmask = mfr[i];
                if (fmask == 0) continue;
                Real sum = br[i];
                if (nmask & 1u) sum += kx * xr[i + 1];
                if (nmask & 2u) sum += kx * xr[i - 1];
                if (nmask & 4u) sum += ky * xn[i];
                if (nmask & 8u) sum += ky * xs[i];
                if (nmask & 16u) sum += ku * xu[i];
                if (nmask & 32u) sum += kd * xd[i];
                xr[i] = idt[fmask] * sum;
              }
            }
          }
        }
        for (; ix < nx; ix += 2) {
          const std::uint8_t nmask = mnr[ix];
          if (nmask == 63) {
            xr[ix] = id63 * (br[ix]
                             + kx * (xr[ix + 1] + xr[ix - 1])
                             + ky * (xn[ix] + xs[ix])
                             + ku * xu[ix] + kd * xd[ix]);
          } else {
            const std::uint8_t fmask = mfr[ix];
            if (fmask == 0) continue;
            Real sum = br[ix];
            if (nmask & 1u) sum += kx * xr[ix + 1];
            if (nmask & 2u) sum += kx * xr[ix - 1];
            if (nmask & 4u) sum += ky * xn[ix];
            if (nmask & 8u) sum += ky * xs[ix];
            if (nmask & 16u) sum += ku * xu[ix];
            if (nmask & 32u) sum += kd * xd[ix];
            xr[ix] = idt[fmask] * sum;
          }
        }
      }
    }
  } else {
#pragma omp parallel for collapse(2) schedule(guided, 4)
    for (int iz = 0; iz < nz; ++iz) {
      for (int iy = 0; iy < ny; ++iy) {
        const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
        const int ix0 = (iy + iz + color) & 1;
        // Guard the +x/+y/+z loads: past a row or plane end the next cell can
        // have this colour and be written by another thread, so even a load
        // multiplied by a zero coefficient is a data race. Selecting the value
        // (not the product) keeps the multiply-add shape and its contraction.
        const bool has_n = iy + 1 < ny, has_u = iz + 1 < nz;
        for (int ix = ix0; ix < nx; ix += 2) {
          const std::size_t idx = row + ix;
          const Real id = finv_diag_[idx];
          if (id == Real(0)) continue;
          const Real sum = b_in[idx]
                           + fe_[idx] * (ix + 1 < nx ? x_io[idx + 1] : Real(0))
                           + (ix > 0 ? fe_[idx - 1] * x_io[idx - 1] : Real(0))
                           + fn_[idx] * (has_n ? x_io[idx + nx] : Real(0))
                           + (iy > 0 ? fn_[idx - nx] * x_io[idx - nx] : Real(0))
                           + fu_[idx] * (has_u ? x_io[idx + plane] : Real(0))
                           + (iz > 0 ? fu_[idx - plane] * x_io[idx - plane] : Real(0));
          x_io[idx] = id * sum;
        }
      }
    }
  }
}

template<class Real>
double MGCGSolver<Real>::smooth0_dot(int color, const Real *b_in, Real *x_io) const {
  const int nx = nx0_, ny = ny0_, nz = nz0_;
  const std::size_t plane = std::size_t(nx) * ny;
  if (compact_fine_) {
    const std::uint8_t *mf = mask_full_.data();
    const std::uint8_t *mn = mask_nbr_.data();
    const Real *idtbl = inv_diag_tbl_.data();
#pragma omp parallel for collapse(2) schedule(guided, 4)
    for (int iz = 0; iz < nz; ++iz) {
      for (int iy = 0; iy < ny; ++iy) {
        const Real kx = kx_[iz], ky = ky_[iz], ku = ku_[iz], kd = kd_[iz];
        const Real *idt = idtbl + std::size_t(iz) * 64;
        const Real id63 = idt[63];
        const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
        Real *xr = x_io + row;
        const Real *br = b_in + row;
        const Real *xn = xr + nx;
        const Real *xs = xr - nx;
        const Real *xu = xr + plane;
        const Real *xd = xr - plane;
        const std::uint8_t *mnr = mn + row;
        const std::uint8_t *mfr = mf + row;
        double row_dot = 0.0;
        int ix = (iy + iz + color) & 1;
        for (; ix + 8 <= nx; ix += 8) {
          std::uint64_t m8;
          std::memcpy(&m8, mnr + ix, 8);
          if (m8 == 0x3F3F3F3F3F3F3F3FULL) {
            row_dot += smooth0_interior4_dot(xr + ix, br + ix, xn + ix, xs + ix, xu + ix, xd + ix, id63, kx, ky, ku, kd);
          } else {
            for (int u = 0; u < 8; u += 2) {
              const int i = ix + u;
              const std::uint8_t nmask = mnr[i];
              if (nmask == 63) {
                const Real xv = id63 * (br[i]
                                        + kx * (xr[i + 1] + xr[i - 1])
                                        + ky * (xn[i] + xs[i])
                                        + ku * xu[i] + kd * xd[i]);
                xr[i] = xv;
                row_dot += double(br[i]) * double(xv);
              } else {
                const std::uint8_t fmask = mfr[i];
                if (fmask == 0) continue;
                Real sum = br[i];
                if (nmask & 1u) sum += kx * xr[i + 1];
                if (nmask & 2u) sum += kx * xr[i - 1];
                if (nmask & 4u) sum += ky * xn[i];
                if (nmask & 8u) sum += ky * xs[i];
                if (nmask & 16u) sum += ku * xu[i];
                if (nmask & 32u) sum += kd * xd[i];
                const Real xv = idt[fmask] * sum;
                xr[i] = xv;
                row_dot += double(br[i]) * double(xv);
              }
            }
          }
        }
        for (; ix < nx; ix += 2) {
          const std::uint8_t nmask = mnr[ix];
          if (nmask == 63) {
            const Real xv = id63 * (br[ix]
                                    + kx * (xr[ix + 1] + xr[ix - 1])
                                    + ky * (xn[ix] + xs[ix])
                                    + ku * xu[ix] + kd * xd[ix]);
            xr[ix] = xv;
            row_dot += double(br[ix]) * double(xv);
          } else {
            const std::uint8_t fmask = mfr[ix];
            if (fmask == 0) continue;
            Real sum = br[ix];
            if (nmask & 1u) sum += kx * xr[ix + 1];
            if (nmask & 2u) sum += kx * xr[ix - 1];
            if (nmask & 4u) sum += ky * xn[ix];
            if (nmask & 8u) sum += ky * xs[ix];
            if (nmask & 16u) sum += ku * xu[ix];
            if (nmask & 32u) sum += kd * xd[ix];
            const Real xv = idt[fmask] * sum;
            xr[ix] = xv;
            row_dot += double(br[ix]) * double(xv);
          }
        }
        row_partials_[std::size_t(iz) * ny + iy] = row_dot;
      }
    }
  } else {
#pragma omp parallel for collapse(2) schedule(guided, 4)
    for (int iz = 0; iz < nz; ++iz) {
      for (int iy = 0; iy < ny; ++iy) {
        const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
        const int ix0 = (iy + iz + color) & 1;
        const bool has_n = iy + 1 < ny, has_u = iz + 1 < nz; // see smooth0
        double row_dot = 0.0;
        for (int ix = ix0; ix < nx; ix += 2) {
          const std::size_t idx = row + ix;
          const Real id = finv_diag_[idx];
          if (id == Real(0)) continue;
          const Real sum = b_in[idx]
                           + fe_[idx] * (ix + 1 < nx ? x_io[idx + 1] : Real(0))
                           + (ix > 0 ? fe_[idx - 1] * x_io[idx - 1] : Real(0))
                           + fn_[idx] * (has_n ? x_io[idx + nx] : Real(0))
                           + (iy > 0 ? fn_[idx - nx] * x_io[idx - nx] : Real(0))
                           + fu_[idx] * (has_u ? x_io[idx + plane] : Real(0))
                           + (iz > 0 ? fu_[idx - plane] * x_io[idx - plane] : Real(0));
          const Real xv = id * sum;
          x_io[idx] = xv;
          row_dot += double(b_in[idx]) * double(xv);
        }
        row_partials_[std::size_t(iz) * ny + iy] = row_dot;
      }
    }
  }
  return ordered_row_sum();
}

template<class Real>
void MGCGSolver<Real>::smooth_coarse(int l, int color, const Real *b_in, Real *x_io) const {
  const auto &lv = coarse_[l];
  const int nx = lv.nx, ny = lv.ny, nz = lv.nz;
  const std::size_t plane = std::size_t(nx) * ny;
  const std::size_t n = plane * nz;
  const Real *ce = lv.ce.data();
  const Real *cn = lv.cn.data();
  const Real *cu = lv.cu.data();
  const Real *id = lv.inv_diag.data();
#pragma omp parallel for collapse(2) schedule(static) if(n >= 16384)
  for (int iz = 0; iz < nz; ++iz) {
    for (int iy = 0; iy < ny; ++iy) {
      const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
      const int ix0 = (iy + iz + color) & 1;
      const bool has_n = iy + 1 < ny, has_u = iz + 1 < nz; // see smooth0
      for (int ix = ix0; ix < nx; ix += 2) {
        const std::size_t idx = row + ix;
        const Real invd = id[idx];
        if (invd == Real(0)) continue;
        const Real sum = b_in[idx]
                         + ce[idx] * (ix + 1 < nx ? x_io[idx + 1] : Real(0))
                         + (ix > 0 ? ce[idx - 1] * x_io[idx - 1] : Real(0))
                         + cn[idx] * (has_n ? x_io[idx + nx] : Real(0))
                         + (iy > 0 ? cn[idx - nx] * x_io[idx - nx] : Real(0))
                         + cu[idx] * (has_u ? x_io[idx + plane] : Real(0))
                         + (iz > 0 ? cu[idx - plane] * x_io[idx - plane] : Real(0));
        x_io[idx] = invd * sum;
      }
    }
  }
}

// Fused residual + restriction from fine level 0 to coarse_[0] immediately after
// 1 Red->Black pre-smoothing sweep from zero initial guess:
// - On Black cells: residual is identically 0.
// - On Red cells: since D_R x_R = b_R, residual is identically C * x_B!
template<class Real>
void MGCGSolver<Real>::restrict_from_fine(const Real *x_fine, Real *b_coarse) const {
  const auto &lv = coarse_[0];
  const int cnx = lv.nx, cny = lv.ny, cnz = lv.nz;
  const int sx = lv.sx, sy = lv.sy, sz = lv.sz;
  const int fnx = nx0_, fny = ny0_, fnz = nz0_;
  const std::size_t fplane = std::size_t(fnx) * fny;

  if (compact_fine_) {
    const std::uint8_t *mn = mask_nbr_.data();
#pragma omp parallel for collapse(2) schedule(guided, 4)
    for (int cz_i = 0; cz_i < cnz; ++cz_i) {
      for (int cy_i = 0; cy_i < cny; ++cy_i) {
        const int fz0 = cz_i * sz, fz1 = std::min(fz0 + sz, fnz);
        const int fy0 = cy_i * sy, fy1 = std::min(fy0 + sy, fny);
        for (int cx_i = 0; cx_i < cnx; ++cx_i) {
          const int fx0 = cx_i * sx, fx1 = std::min(fx0 + sx, fnx);
          Real sum_r = Real(0);
          for (int fz = fz0; fz < fz1; ++fz) {
            const Real kx = kx_[fz], ky = ky_[fz], ku = ku_[fz], kd = kd_[fz];
            for (int fy = fy0; fy < fy1; ++fy) {
              const std::size_t row = std::size_t(fz) * fplane + std::size_t(fy) * fnx;
              for (int fx = fx0; fx < fx1; ++fx) {
                if (((fx + fy + fz) & 1) != 0) continue; // Only Red cells have nonzero residual.
                const std::size_t fidx = row + fx;
                const std::uint8_t nmask = mn[fidx];
                if (nmask == 63) {
                  sum_r += kx * (x_fine[fidx + 1] + x_fine[fidx - 1])
                           + ky * (x_fine[fidx + fnx] + x_fine[fidx - fnx])
                           + ku * x_fine[fidx + fplane] + kd * x_fine[fidx - fplane];
                } else if (nmask != 0) {
                  if (nmask & 1u) sum_r += kx * x_fine[fidx + 1];
                  if (nmask & 2u) sum_r += kx * x_fine[fidx - 1];
                  if (nmask & 4u) sum_r += ky * x_fine[fidx + fnx];
                  if (nmask & 8u) sum_r += ky * x_fine[fidx - fnx];
                  if (nmask & 16u) sum_r += ku * x_fine[fidx + fplane];
                  if (nmask & 32u) sum_r += kd * x_fine[fidx - fplane];
                }
              }
            }
          }
          b_coarse[(std::size_t(cz_i) * cny + cy_i) * cnx + cx_i] = sum_r;
        }
      }
    }
  } else {
#pragma omp parallel for collapse(2) schedule(guided, 4)
    for (int cz_i = 0; cz_i < cnz; ++cz_i) {
      for (int cy_i = 0; cy_i < cny; ++cy_i) {
        const int fz0 = cz_i * sz, fz1 = std::min(fz0 + sz, fnz);
        const int fy0 = cy_i * sy, fy1 = std::min(fy0 + sy, fny);
        for (int cx_i = 0; cx_i < cnx; ++cx_i) {
          const int fx0 = cx_i * sx, fx1 = std::min(fx0 + sx, fnx);
          Real sum_r = Real(0);
          for (int fz = fz0; fz < fz1; ++fz) {
            for (int fy = fy0; fy < fy1; ++fy) {
              const std::size_t row = std::size_t(fz) * fplane + std::size_t(fy) * fnx;
              for (int fx = fx0; fx < fx1; ++fx) {
                if (((fx + fy + fz) & 1) != 0) continue;
                const std::size_t fidx = row + fx;
                if (finv_diag_[fidx] == Real(0)) continue;
                sum_r += fe_[fidx] * x_fine[fidx + 1]
                         + (fx > 0 ? fe_[fidx - 1] * x_fine[fidx - 1] : Real(0))
                         + fn_[fidx] * x_fine[fidx + fnx]
                         + (fy > 0 ? fn_[fidx - fnx] * x_fine[fidx - fnx] : Real(0))
                         + fu_[fidx] * x_fine[fidx + fplane]
                         + (fz > 0 ? fu_[fidx - fplane] * x_fine[fidx - fplane] : Real(0));
              }
            }
          }
          b_coarse[(std::size_t(cz_i) * cny + cy_i) * cnx + cx_i] = sum_r;
        }
      }
    }
  }
}

template<class Real>
void MGCGSolver<Real>::prolongate_to_fine(const Real *x_coarse, Real *x_fine) const {
  const auto &lv = coarse_[0];
  const int cnx = lv.nx, cny = lv.ny;
  const int sx = lv.sx, sy = lv.sy, sz = lv.sz;
  const int fnx = nx0_, fny = ny0_, fnz = nz0_;
  const std::size_t fplane = std::size_t(fnx) * fny;
  const std::uint8_t *mf = compact_fine_ ? mask_full_.data() : nullptr;

#pragma omp parallel for collapse(2) schedule(guided, 4)
  for (int fz = 0; fz < fnz; ++fz) {
    for (int fy = 0; fy < fny; ++fy) {
      const int cz_i = (sz == 2) ? (fz >> 1) : fz;
      const int cy_i = (sy == 2) ? (fy >> 1) : fy;
      const Real *xc_row = x_coarse + (std::size_t(cz_i) * cny + cy_i) * cnx;
      const std::size_t frow = std::size_t(fz) * fplane + std::size_t(fy) * fnx;
      Real *xf_row = x_fine + frow;
      if (compact_fine_) {
        const std::uint8_t *mfr = mf + frow;
        if (sx == 2) {
          for (int fx = 0; fx < fnx; ++fx) {
            if (mfr[fx]) xf_row[fx] += xc_row[fx >> 1];
          }
        } else {
          for (int fx = 0; fx < fnx; ++fx) {
            if (mfr[fx]) xf_row[fx] += xc_row[fx];
          }
        }
      } else {
        for (int fx = 0; fx < fnx; ++fx) {
          if (finv_diag_[frow + fx] != Real(0))
            xf_row[fx] += xc_row[(sx == 2) ? (fx >> 1) : fx];
        }
      }
    }
  }
}

// Fused residual + restriction from coarse_[l] to coarse_[l+1] after Red->Black pre-smooth from 0.
template<class Real>
void MGCGSolver<Real>::restrict_coarse(int l, const Real *x_fine, Real *b_coarse) const {
  const auto &fl = coarse_[l];
  const auto &cl = coarse_[l + 1];
  const int fnx = fl.nx, fny = fl.ny, fnz = fl.nz;
  const int cnx = cl.nx, cny = cl.ny, cnz = cl.nz;
  const int sx = cl.sx, sy = cl.sy, sz = cl.sz;
  const std::size_t fplane = std::size_t(fnx) * fny;
  const std::size_t nc = std::size_t(cnx) * cny * cnz;
  const Real *ce = fl.ce.data(), *cn = fl.cn.data(), *cu = fl.cu.data(), *id = fl.inv_diag.data();

#pragma omp parallel for collapse(2) schedule(static) if(nc >= 4096)
  for (int cz_i = 0; cz_i < cnz; ++cz_i) {
    for (int cy_i = 0; cy_i < cny; ++cy_i) {
      const int fz0 = cz_i * sz, fz1 = std::min(fz0 + sz, fnz);
      const int fy0 = cy_i * sy, fy1 = std::min(fy0 + sy, fny);
      for (int cx_i = 0; cx_i < cnx; ++cx_i) {
        const int fx0 = cx_i * sx, fx1 = std::min(fx0 + sx, fnx);
        Real sum_r = Real(0);
        for (int fz = fz0; fz < fz1; ++fz) {
          for (int fy = fy0; fy < fy1; ++fy) {
            const std::size_t row = std::size_t(fz) * fplane + std::size_t(fy) * fnx;
            for (int fx = fx0; fx < fx1; ++fx) {
              if (((fx + fy + fz) & 1) != 0) continue;
              const std::size_t fidx = row + fx;
              if (id[fidx] == Real(0)) continue;
              sum_r += ce[fidx] * x_fine[fidx + 1]
                       + (fx > 0 ? ce[fidx - 1] * x_fine[fidx - 1] : Real(0))
                       + cn[fidx] * x_fine[fidx + fnx]
                       + (fy > 0 ? cn[fidx - fnx] * x_fine[fidx - fnx] : Real(0))
                       + cu[fidx] * x_fine[fidx + fplane]
                       + (fz > 0 ? cu[fidx - fplane] * x_fine[fidx - fplane] : Real(0));
            }
          }
        }
        b_coarse[(std::size_t(cz_i) * cny + cy_i) * cnx + cx_i] = sum_r;
      }
    }
  }
}

template<class Real>
void MGCGSolver<Real>::prolongate_coarse(int l, const Real *x_coarse, Real *x_fine) const {
  const auto &fl = coarse_[l];
  const auto &cl = coarse_[l + 1];
  const int fnx = fl.nx, fny = fl.ny, fnz = fl.nz;
  const int cnx = cl.nx, cny = cl.ny;
  const int sx = cl.sx, sy = cl.sy, sz = cl.sz;
  const std::size_t fplane = std::size_t(fnx) * fny;
  const std::size_t nf = fplane * fnz;
  const Real *id = fl.inv_diag.data();

#pragma omp parallel for collapse(2) schedule(static) if(nf >= 16384)
  for (int fz = 0; fz < fnz; ++fz) {
    for (int fy = 0; fy < fny; ++fy) {
      const int cz_i = (sz == 2) ? (fz >> 1) : fz;
      const int cy_i = (sy == 2) ? (fy >> 1) : fy;
      const Real *xc_row = x_coarse + (std::size_t(cz_i) * cny + cy_i) * cnx;
      const std::size_t frow = std::size_t(fz) * fplane + std::size_t(fy) * fnx;
      Real *xf_row = x_fine + frow;
      const Real *idr = id + frow;
      for (int fx = 0; fx < fnx; ++fx) {
        if (idr[fx] != Real(0))
          xf_row[fx] += xc_row[(sx == 2) ? (fx >> 1) : fx];
      }
    }
  }
}

// Symmetric V(1,1) cycle on fine level 0 (b = r_, x = z_ap_), returning fused dot(r_, z_ap_).
template<class Real>
double MGCGSolver<Real>::vcycle0_rz() {
  const Real *b0 = r_.data() + pad0_;
  Real *x0 = z_ap_.data() + pad0_;
  const int nx = nx0_, ny = ny0_, nz = nz0_;
  const std::size_t plane = std::size_t(nx) * ny;

  // Pre-smooth sweep 1 from zero initial guess:
  // Red cells: x[red] = inv_diag * b[red] (neighbors are 0!).
  if (compact_fine_) {
    const std::uint8_t *mf = mask_full_.data();
    const Real *idtbl = inv_diag_tbl_.data();
#pragma omp parallel for collapse(2) schedule(guided, 4)
    for (int iz = 0; iz < nz; ++iz) {
      for (int iy = 0; iy < ny; ++iy) {
        const Real *idt = idtbl + std::size_t(iz) * 64;
        const Real id63 = idt[63];
        const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
        Real *xr = x0 + row;
        const Real *br = b0 + row;
        const std::uint8_t *mfr = mf + row;
        int ix = (iy + iz) & 1;
        for (; ix + 8 <= nx; ix += 8) {
          std::uint64_t m8;
          std::memcpy(&m8, mfr + ix, 8);
          if (m8 == 0x3F3F3F3F3F3F3F3FULL) {
            xr[ix] = id63 * br[ix];
            xr[ix + 2] = id63 * br[ix + 2];
            xr[ix + 4] = id63 * br[ix + 4];
            xr[ix + 6] = id63 * br[ix + 6];
          } else {
            xr[ix] = idt[mfr[ix]] * br[ix];
            xr[ix + 2] = idt[mfr[ix + 2]] * br[ix + 2];
            xr[ix + 4] = idt[mfr[ix + 4]] * br[ix + 4];
            xr[ix + 6] = idt[mfr[ix + 6]] * br[ix + 6];
          }
        }
        for (; ix < nx; ix += 2) {
          xr[ix] = idt[mfr[ix]] * br[ix];
        }
      }
    }
  } else {
#pragma omp parallel for collapse(2) schedule(guided, 4)
    for (int iz = 0; iz < nz; ++iz) {
      for (int iy = 0; iy < ny; ++iy) {
        const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
        const int ix0 = (iy + iz) & 1;
        for (int ix = ix0; ix < nx; ix += 2) {
          const std::size_t idx = row + ix;
          x0[idx] = finv_diag_[idx] * b0[idx];
        }
      }
    }
  }
  // Black cells: standard RB-GS sweep reading updated Red neighbors.
  smooth0(1, b0, x0);

  if (!coarse_.empty()) {
    auto &c0 = coarse_[0];
    restrict_from_fine(x0, c0.b.data() + c0.pad);
    vcycle_coarse(0);
    prolongate_to_fine(c0.x.data() + c0.pad, x0);
  } else {
    // Single-level tiny grid: symmetric coarse sweeps directly.
    for (int s = 0; s < 15; ++s) {
      smooth0(0, b0, x0);
      smooth0(1, b0, x0);
    }
    for (int s = 0; s < 14; ++s) {
      smooth0(1, b0, x0);
      smooth0(0, b0, x0);
    }
  }

  // Reverse post-smooth (Black then Red) for exact symmetry of M^{-1}, fused with dot(r_, z_ap_).
  const double rz_b = smooth0_dot(1, b0, x0);
  const double rz_r = smooth0_dot(0, b0, x0);
  return rz_b + rz_r;
}

template<class Real>
void MGCGSolver<Real>::vcycle_coarse(int ci) {
  auto &lv = coarse_[ci];
  const Real *bl = lv.b.data() + lv.pad;
  Real *xl = lv.x.data() + lv.pad;
  const std::size_t n = std::size_t(lv.nx) * lv.ny * lv.nz;

  // Coarsest level: symmetric RB-GS direct solve (15 forward + 15 reverse sweeps).
  if (ci == static_cast<int>(coarse_.size()) - 1) {
    std::fill(xl, xl + n, Real(0));
    for (int s = 0; s < 15; ++s) {
      smooth_coarse(ci, 0, bl, xl);
      smooth_coarse(ci, 1, bl, xl);
    }
    for (int s = 0; s < 15; ++s) {
      smooth_coarse(ci, 1, bl, xl);
      smooth_coarse(ci, 0, bl, xl);
    }
    return;
  }

  // Pre-smooth from zero initial guess: Red pass = inv_diag * b, then Black pass.
  const Real *id = lv.inv_diag.data();
  const int nx = lv.nx, ny = lv.ny, nz = lv.nz;
  const std::size_t plane = std::size_t(nx) * ny;
#pragma omp parallel for collapse(2) schedule(static) if(n >= 16384)
  for (int iz = 0; iz < nz; ++iz) {
    for (int iy = 0; iy < ny; ++iy) {
      const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
      const int ix0 = (iy + iz) & 1;
      for (int ix = ix0; ix < nx; ix += 2) {
        const std::size_t idx = row + ix;
        xl[idx] = id[idx] * bl[idx];
      }
    }
  }
  smooth_coarse(ci, 1, bl, xl);

  auto &next = coarse_[ci + 1];
  restrict_coarse(ci, xl, next.b.data() + next.pad);
  vcycle_coarse(ci + 1);
  prolongate_coarse(ci, next.x.data() + next.pad, xl);

  // Reverse post-smooth (Black then Red).
  smooth_coarse(ci, 1, bl, xl);
  smooth_coarse(ci, 0, bl, xl);
}

template<class Real>
void MGCGSolver<Real>::build_rhs(const ConditionInputs &input) {
  const double dx = double(domain_.dx());
  const double dy = double(domain_.dy());
  const int nx = nx0_, ny = ny0_, nz = nz0_;
  const std::size_t plane = std::size_t(nx) * ny;
  Real *r0 = r_.data() + pad0_;
  const float *u0 = input.u0.data();
  const float *v0 = input.v0.data();
  const float *w0 = input.w0.data();
  const int fnx = domain_.nx();
  const int fplane = domain_.nx() * domain_.ny();

#pragma omp parallel for collapse(2) schedule(guided, 4)
  for (int iz = 0; iz < nz; ++iz) {
    for (int iy = 0; iy < ny; ++iy) {
      const int k = iz + 1;
      const int j = iy + 1;
      const double dzk = double(domain_.dz_array[k]);
      const double dzu = 0.5 * (dzk + double(domain_.dz_array[k + 1]));
      const double dzd = 0.5 * (dzk + double(domain_.dz_array[k - 1]));
      const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
      for (int ix = 0; ix < nx; ++ix) {
        const std::size_t idx = row + ix;
        const bool is_active = compact_fine_ ? (mask_full_[idx] != 0) : (finv_diag_[idx] != Real(0));
        if (!is_active) {
          r0[idx] = Real(0);
          continue;
        }
        const int i = ix + 1;
        const std::size_t c = domain_.cell(i, j, k);
        const std::size_t f = domain_.face(i, j, k);
        const Stencil a = operator_.stencil(c, k);
        // R = -2 * div(u0); b_sym = -dz_k * R = +2 * dz_k * div(u0).
        const double rhs_val = 2.0 * dzk * (
            (double(a.e) * double(u0[f + 1]) - double(a.f) * double(u0[f])) * dx
            + (double(a.g) * double(v0[f + fnx]) - double(a.h) * double(v0[f])) * dy
            + (double(a.m) * dzu * double(w0[f + fplane]) - double(a.n) * dzd * double(w0[f])));
        r0[idx] = Real(rhs_val);
      }
    }
  }
}

template<class Real>
double MGCGSolver<Real>::max_face_step(const ConditionInputs &input, const Real *p_vec, double alpha) const {
  const int nx = nx0_, ny = ny0_, nz = nz0_;
  const std::size_t plane = std::size_t(nx) * ny;
  const double dx = double(domain_.dx());
  const double dy = double(domain_.dy());
  const double half_dx = 0.5 * dx;
  const double half_dy = 0.5 * dy;
  const double a_abs = std::abs(alpha);
  double max_dv = 0.0;

  if (compact_fine_) {
    const std::uint8_t *mf = mask_full_.data();
    const std::uint8_t *mn = mask_nbr_.data();
#pragma omp parallel for collapse(2) schedule(guided, 4) reduction(max : max_dv)
    for (int iz = 0; iz < nz; ++iz) {
      for (int iy = 0; iy < ny; ++iy) {
        const int k = iz + 1;
        const double inv_dx = 1.0 / dx;
        const double inv_dy = 1.0 / dy;
        const double dz_k = double(domain_.dz_array[k]);
        const double an_dz = (iz > 0) ? (1.0 / (0.5 * (dz_k + double(domain_.dz_array[k - 1])))) : 0.0;
        const double cu_x = 0.5 * inv_dx * a_abs; // 0.5 * (1/dx^2) * dx = 0.5 / dx
        const double cu_y = 0.5 * inv_dy * a_abs;
        const double cu_z = 0.5 * an_dz * a_abs;
        const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
        const Real *pr = p_vec + row;
        const Real *ps = pr - nx;
        const Real *pd = pr - plane;
        const std::uint8_t *mfr = mf + row;
        const std::uint8_t *mnr = mn + row;
        for (int ix = 0; ix < nx; ++ix) {
          const std::uint8_t fm = mfr[ix];
          if (fm == 0) continue;
          const std::uint8_t nm = mnr[ix];
          const double pc = double(pr[ix]);
          // West face (between ix-1 and ix; or ix=0 boundary where p[-1]=0)
          if (fm & 2u) {
            const double pw = (nm & 2u) ? double(pr[ix - 1]) : 0.0;
            max_dv = std::max(max_dv, cu_x * std::abs(pc - pw));
          }
          // East boundary face (at ix == nx - 1)
          if (ix == nx - 1 && (fm & 1u)) {
            max_dv = std::max(max_dv, cu_x * std::abs(pc));
          }
          // South face
          if (fm & 8u) {
            const double pv = (nm & 8u) ? double(ps[ix]) : 0.0;
            max_dv = std::max(max_dv, cu_y * std::abs(pc - pv));
          }
          // North boundary face
          if (iy == ny - 1 && (fm & 4u)) {
            max_dv = std::max(max_dv, cu_y * std::abs(pc));
          }
          // Bottom face (iz > 0; at iz == 0 ground mirror delta == 0)
          if (iz > 0 && (nm & 32u)) {
            max_dv = std::max(max_dv, cu_z * std::abs(pc - double(pd[ix])));
          }
          // Top boundary face
          if (iz == nz - 1 && (fm & 16u)) {
            const double am_dz = 1.0 / (0.5 * (dz_k + double(domain_.dz_array[k + 1])));
            max_dv = std::max(max_dv, 0.5 * am_dz * a_abs * std::abs(pc));
          }
        }
      }
    }
  } else {
    const int *flags = input.icellflag.data();
#pragma omp parallel for collapse(2) schedule(guided, 4) reduction(max : max_dv)
    for (int iz = 0; iz < nz; ++iz) {
      for (int iy = 0; iy < ny; ++iy) {
        const int k = iz + 1, j = iy + 1;
        const double dz_k = double(domain_.dz_array[k]);
        const std::size_t row = std::size_t(iz) * plane + std::size_t(iy) * nx;
        for (int ix = 0; ix < nx; ++ix) {
          const std::size_t idx = row + ix;
          if (finv_diag_[idx] == Real(0)) continue;
          const int i = ix + 1;
          const Stencil a = operator_.stencil<false>(domain_.cell(i, j, k), k);
          const double pc = double(p_vec[idx]);
          if (ix == 0 || (flags[domain_.cell(i - 1, j, k)] != 0 && flags[domain_.cell(i - 1, j, k)] != 2)) {
            const double pw = (ix > 0) ? double(p_vec[idx - 1]) : 0.0;
            max_dv = std::max(max_dv, half_dx * double(a.f) * a_abs * std::abs(pc - pw));
          }
          if (iy == 0 || (flags[domain_.cell(i, j - 1, k)] != 0 && flags[domain_.cell(i, j - 1, k)] != 2)) {
            const double ps = (iy > 0) ? double(p_vec[idx - nx]) : 0.0;
            max_dv = std::max(max_dv, half_dy * double(a.h) * a_abs * std::abs(pc - ps));
          }
          if (iz > 0 && flags[domain_.cell(i, j, k - 1)] != 0 && flags[domain_.cell(i, j, k - 1)] != 2) {
            max_dv = std::max(max_dv, 0.5 * dz_k * double(a.n) * a_abs * std::abs(pc - double(p_vec[idx - plane])));
          }
        }
      }
    }
  }
  return max_dv;
}

template<class Real>
template<bool Compact>
void MGCGSolver<Real>::finalize_impl(const ConditionInputs &input,
                                     std::optional<FaceDestination> faces,
                                     std::optional<CenteredDestination> centered,
                                     MassDiagnostics *final_mass,
                                     LayerRange centered_layers) const {
  const auto &d = domain_;
  const int nx_f = d.nx(), ny_f = d.ny(), nz_f = d.nz();
  const int cx = nx_f - 1, cy = ny_f - 1, cz = nz_f - 1;
  const std::size_t cplane = std::size_t(cx) * cy;
  const std::size_t fplane = std::size_t(nx_f) * ny_f;
  const bool need_faces = faces.has_value();
  const bool need_center = centered.has_value();
  const bool need_mass = (final_mass != nullptr);

  int k_begin = 0, k_end = 0;
  if (need_center) {
    const int pnz = nz_f - 2;
    k_begin = (centered_layers.last < 0) ? 0 : centered_layers.first;
    k_end = (centered_layers.last < 0) ? pnz : centered_layers.last;
    if (k_begin < 0 || k_end <= k_begin || k_end > pnz)
      throw qes::InputError("Observation layer range is outside the physical grid");
    const std::size_t pcount = std::size_t(cx) * cy * std::size_t(k_end - k_begin);
    centered->velocity.resize(pcount * 3);
    centered->cell_flags.resize(pcount);
  }

  float *out_u = nullptr, *out_v = nullptr, *out_w = nullptr;
  if (need_faces) {
    const std::size_t face_count = std::size_t(d.numFaceCentered());
    faces->u.resize(face_count);
    faces->v.resize(face_count);
    faces->w.resize(face_count);
    out_u = faces->u.data();
    out_v = faces->v.data();
    out_w = faces->w.data();
  }

  float *cen_vel = need_center ? centered->velocity.data() : nullptr;
  std::int32_t *cen_fl = need_center ? centered->cell_flags.data() : nullptr;

  const int *flags = input.icellflag.data();
  const float *u0 = input.u0.data();
  const float *v0 = input.v0.data();
  const float *w0 = input.w0.data();
  const Real *x0 = x_.data() + pad0_;
  const std::uint8_t *masks_ptr = Compact ? operator_.masks().data() : nullptr;
  const Stencil *tables_ptr = Compact ? operator_.tables().data() : nullptr;

  const float dx_f = d.dx(), dy_f = d.dy();
  const double dx_d = double(dx_f), dy_d = double(dy_f);
  const int nx0 = nx0_, ny0 = ny0_, nz0 = nz0_;
  const std::size_t plane0 = std::size_t(nx0) * ny0;

  const auto is_solid = [](int fl) -> bool { return fl == 0 || fl == 2; };
  const auto stencil_at = [&](std::size_t c, int k) -> Stencil {
    if constexpr (Compact) return tables_ptr[std::size_t(k) * 64 + masks_ptr[c]];
    else return operator_.stencil<false>(c, k);
  };

  if (need_faces) {
    // k = 0 face plane: exact copy of u0, v0, w0.
    std::copy_n(u0, fplane, out_u);
    std::copy_n(v0, fplane, out_v);
    std::copy_n(w0, fplane, out_w);
    // k = nz_f - 1 face plane: u, v copy u0, v0; w zeros cells above solid top-shell cells.
    if (nz_f >= 2) {
      const std::size_t top_base = std::size_t(nz_f - 1) * fplane;
      std::copy_n(u0 + top_base, fplane, out_u + top_base);
      std::copy_n(v0 + top_base, fplane, out_v + top_base);
      const int *fl_top = (cz >= 2) ? (flags + std::size_t(cz - 1) * cplane) : nullptr;
      for (int j = 0; j < ny_f; ++j) {
        const std::size_t frow = top_base + std::size_t(j) * nx_f;
        if (fl_top && j < cy) {
          const int *fl_r = fl_top + std::size_t(j) * cx;
          for (int i = 0; i < cx; ++i)
            out_w[frow + i] = is_solid(fl_r[i]) ? 0.0f : w0[frow + i];
          out_w[frow + cx] = w0[frow + cx];
        } else {
          std::copy_n(w0 + frow, nx_f, out_w + frow);
        }
      }
    }
  }

  int k_lo = 1, k_hi = 0;
  if (need_faces || need_mass) {
    k_lo = 1;
    const bool need_top_shell = need_faces || (need_center && (cz - 1) >= k_begin + 1 && (cz - 1) <= k_end);
    k_hi = need_top_shell ? (cz - 1) : (cz - 2);
  } else if (need_center) {
    k_lo = k_begin + 1;
    k_hi = k_end;
  }

  struct LayerAccum {
    double interior_max = 0, top_band_max = 0, weighted_square = 0, volume_sum = 0;
    std::size_t cells = 0, top_band_cells = 0;
    int bad_face = 0, bad_div = 0;
  };
  const int mass_nlayers = (need_mass && cz > 2) ? (cz - 2) : 0;
  std::vector<LayerAccum> mass_layers(static_cast<std::size_t>(mass_nlayers));

  const int n_k = std::max(0, k_hi - k_lo + 1);
#pragma omp parallel for schedule(static) if(n_k > 1)
  for (int k = k_lo; k <= k_hi; ++k) {
    const bool k_solved = (k < cz - 1);
    const bool k_next_solved = (k + 1 < cz - 1);
    const bool do_center = need_center && (k >= k_begin + 1 && k <= k_end);
    const bool do_mass = need_mass && k_solved;
    const float dz_k = d.dz_array[k];
    const float dz_kp1 = (k + 1 < cz) ? d.dz_array[k + 1] : 0.0f;
    const double dz_d = double(dz_k);
    const double volume = dx_d * dy_d * dz_d;
    const double z_up_scale = k_solved ? (dz_d * 0.5 * (dz_d + double(d.dz_array[k + 1]))) : 0.0;
    const double z_dn_scale = k_solved ? (dz_d * 0.5 * (dz_d + double(d.dz_array[k - 1]))) : 0.0;
    const bool top_band = (k == cz - 2);
    LayerAccum *acc = do_mass ? &mass_layers[static_cast<std::size_t>(k - 1)] : nullptr;

    std::vector<float> row_v(static_cast<std::size_t>(cx));
    const std::size_t c_plane_off = std::size_t(k) * cplane;
    const std::size_t f_plane_off = std::size_t(k) * fplane;
    const int *fl_j0 = flags + c_plane_off;
    for (int i = 0; i < cx; ++i) {
      const float v_south = is_solid(fl_j0[i]) ? 0.0f : v0[f_plane_off + i];
      row_v[static_cast<std::size_t>(i)] = v_south;
      if (need_faces) out_v[f_plane_off + i] = v_south;
    }
    if (need_faces) out_v[f_plane_off + cx] = v0[f_plane_off + cx];

    const int iz_c = k - 1;
    const int iz_d = (k == 1) ? 0 : (k - 2);
    const int iz_u = k;
    const bool has_x_c = (iz_c >= 0 && iz_c < nz0);
    const bool has_x_d = (iz_d >= 0 && iz_d < nz0);
    const bool has_x_u = (iz_u >= 0 && iz_u < nz0);
    const Real *x_plane_c = has_x_c ? (x0 + std::size_t(iz_c) * plane0) : nullptr;
    const Real *x_plane_d = has_x_d ? (x0 + std::size_t(iz_d) * plane0) : nullptr;
    const Real *x_plane_u = has_x_u ? (x0 + std::size_t(iz_u) * plane0) : nullptr;

    for (int j = 0; j < cy; ++j) {
      const std::size_t crow = c_plane_off + std::size_t(j) * cx;
      const std::size_t frow = f_plane_off + std::size_t(j) * nx_f;
      const int *fl_c = flags + crow;
      const int *fl_n = (j + 1 < cy) ? (fl_c + cx) : nullptr;
      const int *fl_d = (k > 1) ? (fl_c - cplane) : nullptr;
      const int *fl_u = (k + 1 < cz) ? (fl_c + cplane) : nullptr;

      const bool j_in = (j >= 1 && j <= ny0);
      const bool jn_in = (j + 1 >= 1 && j + 1 <= ny0);
      const Real *x_rc = (x_plane_c && j_in) ? (x_plane_c + std::size_t(j - 1) * nx0) : nullptr;
      const Real *x_rn = (x_plane_c && jn_in) ? (x_plane_c + std::size_t(j) * nx0) : nullptr;
      const Real *x_rd = (x_plane_d && j_in) ? (x_plane_d + std::size_t(j - 1) * nx0) : nullptr;
      const Real *x_ru = (x_plane_u && j_in) ? (x_plane_u + std::size_t(j - 1) * nx0) : nullptr;

      float uw = is_solid(fl_c[0]) ? 0.0f : u0[frow];
      if (need_faces) out_u[frow] = uw;

      const std::size_t out_row_base = do_center
          ? (std::size_t(k - 1 - k_begin) * cy + std::size_t(j)) * cx
          : 0;

      for (int i = 0; i < cx; ++i) {
        const std::size_t c = crow + std::size_t(i);
        const std::size_t f = frow + std::size_t(i);
        const int fl_here = fl_c[i];
        const bool solid_here = is_solid(fl_here);

        const bool i_in = (i >= 1 && i <= nx0);
        const Real lc = (x_rc && i_in) ? x_rc[i - 1] : Real(0);

        // East face u(i + 1, j, k)
        float ue;
        if (solid_here || (i + 1 < cx && is_solid(fl_c[i + 1]))) {
          ue = 0.0f;
        } else if (k_solved && j >= 1 && i + 1 < cx) {
          const Real le = (x_rc && (i + 1) <= nx0) ? x_rc[i] : Real(0);
          const float af = stencil_at(c + 1, k).f;
          if constexpr (std::is_same_v<Real, double>)
            ue = float(double(u0[f + 1]) + 0.5 * double(af) * dx_d * (le - lc));
          else
            ue = u0[f + 1] + 0.5f * af * dx_f * (le - lc);
        } else {
          ue = u0[f + 1];
        }

        // North face v(i, j + 1, k)
        const float vs = row_v[static_cast<std::size_t>(i)];
        float vn;
        if (solid_here || (fl_n && is_solid(fl_n[i]))) {
          vn = 0.0f;
        } else if (k_solved && i >= 1 && j + 1 < cy) {
          const Real ln = (x_rn && i_in) ? x_rn[i - 1] : Real(0);
          const float ah = stencil_at(c + cx, k).h;
          if constexpr (std::is_same_v<Real, double>)
            vn = float(double(v0[f + nx_f]) + 0.5 * double(ah) * dy_d * (ln - lc));
          else
            vn = v0[f + nx_f] + 0.5f * ah * dy_f * (ln - lc);
        } else {
          vn = v0[f + nx_f];
        }
        row_v[static_cast<std::size_t>(i)] = vn;

        // Bottom face w(i, j, k)
        float wb;
        if (solid_here || (fl_d && is_solid(fl_d[i]))) {
          wb = 0.0f;
        } else if (k_solved && i >= 1 && j >= 1) {
          const Real ld = (x_rd && i_in) ? x_rd[i - 1] : Real(0);
          const float an = stencil_at(c, k).n;
          if constexpr (std::is_same_v<Real, double>)
            wb = float(double(w0[f]) + 0.5 * double(an) * dz_d * (lc - ld));
          else
            wb = w0[f] + 0.5f * an * dz_k * (lc - ld);
        } else {
          wb = w0[f];
        }

        // Top face w(i, j, k + 1)
        float wt = 0.0f;
        if (do_center || (do_mass && j >= 1 && j < cy - 1 && i >= 1 && i < cx - 1 && !solid_here)) {
          if (solid_here || (fl_u && is_solid(fl_u[i]))) {
            wt = 0.0f;
          } else if (k_next_solved && i >= 1 && j >= 1) {
            const Real lu = (x_ru && i_in) ? x_ru[i - 1] : Real(0);
            const float an_u = stencil_at(c + cplane, k + 1).n;
            if constexpr (std::is_same_v<Real, double>)
              wt = float(double(w0[f + fplane]) + 0.5 * double(an_u) * double(dz_kp1) * (lu - lc));
            else
              wt = w0[f + fplane] + 0.5f * an_u * dz_kp1 * (lu - lc);
          } else {
            wt = w0[f + fplane];
          }
        }

        if (need_faces) {
          out_u[f + 1] = ue;
          out_v[f + nx_f] = vn;
          out_w[f] = wb;
        }

        if (do_center) {
          const std::size_t out_c = out_row_base + std::size_t(i);
          cen_vel[3 * out_c]     = 0.5f * (ue + uw);
          cen_vel[3 * out_c + 1] = 0.5f * (vn + vs);
          cen_vel[3 * out_c + 2] = 0.5f * (wt + wb);
          cen_fl[out_c] = fl_here;
        }

        if (do_mass && j >= 1 && j < cy - 1 && i >= 1 && i < cx - 1 && !solid_here) {
          const double due = ue, duw = uw, dvn = vn, dvs = vs, dwt = wt, dwb = wb;
          if (!std::isfinite(due) || !std::isfinite(duw) || !std::isfinite(dvn)
              || !std::isfinite(dvs) || !std::isfinite(dwt) || !std::isfinite(dwb)) {
            acc->bad_face = 1;
          } else {
            const Stencil a = stencil_at(c, k);
            const double east = a.e * dx_d * dx_d, west = a.f * dx_d * dx_d;
            const double north = a.g * dy_d * dy_d, south = a.h * dy_d * dy_d;
            const double above = a.m * z_up_scale;
            const double below = a.n * z_dn_scale;
            const double net = (east * due - west * duw) * dy_d * dz_d
                             + (north * dvn - south * dvs) * dx_d * dz_d
                             + (above * dwt - below * dwb) * dx_d * dy_d;
            const double divergence = net / volume;
            if (!std::isfinite(divergence)) {
              acc->bad_div = 1;
            } else if (top_band) {
              acc->top_band_max = std::max(acc->top_band_max, std::abs(divergence));
              ++acc->top_band_cells;
            } else {
              acc->interior_max = std::max(acc->interior_max, std::abs(divergence));
              acc->weighted_square += volume * divergence * divergence;
              acc->volume_sum += volume;
              ++acc->cells;
            }
          }
        }

        uw = ue;
      }

      if (need_faces) {
        out_v[frow + nx_f + cx] = v0[frow + nx_f + cx];
        out_w[frow + cx] = w0[frow + cx];
      }
    }

    if (need_faces) {
      const std::size_t f_last_row = f_plane_off + std::size_t(cy) * nx_f;
      std::copy_n(u0 + f_last_row, nx_f, out_u + f_last_row);
      std::copy_n(w0 + f_last_row, nx_f, out_w + f_last_row);
    }
  }

  if (need_mass) {
    MassDiagnostics stats;
    double weighted_square = 0.0, volume_sum = 0.0;
    for (int li = 0; li < mass_nlayers; ++li) {
      const auto &acc = mass_layers[static_cast<std::size_t>(li)];
      if (acc.bad_face) throw std::runtime_error("Non-finite face velocity in divergence diagnostic");
      if (acc.bad_div) throw std::runtime_error("Non-finite conservative divergence");
      stats.interior_max = std::max(stats.interior_max, acc.interior_max);
      stats.top_band_max = std::max(stats.top_band_max, acc.top_band_max);
      weighted_square += acc.weighted_square;
      volume_sum += acc.volume_sum;
      stats.cells += acc.cells;
      stats.top_band_cells += acc.top_band_cells;
    }
    if (stats.cells) stats.interior_rms = std::sqrt(weighted_square / volume_sum);
    *final_mass = stats;
  }
}

template<class Real>
MGCGReport MGCGSolver<Real>::solve(ConditionInputs input, const MGCGConfig &config,
                                   std::optional<FaceDestination> faces,
                                   std::optional<CenteredDestination> centered,
                                   MassDiagnostics *final_mass,
                                   std::atomic<int> *completed_sweeps,
                                   LayerRange centered_layers) {
  if (completed_sweeps) completed_sweeps->store(0, std::memory_order_relaxed);
  if (config.max_iterations < 1)
    throw qes::InputError("MGCG requires a positive iteration limit");

  MGCGReport report;
  report.levels = num_levels();
  report.diagnostics.tolerance = config.tolerance;
  allocate_iterates();

  const std::size_t n0 = std::size_t(nx0_) * ny0_ * nz0_;
  Real *x0 = x_.data() + pad0_;
  Real *r0 = r_.data() + pad0_;
  Real *p0 = p_.data() + pad0_;
  Real *za0 = z_ap_.data() + pad0_;

  const double rhs_t0 = steady_now();
  if (n0 > 0) {
#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < n0; ++i) x0[i] = Real(0);
    build_rhs(input);
  }
  report.rhs_seconds = steady_now() - rhs_t0;

  const double solve_t0 = steady_now();
  const std::size_t rows0 = n0 ? std::size_t(ny0_) * nz0_ : 0;  // row_partials_ is empty when n0 is 0
#pragma omp parallel for schedule(static)
  for (std::size_t row = 0; row < rows0; ++row) {
    double sum = 0.0;
    for (std::size_t i = row * nx0_, end = i + nx0_; i < end; ++i) {
      const double v = double(r0[i]);
      sum += v * v;
    }
    row_partials_[row] = sum;
  }
  const double b_norm = std::sqrt(n0 ? ordered_row_sum() : 0.0);
  if (!std::isfinite(b_norm))
    throw qes::RuntimeError("Non-finite RHS in MGCG solver");

  int iters = 0;
  double last_change = 0.0;
  double last_alpha = 0.0;
  double last_face_dv = 0.0;
  int face_dv_iteration = 0; // iteration whose step last_face_dv measures
  double rel_res = 0.0;
  Termination term = Termination::None;
  const double eps_real = double(std::numeric_limits<Real>::epsilon());

  if (b_norm == 0.0 || n0 == 0) {
    // Divergence-free inflow (or no interior): lambda = 0 is exact for every
    // rule and no iteration runs.
    term = Termination::Exact;
  } else {
    // Initial preconditioned residual z = M^{-1} r_0 with fused dot(r_0, z_0).
    double rz = vcycle0_rz();
    require_positive_cg_scalar("r.z", rz, 0);
    const double rz0 = rz;
#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < n0; ++i) {
      p0[i] = za0[i];
    }

    // Target energy-norm & face-step stopping criteria for stop="velocity":
    // sqrt(rz / rz0) tracks relative L2 velocity correction error in O(1) cost;
    // once reached, verify the exact max face-velocity change of the step.
    const double vel_energy_tol = std::max(10.0 * eps_real, 0.1 * config.velocity_tolerance);
    const double vel_face_tol = 0.25 * config.velocity_tolerance * config.reference_speed;
    const double floor_residual = mgcg_floor_residual * eps_real;

    for (int it = 1; it <= config.max_iterations; ++it) {
      // Ap = A * p (stored in za0), fused with pAp = dot(p, Ap).
      const double pAp = apply_A0_dot(p0, za0);
      require_positive_cg_scalar("p.Ap", pAp, it);
      const double alpha = rz / pAp;
      require_positive_cg_scalar("alpha", alpha, it);

      double max_p_abs = 0.0;
      axpy_dot_update(rows0, std::size_t(nx0_), x0, r0, p0, za0, Real(alpha), row_partials_.data(), max_p_abs);
      const double r_norm2 = ordered_row_sum();
      if (!std::isfinite(r_norm2) || !std::isfinite(max_p_abs))
        throw qes::RuntimeError("MGCG breakdown: non-finite iterate at iteration " + std::to_string(it));

      iters = it;
      last_alpha = alpha;
      last_change = std::abs(alpha) * max_p_abs;
      rel_res = std::sqrt(r_norm2) / b_norm;
      if (completed_sweeps) completed_sweeps->store(iters, std::memory_order_relaxed);

      // The rule's own criterion first: a step that meets it is a rule stop even
      // at the floor.
      if (config.stop_rule == StopRule::LegacyTolerance) {
        if (last_change <= config.tolerance && rel_res <= 1e-3) {
          term = Termination::LegacyTolerance;
          break;
        }
      } else if (config.stop_rule == StopRule::VelocityEstimate) {
        // Gate the expensive max_face_step scan behind the O(1) energy-norm check.
        const double rel_energy = std::sqrt(rz / rz0);
        if (rel_energy <= vel_energy_tol) {
          last_face_dv = max_face_step(input, p0, alpha);
          face_dv_iteration = it;
          if (last_face_dv <= vel_face_tol) {
            term = Termination::VelocityEstimate;
            break;
          }
        }
      }
      // Arithmetic floor, for every rule (mgcg_floor_residual). Iterating past it
      // only adds rounding noise to the multipliers.
      if (rel_res <= floor_residual) {
        term = Termination::PrecisionFloor;
        break;
      }
      if (it == config.max_iterations) {
        // At the cap a change within tolerance is the multiplier rule's stop (as
        // SOR), even where the early-stop guard rel_res <= 1e-3 is not yet met.
        term = (config.stop_rule == StopRule::FixedSweeps) ? Termination::FixedBudget
             : (config.stop_rule == StopRule::LegacyTolerance && last_change <= config.tolerance)
                 ? Termination::LegacyTolerance : Termination::IterationLimit;
        break;
      }

      // Precondition: z = M^{-1} r (stored in za0), fused with rz_new = dot(r, z).
      const double rz_new = vcycle0_rz();
      require_positive_cg_scalar("r.z", rz_new, it);
      const double beta = rz_new / rz;
      require_positive_cg_scalar("beta", beta, it);
      const Real beta_r = Real(beta);
#pragma omp parallel for schedule(static)
      for (std::size_t i = 0; i < n0; ++i) {
        p0[i] = za0[i] + beta_r * p0[i];
      }
      rz = rz_new;
    }
  }
  // Every rule records the largest face-velocity change of the last step and
  // the rounding level of face velocities for this iterate (the SOR estimate
  // floor, estimate_floor_factor * eps * max|lambda| / h_min).
  double floor_face = 0.0;
  if (iters > 0) {
    if (face_dv_iteration != iters) last_face_dv = max_face_step(input, p0, last_alpha);
    double max_x = 0.0;
#pragma omp parallel for schedule(static) reduction(max : max_x)
    for (std::size_t i = 0; i < n0; ++i) max_x = std::max(max_x, std::abs(double(x0[i])));
    double h_min = std::min(double(domain_.dx()), double(domain_.dy()));
    for (int iz = 0; iz < nz0_; ++iz) h_min = std::min(h_min, double(dz_scale_[iz]));
    floor_face = estimate_floor_factor * eps_real * max_x / h_min;
  }
  report.sweeps_seconds = steady_now() - solve_t0;

  // Finalization reads only x: with release_iterates the rest goes first, so that
  // the output faces it may allocate do not coexist with them.
  if (config.release_iterates) release_iterates(true);
  // Fused finalization: project faces in registers, optionally write faces/centered/mass.
  const double fin_t0 = steady_now();
  if (compact_fine_)
    finalize_impl<true>(input, faces, centered, final_mass, centered_layers);
  else
    finalize_impl<false>(input, faces, centered, final_mass, centered_layers);
  report.finalization_seconds = steady_now() - fin_t0;
  if (config.release_iterates) release_iterates(false);

  // The velocity rule converges on its estimate or at the floor (as SOR); the
  // other rules keep the multiplier meaning, change <= tolerance (as SOR).
  const bool converged = config.stop_rule == StopRule::VelocityEstimate
      ? (term == Termination::VelocityEstimate || term == Termination::PrecisionFloor || term == Termination::Exact)
      : (term == Termination::Exact || last_change <= config.tolerance);
  report.diagnostics = {iters, last_change, config.tolerance, converged};
  report.termination = term;
  report.relative_residual = rel_res;
  report.final_face_change = last_face_dv;

  // MGCG records its outcome for every rule, so exact, floor and limit stops of
  // the multiplier rule stay distinguishable.
  EstimateReport est;
  est.options.enabled = true;
  est.options.reference_speed = config.reference_speed;
  est.options.tolerance = config.velocity_tolerance;
  est.options.interval = 1;
  est.checks = iters;
  est.residual_floor = (term == Termination::PrecisionFloor);
  if (iters > 0) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double speed = config.reference_speed;
    const double rel_face = speed > 0.0 ? last_face_dv / speed : nan;
    const double rel_floor = speed > 0.0 ? floor_face / speed : nan;
    est.history.push_back(EstimateCheck{iters, rel_face, nan, rel_face, rel_floor});
  }
  report.estimate = std::move(est);
  return report;
}

void require_positive_cg_scalar(const char *name, double value, int iteration) {
  if (std::isfinite(value) && value > 0.0) return;
  char text[160];
  std::snprintf(text, sizeof text, "MGCG breakdown: %s %s = %.6g at iteration %d",
                std::isfinite(value) ? "non-positive" : "non-finite", name, value, iteration);
  throw qes::RuntimeError(text);
}

template class MGCGSolver<float>;
template class MGCGSolver<double>;

} // namespace dtcc_qes::solver
