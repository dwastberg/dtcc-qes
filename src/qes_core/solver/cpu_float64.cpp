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

// Float64 arithmetic extracted from dtcc/precision_solver.cpp, itself derived
// from the QES stencil. Widening and statement boundaries are intentional.
#include "solver.h"
#include "util/QESException.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace dtcc_qes::solver {
namespace {
struct alignas(64) ThreadStat64 {
  double max_err = 0.0;
  int nonfinite = 0;
};

static inline void sor64_interior8(double *__restrict__ s,
                                   const double *__restrict__ r,
                                   const double *__restrict__ oe,
                                   const double *__restrict__ ow,
                                   const double *__restrict__ on,
                                   const double *__restrict__ os,
                                   const double *__restrict__ ou,
                                   const double *__restrict__ od,
                                   double fac, double one_minus_omega,
                                   double ae, double af, double ag, double ah, double am, double an) {
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#elif defined(__GNUC__)
#pragma GCC ivdep
#endif
  for (int u = 0; u < 8; ++u) {
    const double prev = s[u];
    const double neighbours = ae * oe[u] + af * ow[u] + ag * on[u] + ah * os[u] + am * ou[u] + an * od[u];
    s[u] = fac * (neighbours - r[u]) + one_minus_omega * prev;
  }
}

static inline void sor64_interior8_track(double *__restrict__ s,
                                         const double *__restrict__ r,
                                         const double *__restrict__ oe,
                                         const double *__restrict__ ow,
                                         const double *__restrict__ on,
                                         const double *__restrict__ os,
                                         const double *__restrict__ ou,
                                         const double *__restrict__ od,
                                         double fac, double one_minus_omega,
                                         double ae, double af, double ag, double ah, double am, double an,
                                         double &local_max, int &local_nf) {
  double errs[8];
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#elif defined(__GNUC__)
#pragma GCC ivdep
#endif
  for (int u = 0; u < 8; ++u) {
    const double prev = s[u];
    const double neighbours = ae * oe[u] + af * ow[u] + ag * on[u] + ah * os[u] + am * ou[u] + an * od[u];
    const double next = fac * (neighbours - r[u]) + one_minus_omega * prev;
    s[u] = next;
    errs[u] = std::abs(next - prev);
  }
  for (int u = 0; u < 8; ++u) {
    const double change = errs[u];
    local_nf |= !std::isfinite(change);
    local_max = std::max(local_max, change);
  }
}

#if (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__)) && !defined(__AVX2__)
#define DTCC_QES_HAS_AVX2_DISPATCH 1

static inline bool cpu_supports_avx2() {
  static const bool supported = (__builtin_cpu_supports("avx2") != 0);
  return supported;
}

__attribute__((noinline, target("avx2")))
static int sor64_interior8_run_avx2(int h, int h_end,
                                    const std::uint8_t *__restrict__ m_row,
                                    double *__restrict__ s_row,
                                    const double *__restrict__ r_row,
                                    const double *__restrict__ o_e,
                                    const double *__restrict__ o_w,
                                    const double *__restrict__ o_n,
                                    const double *__restrict__ o_s,
                                    const double *__restrict__ o_u,
                                    const double *__restrict__ o_d,
                                    double fac, double one_minus_omega,
                                    double ae, double af, double ag, double ah, double am, double an) {
  for (; h + 8 <= h_end; h += 8) {
    std::uint64_t m8;
    std::memcpy(&m8, m_row + h, 8);
    if (m8 != 0x3F3F3F3F3F3F3F3FULL) break;
    double *__restrict__ s = s_row + h;
    const double *__restrict__ r = r_row + h;
    const double *__restrict__ oe = o_e + h;
    const double *__restrict__ ow = o_w + h;
    const double *__restrict__ on = o_n + h;
    const double *__restrict__ os = o_s + h;
    const double *__restrict__ ou = o_u + h;
    const double *__restrict__ od = o_d + h;
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#elif defined(__GNUC__)
#pragma GCC ivdep
#endif
    for (int u = 0; u < 8; ++u) {
      const double prev = s[u];
      const double neighbours = ae * oe[u] + af * ow[u] + ag * on[u] + ah * os[u] + am * ou[u] + an * od[u];
      s[u] = fac * (neighbours - r[u]) + one_minus_omega * prev;
    }
  }
  return h;
}

__attribute__((noinline, target("avx2")))
static int sor64_interior8_track_run_avx2(int h, int h_end,
                                          const std::uint8_t *__restrict__ m_row,
                                          double *__restrict__ s_row,
                                          const double *__restrict__ r_row,
                                          const double *__restrict__ o_e,
                                          const double *__restrict__ o_w,
                                          const double *__restrict__ o_n,
                                          const double *__restrict__ o_s,
                                          const double *__restrict__ o_u,
                                          const double *__restrict__ o_d,
                                          double fac, double one_minus_omega,
                                          double ae, double af, double ag, double ah, double am, double an,
                                          double &local_max, int &local_nf) {
  double lmax = local_max;
  int lnf = local_nf;
  for (; h + 8 <= h_end; h += 8) {
    std::uint64_t m8;
    std::memcpy(&m8, m_row + h, 8);
    if (m8 != 0x3F3F3F3F3F3F3F3FULL) break;
    double *__restrict__ s = s_row + h;
    const double *__restrict__ r = r_row + h;
    const double *__restrict__ oe = o_e + h;
    const double *__restrict__ ow = o_w + h;
    const double *__restrict__ on = o_n + h;
    const double *__restrict__ os = o_s + h;
    const double *__restrict__ ou = o_u + h;
    const double *__restrict__ od = o_d + h;
    double errs[8];
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#elif defined(__GNUC__)
#pragma GCC ivdep
#endif
    for (int u = 0; u < 8; ++u) {
      const double prev = s[u];
      const double neighbours = ae * oe[u] + af * ow[u] + ag * on[u] + ah * os[u] + am * ou[u] + an * od[u];
      const double next = fac * (neighbours - r[u]) + one_minus_omega * prev;
      s[u] = next;
      errs[u] = std::abs(next - prev);
    }
    for (int u = 0; u < 8; ++u) {
      const double change = errs[u];
      lnf |= !std::isfinite(change);
      lmax = std::max(lmax, change);
    }
  }
  local_max = lmax;
  local_nf = lnf;
  return h;
}
#endif
} // namespace

template<class Real> template<bool Compact> void SolverState<Real>::rhs64() {
  const auto &d = domain;
  const auto &a = *fields_;
  auto &rhs = R;
  const double dx = d.dx(), dy = d.dy();
  const int cx = d.nx() - 1, cy = d.ny() - 1, cz = d.nz() - 1, nz = d.nz();
  const bool rb = order_ == SweepOrder::RedBlack;
#pragma omp parallel for collapse(2) schedule(static) if(rb)
  for (int k = 1; k < nz - 2; ++k)
    for (int j = 0; j < cy; ++j)
      for (int i = 0; i < cx; ++i) {
        const auto c = d.cell(i, j, k), f = d.face(i, j, k);
        const auto coeff = operator_.stencil<Compact>(c, k);
        const std::size_t dst = rb ? PoissonOperator::rb_index(i, j, k, cx, cy, cz) : std::size_t(c);
        rhs[dst] = -2.0 * ((double(coeff.e) * a.u0[f + 1] - double(coeff.f) * a.u0[f]) * dx
          + (double(coeff.g) * a.v0[f + d.nx()] - double(coeff.h) * a.v0[f]) * dy
          + double(coeff.m) * 0.5 * (double(d.dz_array[k]) + d.dz_array[k + 1]) * a.w0[f + d.nx() * d.ny()]
          - double(coeff.n) * 0.5 * (double(d.dz_array[k]) + d.dz_array[k - 1]) * a.w0[f]);
      }
}

// Lexicographic float64 kernel (normal layout).
template<class Real> template<bool Compact, bool Trend> Real SolverState<Real>::ordered64() {
  const auto &d = domain;
  auto &rhs = R;
  TrendTotals totals;
  double max_error = 0;
  int nonfinite = 0;
  for (int k = 1; k < d.nz() - 2; ++k)
    for (int j = 1; j < d.ny() - 2; ++j)
      for (int i = 1; i < d.nx() - 2; ++i) {
        const auto c = d.cell(i, j, k);
        const auto coeff = operator_.stencil<Compact>(c, k);
        const double neighbours = double(coeff.e) * lambda[d.cellAdd(c, 1, 0, 0)]
          + double(coeff.f) * lambda[d.cellAdd(c, -1, 0, 0)]
          + double(coeff.g) * lambda[d.cellAdd(c, 0, 1, 0)]
          + double(coeff.h) * lambda[d.cellAdd(c, 0, -1, 0)]
          + double(coeff.m) * lambda[d.cellAdd(c, 0, 0, 1)]
          + double(coeff.n) * lambda[d.cellAdd(c, 0, 0, -1)];
        const double next = factor<Compact>(c, k, coeff) * (neighbours - rhs[c]) + (1.0 - omega) * lambda[c];
        const double change = std::abs(next - lambda[c]);
        nonfinite |= !std::isfinite(change);
        max_error = std::max(max_error, change);
        if constexpr (Trend) add_residual(totals, c, k, coeff, lambda[c]);
        lambda[c] = next;
      }
  for (int j = 0; j < d.ny() - 1; ++j)
    for (int i = 0; i < d.nx() - 1; ++i)
      lambda[d.cell(i, j, 0)] = lambda[d.cell(i, j, 1)];
  if (nonfinite) throw qes::RuntimeError("Non-finite Lagrange multiplier change during solve");
  if constexpr (Trend) finish_residual(totals, iterations_ + 1);
  return max_error;
}

template<class Real>
template<bool Compact, bool Trend>
int SolverState<Real>::rb64_batch(int batch, bool check_legacy_stop, Real &out_last_change) {
  if (batch <= 0) {
    out_last_change = last_change_;
    return 0;
  }

  const int cx = domain.nx() - 1;
  const int cy = domain.ny() - 1;
  const int cz = domain.nz() - 1;
  const int k_begin = 1, k_end = cz - 1;
  const int j_begin = 1, j_end = cy - 1;

  double *lam_data = lambda.data();
  const double *rhs_data = R.data();
  const std::uint8_t *rb_masks = Compact ? operator_.rb_masks().data() : nullptr;
  const Stencil *tables = Compact ? operator_.tables().data() : nullptr;
  const double *factors = Compact ? factors_.data() : nullptr;
  const double one_minus_omega = 1.0 - omega;
#ifdef DTCC_QES_HAS_AVX2_DISPATCH
  const bool use_avx2 = cpu_supports_avx2();
#endif

  auto run_row = [&](int k, int j, int col, bool track, bool do_trend,
                     double &local_max, int &local_nf, TrendTotals &local_trend) {
    const int p = (j + k + col) & 1;
    const int h_start = 1 - p;
    const int h_end = cx >= 3 ? ((cx - p) >> 1) : h_start;
    if (h_start >= h_end) return;

    const std::size_t s_off = PoissonOperator::half_row_off(k, j, col, cx, cy, cz);
    const std::size_t oc_off = PoissonOperator::half_row_off(k, j, 1 - col, cx, cy, cz);
    const std::size_t on_off = PoissonOperator::half_row_off(k, j + 1, 1 - col, cx, cy, cz);
    const std::size_t os_off = PoissonOperator::half_row_off(k, j - 1, 1 - col, cx, cy, cz);
    const std::size_t ou_off = PoissonOperator::half_row_off(k + 1, j, 1 - col, cx, cy, cz);
    const std::size_t od_off = PoissonOperator::half_row_off(k - 1, j, 1 - col, cx, cy, cz);

    double *s_row = lam_data + s_off;
    const double *r_row = rhs_data + s_off;
    const double *o_e = lam_data + oc_off + p;
    const double *o_w = lam_data + oc_off + (p - 1);
    const double *o_n = lam_data + on_off;
    const double *o_s = lam_data + os_off;
    const double *o_u = lam_data + ou_off;
    const double *o_d = lam_data + od_off;

    if constexpr (Compact) {
      const std::uint8_t *m_row = rb_masks + s_off;
      const Stencil *k_tbl = tables + std::size_t(k) * 64;
      const double *k_fac = factors + std::size_t(k) * 64;
      const Stencil a63 = k_tbl[63];
      const double fac63 = k_fac[63];
      const double ae63 = double(a63.e), af63 = double(a63.f), ag63 = double(a63.g);
      const double ah63 = double(a63.h), am63 = double(a63.m), an63 = double(a63.n);

      int h = h_start;
      if (!do_trend) {
        if (!track) {
          while (h + 8 <= h_end) {
            std::uint64_t m8;
            std::memcpy(&m8, m_row + h, 8);
            if (m8 == 0x3F3F3F3F3F3F3F3FULL) {
#ifdef DTCC_QES_HAS_AVX2_DISPATCH
              if (use_avx2) {
                h = sor64_interior8_run_avx2(h, h_end, m_row, s_row, r_row, o_e, o_w, o_n, o_s, o_u, o_d,
                                             fac63, one_minus_omega, ae63, af63, ag63, ah63, am63, an63);
                continue;
              }
#endif
              sor64_interior8(s_row + h, r_row + h, o_e + h, o_w + h, o_n + h, o_s + h, o_u + h, o_d + h,
                              fac63, one_minus_omega, ae63, af63, ag63, ah63, am63, an63);
              h += 8;
            } else {
              for (int u = 0; u < 8; ++u) {
                const int hu = h + u;
                const std::uint8_t mk = m_row[hu];
                const Stencil &a = k_tbl[mk];
                const double prev = s_row[hu];
                const double neighbours = double(a.e) * o_e[hu] + double(a.f) * o_w[hu]
                  + double(a.g) * o_n[hu] + double(a.h) * o_s[hu]
                  + double(a.m) * o_u[hu] + double(a.n) * o_d[hu];
                s_row[hu] = k_fac[mk] * (neighbours - r_row[hu]) + one_minus_omega * prev;
              }
              h += 8;
            }
          }
          for (; h < h_end; ++h) {
            const std::uint8_t mk = m_row[h];
            const Stencil &a = k_tbl[mk];
            const double prev = s_row[h];
            const double neighbours = double(a.e) * o_e[h] + double(a.f) * o_w[h]
              + double(a.g) * o_n[h] + double(a.h) * o_s[h]
              + double(a.m) * o_u[h] + double(a.n) * o_d[h];
            s_row[h] = k_fac[mk] * (neighbours - r_row[h]) + one_minus_omega * prev;
          }
        } else {
          while (h + 8 <= h_end) {
            std::uint64_t m8;
            std::memcpy(&m8, m_row + h, 8);
            if (m8 == 0x3F3F3F3F3F3F3F3FULL) {
#ifdef DTCC_QES_HAS_AVX2_DISPATCH
              if (use_avx2) {
                h = sor64_interior8_track_run_avx2(h, h_end, m_row, s_row, r_row, o_e, o_w, o_n, o_s, o_u, o_d,
                                                   fac63, one_minus_omega, ae63, af63, ag63, ah63, am63, an63,
                                                   local_max, local_nf);
                continue;
              }
#endif
              sor64_interior8_track(s_row + h, r_row + h, o_e + h, o_w + h, o_n + h, o_s + h, o_u + h, o_d + h,
                                    fac63, one_minus_omega, ae63, af63, ag63, ah63, am63, an63,
                                    local_max, local_nf);
              h += 8;
            } else {
              for (int u = 0; u < 8; ++u) {
                const int hu = h + u;
                const std::uint8_t mk = m_row[hu];
                const Stencil &a = k_tbl[mk];
                const double prev = s_row[hu];
                const double neighbours = double(a.e) * o_e[hu] + double(a.f) * o_w[hu]
                  + double(a.g) * o_n[hu] + double(a.h) * o_s[hu]
                  + double(a.m) * o_u[hu] + double(a.n) * o_d[hu];
                const double next = k_fac[mk] * (neighbours - r_row[hu]) + one_minus_omega * prev;
                const double change = std::abs(next - prev);
                local_nf |= !std::isfinite(change);
                local_max = std::max(local_max, change);
                s_row[hu] = next;
              }
              h += 8;
            }
          }
          for (; h < h_end; ++h) {
            const std::uint8_t mk = m_row[h];
            const Stencil &a = k_tbl[mk];
            const double prev = s_row[h];
            const double neighbours = double(a.e) * o_e[h] + double(a.f) * o_w[h]
              + double(a.g) * o_n[h] + double(a.h) * o_s[h]
              + double(a.m) * o_u[h] + double(a.n) * o_d[h];
            const double next = k_fac[mk] * (neighbours - r_row[h]) + one_minus_omega * prev;
            const double change = std::abs(next - prev);
            local_nf |= !std::isfinite(change);
            local_max = std::max(local_max, change);
            s_row[h] = next;
          }
        }
      } else {
        const std::size_t orig_row = (std::size_t(k) * cy + j) * cx;
        for (; h < h_end; ++h) {
          const std::uint8_t mk = m_row[h];
          const Stencil &a = k_tbl[mk];
          const double prev = s_row[h];
          const double le = o_e[h], lw = o_w[h], ln = o_n[h], ls = o_s[h], lu = o_u[h], ld = o_d[h];
          const double rv = r_row[h];
          const double neighbours = double(a.e) * le + double(a.f) * lw
            + double(a.g) * ln + double(a.h) * ls + double(a.m) * lu + double(a.n) * ld;
          const double next = k_fac[mk] * (neighbours - rv) + one_minus_omega * prev;
          const double change = std::abs(next - prev);
          local_nf |= !std::isfinite(change);
          local_max = std::max(local_max, change);
          add_residual_values(local_trend, orig_row + std::size_t(2 * h + p), k, a,
                              le, lw, ln, ls, lu, ld, rv, prev);
          s_row[h] = next;
        }
      }
    } else {
      const std::size_t orig_row = (std::size_t(k) * cy + j) * cx;
      for (int h = h_start; h < h_end; ++h) {
        const std::size_t orig_c = orig_row + std::size_t(2 * h + p);
        const auto a = operator_.stencil<false>(orig_c, k);
        const double prev = s_row[h];
        const double le = o_e[h], lw = o_w[h], ln = o_n[h], ls = o_s[h], lu = o_u[h], ld = o_d[h];
        const double rv = r_row[h];
        const double neighbours = double(a.e) * le + double(a.f) * lw
          + double(a.g) * ln + double(a.h) * ls + double(a.m) * lu + double(a.n) * ld;
        const double next = factor<false>(orig_c, k, a) * (neighbours - rv) + one_minus_omega * prev;
        if (track) {
          const double change = std::abs(next - prev);
          local_nf |= !std::isfinite(change);
          local_max = std::max(local_max, change);
        }
        if (do_trend) {
          add_residual_values(local_trend, orig_c, k, a, le, lw, ln, ls, lu, ld, rv, prev);
        }
        s_row[h] = next;
      }
    }

    if (k == 1) {
      std::memcpy(lam_data + od_off + h_start, s_row + h_start,
                  std::size_t(h_end - h_start) * sizeof(double));
    }
  };

#ifdef _OPENMP
  const int max_threads = std::max(1, omp_get_max_threads());
#else
  const int max_threads = 1;
#endif
  std::vector<ThreadStat64> stats(static_cast<std::size_t>(max_threads));
  TrendTotals totals;
  int executed = 0;
  double final_max = 0.0;
  int final_nf = 0;
  bool stop = false;
  const int k_count = std::max(0, k_end - k_begin);
  const int j_count = std::max(0, j_end - j_begin);

#pragma omp parallel default(none) shared(batch, check_legacy_stop, k_begin, k_end, j_begin, j_end, k_count, j_count, \
                                          stats, totals, executed, final_max, final_nf, stop, run_row, completed_sweeps_, \
                                          iterations_, tolerance_)
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
    const int nthreads = omp_get_num_threads();
#else
    const int tid = 0;
    const int nthreads = 1;
#endif
    for (int s = 0; s < batch; ++s) {
      if (stop) break;
      const bool track = check_legacy_stop || (s == batch - 1);
      const bool do_trend = Trend && (s == batch - 1);
      double local_max = 0.0;
      int local_nf = 0;
      TrendTotals local_trend;

      if (k_count > 0 && j_count > 0) {
#pragma omp for collapse(2) schedule(guided, 4)
        for (int k = k_begin; k < k_end; ++k) {
          for (int j = j_begin; j < j_end; ++j) {
            run_row(k, j, 0, track, do_trend, local_max, local_nf, local_trend);
          }
        }
        if (!track && !do_trend) {
#pragma omp for collapse(2) schedule(guided, 4)
          for (int k = k_begin; k < k_end; ++k) {
            for (int j = j_begin; j < j_end; ++j) {
              run_row(k, j, 1, false, false, local_max, local_nf, local_trend);
            }
          }
#pragma omp master
          {
            if (completed_sweeps_)
              completed_sweeps_->store(iterations_ + s + 1, std::memory_order_relaxed);
          }
        } else {
#pragma omp for collapse(2) schedule(guided, 4) nowait
          for (int k = k_begin; k < k_end; ++k) {
            for (int j = j_begin; j < j_end; ++j) {
              run_row(k, j, 1, track, do_trend, local_max, local_nf, local_trend);
            }
          }
          stats[static_cast<std::size_t>(tid)] = {local_max, local_nf};
          if (do_trend) {
#pragma omp critical(dtcc_qes_trend)
            totals.merge(local_trend);
          }
#pragma omp barrier
#pragma omp single
          {
            double smax = 0.0;
            int snf = 0;
            for (int t = 0; t < nthreads; ++t) {
              if (stats[static_cast<std::size_t>(t)].max_err > smax)
                smax = stats[static_cast<std::size_t>(t)].max_err;
              snf |= stats[static_cast<std::size_t>(t)].nonfinite;
            }
            executed = s + 1;
            final_max = smax;
            final_nf |= snf;
            if (completed_sweeps_)
              completed_sweeps_->store(iterations_ + executed, std::memory_order_relaxed);
            if (snf || (check_legacy_stop && std::isfinite(smax) && smax <= tolerance_))
              stop = true;
          }
        }
      } else {
#pragma omp single
        {
          executed = s + 1;
          final_max = 0.0;
          if (completed_sweeps_)
            completed_sweeps_->store(iterations_ + executed, std::memory_order_relaxed);
          if (check_legacy_stop && 0.0 <= tolerance_) stop = true;
        }
      }
    }
  }

  if (final_nf) throw qes::RuntimeError("Non-finite Lagrange multiplier change during solve");
  if constexpr (Trend) finish_residual(totals, iterations_ + executed);
  out_last_change = final_max;
  return executed;
}

template<> void SolverState<double>::build_rhs() {
  if (operator_.compact()) rhs64<true>(); else rhs64<false>();
}
template<> double SolverState<double>::sweep_red_black() {
  double change = 0.0;
  sweep_red_black_batch(1, false, collect_residual_, change);
  return change;
}
template<> int SolverState<double>::sweep_red_black_batch(int batch, bool check_legacy_stop,
                                                          bool collect_trend_on_last, double &out_last_change) {
  if (collect_trend_on_last)
    return operator_.compact() ? rb64_batch<true, true>(batch, check_legacy_stop, out_last_change)
                               : rb64_batch<false, true>(batch, check_legacy_stop, out_last_change);
  return operator_.compact() ? rb64_batch<true, false>(batch, check_legacy_stop, out_last_change)
                             : rb64_batch<false, false>(batch, check_legacy_stop, out_last_change);
}
template<> double SolverState<double>::sweep_lexicographic() {
  if (collect_residual_) return operator_.compact() ? ordered64<true, true>() : ordered64<false, true>();
  return operator_.compact() ? ordered64<true, false>() : ordered64<false, false>();
}
template<> float SolverState<double>::corrected_face(int component, int i, int j, int k) const {
  const auto &d = domain;
  const auto &a = *fields_;
  const auto c = d.cell(i, j, k), f = d.face(i, j, k);
  const auto coeff = operator_.stencil(c, k);
  const double dx = d.dx(), dy = d.dy();
  const auto idx = cell_index(i, j, k);
  if (component == 0) return float(double(a.u0[f]) + 0.5 * double(coeff.f) * dx * (lambda[idx] - lambda[cell_index(i - 1, j, k)]));
  if (component == 1) return float(double(a.v0[f]) + 0.5 * double(coeff.h) * dy * (lambda[idx] - lambda[cell_index(i, j - 1, k)]));
  return float(double(a.w0[f]) + 0.5 * double(coeff.n) * double(d.dz_array[k])
                     * (lambda[idx] - lambda[cell_index(i, j, k - 1)]));
}
}
