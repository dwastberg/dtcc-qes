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

// Phase extraction of the QES float32 CPU kernels. Expressions and statement
// boundaries below deliberately retain the original arithmetic.
#include "solver.h"
#include "util/QESException.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <math.h>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace dtcc_qes::solver {
namespace {
struct alignas(64) ThreadStat32 {
  float max_err = 0.0f;
  int nonfinite = 0;
};

static inline void sor32_interior8(float *__restrict__ s,
                                   const float *__restrict__ r,
                                   const float *__restrict__ oe,
                                   const float *__restrict__ ow,
                                   const float *__restrict__ on,
                                   const float *__restrict__ os,
                                   const float *__restrict__ ou,
                                   const float *__restrict__ od,
                                   float fac, float one_minus_omega,
                                   float ae, float af, float ag, float ah, float am, float an) {
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#elif defined(__GNUC__)
#pragma GCC ivdep
#endif
  for (int u = 0; u < 8; ++u) {
    const float prev = s[u];
    s[u] = fac * (ae * oe[u] + af * ow[u] + ag * on[u] + ah * os[u] + am * ou[u] + an * od[u] - r[u])
           + one_minus_omega * prev;
  }
}

static inline void sor32_interior8_track(float *__restrict__ s,
                                         const float *__restrict__ r,
                                         const float *__restrict__ oe,
                                         const float *__restrict__ ow,
                                         const float *__restrict__ on,
                                         const float *__restrict__ os,
                                         const float *__restrict__ ou,
                                         const float *__restrict__ od,
                                         float fac, float one_minus_omega,
                                         float ae, float af, float ag, float ah, float am, float an,
                                         float &local_max, int &local_nf) {
  float errs[8];
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#elif defined(__GNUC__)
#pragma GCC ivdep
#endif
  for (int u = 0; u < 8; ++u) {
    const float prev = s[u];
    const float next = fac * (ae * oe[u] + af * ow[u] + ag * on[u] + ah * os[u] + am * ou[u] + an * od[u] - r[u])
                       + one_minus_omega * prev;
    s[u] = next;
    errs[u] = fabsf(next - prev);
  }
  for (int u = 0; u < 8; ++u) {
    const float err = errs[u];
    if (!std::isfinite(err)) local_nf = 1;
    if (err > local_max) local_max = err;
  }
}

#if (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__)) && !defined(__AVX2__)
#define DTCC_QES_HAS_AVX2_DISPATCH 1

static inline bool cpu_supports_avx2() {
  static const bool supported = (__builtin_cpu_supports("avx2") != 0);
  return supported;
}

__attribute__((noinline, target("avx2")))
static int sor32_interior8_run_avx2(int h, int h_end,
                                    const std::uint8_t *__restrict__ m_row,
                                    float *__restrict__ s_row,
                                    const float *__restrict__ r_row,
                                    const float *__restrict__ o_e,
                                    const float *__restrict__ o_w,
                                    const float *__restrict__ o_n,
                                    const float *__restrict__ o_s,
                                    const float *__restrict__ o_u,
                                    const float *__restrict__ o_d,
                                    float fac, float one_minus_omega,
                                    float ae, float af, float ag, float ah, float am, float an) {
  for (; h + 8 <= h_end; h += 8) {
    std::uint64_t m8;
    std::memcpy(&m8, m_row + h, 8);
    if (m8 != 0x3F3F3F3F3F3F3F3FULL) break;
    float *__restrict__ s = s_row + h;
    const float *__restrict__ r = r_row + h;
    const float *__restrict__ oe = o_e + h;
    const float *__restrict__ ow = o_w + h;
    const float *__restrict__ on = o_n + h;
    const float *__restrict__ os = o_s + h;
    const float *__restrict__ ou = o_u + h;
    const float *__restrict__ od = o_d + h;
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#elif defined(__GNUC__)
#pragma GCC ivdep
#endif
    for (int u = 0; u < 8; ++u) {
      const float prev = s[u];
      s[u] = fac * (ae * oe[u] + af * ow[u] + ag * on[u] + ah * os[u] + am * ou[u] + an * od[u] - r[u])
             + one_minus_omega * prev;
    }
  }
  return h;
}

__attribute__((noinline, target("avx2")))
static int sor32_interior8_track_run_avx2(int h, int h_end,
                                          const std::uint8_t *__restrict__ m_row,
                                          float *__restrict__ s_row,
                                          const float *__restrict__ r_row,
                                          const float *__restrict__ o_e,
                                          const float *__restrict__ o_w,
                                          const float *__restrict__ o_n,
                                          const float *__restrict__ o_s,
                                          const float *__restrict__ o_u,
                                          const float *__restrict__ o_d,
                                          float fac, float one_minus_omega,
                                          float ae, float af, float ag, float ah, float am, float an,
                                          float &local_max, int &local_nf) {
  float lmax = local_max;
  int lnf = local_nf;
  for (; h + 8 <= h_end; h += 8) {
    std::uint64_t m8;
    std::memcpy(&m8, m_row + h, 8);
    if (m8 != 0x3F3F3F3F3F3F3F3FULL) break;
    float *__restrict__ s = s_row + h;
    const float *__restrict__ r = r_row + h;
    const float *__restrict__ oe = o_e + h;
    const float *__restrict__ ow = o_w + h;
    const float *__restrict__ on = o_n + h;
    const float *__restrict__ os = o_s + h;
    const float *__restrict__ ou = o_u + h;
    const float *__restrict__ od = o_d + h;
    float errs[8];
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#elif defined(__GNUC__)
#pragma GCC ivdep
#endif
    for (int u = 0; u < 8; ++u) {
      const float prev = s[u];
      const float next = fac * (ae * oe[u] + af * ow[u] + ag * on[u] + ah * os[u] + am * ou[u] + an * od[u] - r[u])
                         + one_minus_omega * prev;
      s[u] = next;
      errs[u] = fabsf(next - prev);
    }
    for (int u = 0; u < 8; ++u) {
      const float err = errs[u];
      if (!std::isfinite(err)) lnf = 1;
      if (err > lmax) lmax = err;
    }
  }
  local_max = lmax;
  local_nf = lnf;
  return h;
}
#endif
} // namespace

template<class Real> template<bool Compact> void SolverState<Real>::rhs32() {
  const auto *WGD = &*fields_;
  const int nx = domain.nx(), ny = domain.ny(), nz = domain.nz();
  const int cx = nx - 1, cy = ny - 1, cz = nz - 1;
  const bool rb = order_ == SweepOrder::RedBlack;
  const float neg2_alpha1_sq = -2.0f * float(alpha1) * float(alpha1);
#pragma omp parallel for collapse(2) schedule(static) if(rb) default(none) shared(WGD, R, nx, ny, nz, cx, cy, cz, rb, neg2_alpha1_sq)
  for (int k = 1; k < nz - 2; ++k) {
    for (int j = 0; j < cy; ++j) {
      for (int i = 0; i < cx; ++i) {
        const long icell_cent = domain.cell(i, j, k);
        const auto a = operator_.stencil<Compact>(icell_cent, k);
        const long icell_face = domain.face(i, j, k);
        const std::size_t dst = rb ? PoissonOperator::rb_index(i, j, k, cx, cy, cz)
                                   : std::size_t(icell_cent);
        // Calculate divergence of initial velocity field
        // m/n already include 1/(dz * centre separation). Cancel only the
        // centre separation here, retaining 1/dz for the vertical divergence.
        R[dst] = neg2_alpha1_sq
                   * (((a.e * WGD->u0[domain.faceAdd(icell_face, 1, 0, 0)]
                        - a.f * WGD->u0[icell_face])
                       * domain.dx())
                      + ((a.g * WGD->v0[domain.faceAdd(icell_face, 0, 1, 0)]
                          - a.h * WGD->v0[icell_face])
                         * domain.dy())
                      + ((a.m * 0.5 * (domain.dz_array[k] + domain.dz_array[k + 1])
                            * WGD->w0[domain.faceAdd(icell_face, 0, 0, 1)]
                          - a.n * 0.5f * (domain.dz_array[k] + domain.dz_array[k - 1])
                              * WGD->w0[icell_face])));
      }
    }
  }
}

template<class Real> template<bool Compact, bool Trend> Real SolverState<Real>::lex32() {
  long icell_cent;
  float error, max_error = 0;
  TrendTotals totals;
  int nonfinite = 0;

  // main SOR formulation loop
  for (int k = 1; k < domain.nz() - 2; ++k) {
    for (int j = 1; j < domain.ny() - 2; ++j) {
      for (int i = 1; i < domain.nx() - 2; ++i) {
        icell_cent = domain.cell(i, j, k);
        const auto a = operator_.stencil<Compact>(icell_cent, k);
        const float previous = lambda[icell_cent];
        const float next = factor<Compact>(icell_cent, k, a)
                               * (a.e * lambda[domain.cellAdd(icell_cent, 1, 0, 0)]
                                  + a.f * lambda[domain.cellAdd(icell_cent, -1, 0, 0)]
                                  + a.g * lambda[domain.cellAdd(icell_cent, 0, 1, 0)]
                                  + a.h * lambda[domain.cellAdd(icell_cent, 0, -1, 0)]
                                  + a.m * lambda[domain.cellAdd(icell_cent, 0, 0, 1)]
                                  + a.n * lambda[domain.cellAdd(icell_cent, 0, 0, -1)] - R[icell_cent])
                             + (1.0f - omega) * lambda[icell_cent]; // SOR formulation
        if constexpr (Trend) add_residual(totals, icell_cent, k, a, previous);
        lambda[icell_cent] = next;
        error = fabs(next - previous);
        if (!std::isfinite(error)) nonfinite = 1;
        if (error > max_error) max_error = error;
      }
    }
  }

  // Mirror boundary condition (lambda (@k=0) = lambda (@k=1))
  for (int j = 0; j < domain.ny() - 1; ++j) {
    for (int i = 0; i < domain.nx() - 1; ++i) {
      icell_cent = domain.cell(i, j, 0);
      lambda[icell_cent] = lambda[domain.cellAdd(icell_cent, 0, 0, 1)];
    }
  }

  if (nonfinite)
    throw qes::RuntimeError("Non-finite Lagrange multiplier change during solve");
  if constexpr (Trend) finish_residual(totals, iterations_ + 1);
  return max_error;
}

template<class Real>
template<bool Compact, bool Trend>
int SolverState<Real>::rb32_batch(int batch, bool check_legacy_stop, Real &out_last_change) {
  if (batch <= 0) {
    out_last_change = last_change_;
    return 0;
  }

  const int cx = domain.nx() - 1;
  const int cy = domain.ny() - 1;
  const int cz = domain.nz() - 1;
  const int k_begin = 1, k_end = cz - 1; // [1, nz - 2)
  const int j_begin = 1, j_end = cy - 1; // [1, ny - 2)

  float *lam_data = lambda.data();
  const float *rhs_data = R.data();
  const std::uint8_t *rb_masks = Compact ? operator_.rb_masks().data() : nullptr;
  const Stencil *tables = Compact ? operator_.tables().data() : nullptr;
  const float *factors = Compact ? factors_.data() : nullptr;
  const float one_minus_omega = 1.0f - omega;
#ifdef DTCC_QES_HAS_AVX2_DISPATCH
  const bool use_avx2 = cpu_supports_avx2();
#endif

  auto run_row = [&](int k, int j, int col, bool track, bool do_trend,
                     float &local_max, int &local_nf, TrendTotals &local_trend) {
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

    float *s_row = lam_data + s_off;
    const float *r_row = rhs_data + s_off;
    const float *o_e = lam_data + oc_off + p;
    const float *o_w = lam_data + oc_off + (p - 1);
    const float *o_n = lam_data + on_off;
    const float *o_s = lam_data + os_off;
    const float *o_u = lam_data + ou_off;
    const float *o_d = lam_data + od_off;

    if constexpr (Compact) {
      const std::uint8_t *m_row = rb_masks + s_off;
      const Stencil *k_tbl = tables + std::size_t(k) * 64;
      const float *k_fac = factors + std::size_t(k) * 64;
      const Stencil a63 = k_tbl[63];
      const float fac63 = k_fac[63];
      const float ae63 = a63.e, af63 = a63.f, ag63 = a63.g, ah63 = a63.h, am63 = a63.m, an63 = a63.n;

      int h = h_start;
      if (!do_trend) {
        if (!track) {
          while (h + 8 <= h_end) {
            std::uint64_t m8;
            std::memcpy(&m8, m_row + h, 8);
            if (m8 == 0x3F3F3F3F3F3F3F3FULL) {
#ifdef DTCC_QES_HAS_AVX2_DISPATCH
              if (use_avx2) {
                h = sor32_interior8_run_avx2(h, h_end, m_row, s_row, r_row, o_e, o_w, o_n, o_s, o_u, o_d,
                                             fac63, one_minus_omega, ae63, af63, ag63, ah63, am63, an63);
                continue;
              }
#endif
              sor32_interior8(s_row + h, r_row + h, o_e + h, o_w + h, o_n + h, o_s + h, o_u + h, o_d + h,
                              fac63, one_minus_omega, ae63, af63, ag63, ah63, am63, an63);
              h += 8;
            } else {
              for (int u = 0; u < 8; ++u) {
                const int hu = h + u;
                const std::uint8_t mk = m_row[hu];
                const Stencil &a = k_tbl[mk];
                const float prev = s_row[hu];
                s_row[hu] = k_fac[mk]
                                * (a.e * o_e[hu] + a.f * o_w[hu]
                                   + a.g * o_n[hu] + a.h * o_s[hu]
                                   + a.m * o_u[hu] + a.n * o_d[hu] - r_row[hu])
                              + one_minus_omega * prev;
              }
              h += 8;
            }
          }
          for (; h < h_end; ++h) {
            const std::uint8_t mk = m_row[h];
            const Stencil &a = k_tbl[mk];
            const float prev = s_row[h];
            s_row[h] = k_fac[mk]
                           * (a.e * o_e[h] + a.f * o_w[h]
                              + a.g * o_n[h] + a.h * o_s[h]
                              + a.m * o_u[h] + a.n * o_d[h] - r_row[h])
                         + one_minus_omega * prev;
          }
        } else {
          while (h + 8 <= h_end) {
            std::uint64_t m8;
            std::memcpy(&m8, m_row + h, 8);
            if (m8 == 0x3F3F3F3F3F3F3F3FULL) {
#ifdef DTCC_QES_HAS_AVX2_DISPATCH
              if (use_avx2) {
                h = sor32_interior8_track_run_avx2(h, h_end, m_row, s_row, r_row, o_e, o_w, o_n, o_s, o_u, o_d,
                                                   fac63, one_minus_omega, ae63, af63, ag63, ah63, am63, an63,
                                                   local_max, local_nf);
                continue;
              }
#endif
              sor32_interior8_track(s_row + h, r_row + h, o_e + h, o_w + h, o_n + h, o_s + h, o_u + h, o_d + h,
                                    fac63, one_minus_omega, ae63, af63, ag63, ah63, am63, an63,
                                    local_max, local_nf);
              h += 8;
            } else {
              for (int u = 0; u < 8; ++u) {
                const int hu = h + u;
                const std::uint8_t mk = m_row[hu];
                const Stencil &a = k_tbl[mk];
                const float prev = s_row[hu];
                const float next = k_fac[mk]
                                       * (a.e * o_e[hu] + a.f * o_w[hu]
                                          + a.g * o_n[hu] + a.h * o_s[hu]
                                          + a.m * o_u[hu] + a.n * o_d[hu] - r_row[hu])
                                     + one_minus_omega * prev;
                s_row[hu] = next;
                const float err = fabsf(next - prev);
                if (!std::isfinite(err)) local_nf = 1;
                if (err > local_max) local_max = err;
              }
              h += 8;
            }
          }
          for (; h < h_end; ++h) {
            const std::uint8_t mk = m_row[h];
            const Stencil &a = k_tbl[mk];
            const float prev = s_row[h];
            const float next = k_fac[mk]
                                   * (a.e * o_e[h] + a.f * o_w[h]
                                      + a.g * o_n[h] + a.h * o_s[h]
                                      + a.m * o_u[h] + a.n * o_d[h] - r_row[h])
                                 + one_minus_omega * prev;
            s_row[h] = next;
            const float err = fabsf(next - prev);
            if (!std::isfinite(err)) local_nf = 1;
            if (err > local_max) local_max = err;
          }
        }
      } else {
        const std::size_t orig_row = (std::size_t(k) * cy + j) * cx;
        for (; h < h_end; ++h) {
          const std::uint8_t mk = m_row[h];
          const Stencil &a = k_tbl[mk];
          const float prev = s_row[h];
          const float le = o_e[h], lw = o_w[h], ln = o_n[h], ls = o_s[h], lu = o_u[h], ld = o_d[h];
          const float rv = r_row[h];
          const float next = k_fac[mk]
                                 * (a.e * le + a.f * lw + a.g * ln + a.h * ls + a.m * lu + a.n * ld - rv)
                               + one_minus_omega * prev;
          add_residual_values(local_trend, orig_row + std::size_t(2 * h + p), k, a,
                              le, lw, ln, ls, lu, ld, rv, prev);
          s_row[h] = next;
          const float err = fabsf(next - prev);
          if (!std::isfinite(err)) local_nf = 1;
          if (err > local_max) local_max = err;
        }
      }
    } else {
      const std::size_t orig_row = (std::size_t(k) * cy + j) * cx;
      for (int h = h_start; h < h_end; ++h) {
        const std::size_t orig_c = orig_row + std::size_t(2 * h + p);
        const auto a = operator_.stencil<false>(orig_c, k);
        const float prev = s_row[h];
        const float le = o_e[h], lw = o_w[h], ln = o_n[h], ls = o_s[h], lu = o_u[h], ld = o_d[h];
        const float rv = r_row[h];
        const float next = factor<false>(orig_c, k, a)
                               * (a.e * le + a.f * lw + a.g * ln + a.h * ls + a.m * lu + a.n * ld - rv)
                             + one_minus_omega * prev;
        if (do_trend) {
          add_residual_values(local_trend, orig_c, k, a, le, lw, ln, ls, lu, ld, rv, prev);
        }
        s_row[h] = next;
        if (track) {
          const float err = fabsf(next - prev);
          if (!std::isfinite(err)) local_nf = 1;
          if (err > local_max) local_max = err;
        }
      }
    }

    // Fuse k=0 mirror boundary condition into k=1 update (bit-exact; zero data race).
    if (k == 1) {
      std::memcpy(lam_data + od_off + h_start, s_row + h_start,
                  std::size_t(h_end - h_start) * sizeof(float));
    }
  };

#ifdef _OPENMP
  const int max_threads = std::max(1, omp_get_max_threads());
#else
  const int max_threads = 1;
#endif
  std::vector<ThreadStat32> stats(static_cast<std::size_t>(max_threads));
  TrendTotals totals;
  int executed = 0;
  float final_max = 0.0f;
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
      float local_max = 0.0f;
      int local_nf = 0;
      TrendTotals local_trend;

      if (k_count > 0 && j_count > 0) {
        // Red nodes pass
#pragma omp for collapse(2) schedule(guided, 4)
        for (int k = k_begin; k < k_end; ++k) {
          for (int j = j_begin; j < j_end; ++j) {
            run_row(k, j, 0, track, do_trend, local_max, local_nf, local_trend);
          }
        }
        // Implicit barrier #1

        // Black nodes pass
        if (!track && !do_trend) {
#pragma omp for collapse(2) schedule(guided, 4)
          for (int k = k_begin; k < k_end; ++k) {
            for (int j = j_begin; j < j_end; ++j) {
              run_row(k, j, 1, false, false, local_max, local_nf, local_trend);
            }
          }
          // Implicit barrier #2 (only 2 barriers per intermediate sweep!)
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
            float smax = 0.0f;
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
          final_max = 0.0f;
          if (completed_sweeps_)
            completed_sweeps_->store(iterations_ + executed, std::memory_order_relaxed);
          if (check_legacy_stop && 0.0f <= tolerance_) stop = true;
        }
      }
    }
  }

  if (final_nf)
    throw qes::RuntimeError("Non-finite Lagrange multiplier change during solve");
  if constexpr (Trend) finish_residual(totals, iterations_ + executed);
  out_last_change = final_max;
  return executed;
}

template<> void SolverState<float>::build_rhs() {
  if (operator_.compact()) rhs32<true>(); else rhs32<false>();
}
template<> float SolverState<float>::sweep_lexicographic() {
  if (collect_residual_) return operator_.compact() ? lex32<true, true>() : lex32<false, true>();
  return operator_.compact() ? lex32<true, false>() : lex32<false, false>();
}
template<> float SolverState<float>::sweep_red_black() {
  float change = 0.0f;
  sweep_red_black_batch(1, false, collect_residual_, change);
  return change;
}
template<> int SolverState<float>::sweep_red_black_batch(int batch, bool check_legacy_stop,
                                                         bool collect_trend_on_last, float &out_last_change) {
  if (collect_trend_on_last)
    return operator_.compact() ? rb32_batch<true, true>(batch, check_legacy_stop, out_last_change)
                               : rb32_batch<false, true>(batch, check_legacy_stop, out_last_change);
  return operator_.compact() ? rb32_batch<true, false>(batch, check_legacy_stop, out_last_change)
                             : rb32_batch<false, false>(batch, check_legacy_stop, out_last_change);
}
template<> float SolverState<float>::corrected_face(int component, int i, int j, int k) const {
  const auto *WGD = &*fields_;
  const auto icell_cent = domain.cell(i, j, k), icell_face = domain.face(i, j, k);
  const auto a = operator_.stencil(icell_cent, k);
  const auto idx = cell_index(i, j, k);
  if (component == 0) {
    const float alpha1_sq = float(alpha1) * float(alpha1);
    return WGD->u0[icell_face]
           + (1.0f / (2.0f * alpha1_sq)) * a.f * domain.dx()
               * (lambda[idx] - lambda[cell_index(i - 1, j, k)]);
  }
  if (component == 1) {
    const float alpha1_sq = float(alpha1) * float(alpha1);
    return WGD->v0[icell_face]
           + (1.0f / (2.0f * alpha1_sq)) * a.h * domain.dy()
               * (lambda[idx] - lambda[cell_index(i, j - 1, k)]);
  }
  const float alpha2_sq = float(alpha2) * float(alpha2);
  return WGD->w0[icell_face]
         + (1.0f / (2.0f * alpha2_sq)) * a.n * domain.dz_array[k]
             * (lambda[idx] - lambda[cell_index(i, j, k - 1)]);
}
}
