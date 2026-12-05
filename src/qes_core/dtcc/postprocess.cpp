// SPDX-License-Identifier: GPL-3.0-only
#include "api/postprocess.h"
#include "api/stress_validity.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>

namespace dtcc_qes {
namespace {

inline double safe_speed3(double u, double v, double w) noexcept
{
  const double m = std::max({std::abs(u), std::abs(v), std::abs(w)});
  if (m > 1e-100 && m < 1e100) {
    return std::sqrt(u * u + v * v + w * w);
  }
  return std::hypot(u, v, w);
}

template <typename T>
void stress_validity_batch_impl(const T *stress, std::size_t n,
                                std::uint8_t *valid, double *tolerance) noexcept
{
  const std::ptrdiff_t count = static_cast<std::ptrdiff_t>(n);
#pragma omp parallel for schedule(static) if (count >= 16384)
  for (std::ptrdiff_t i = 0; i < count; ++i) {
    const StressValidity v = stress_validity_t<T>(stress + static_cast<std::size_t>(i) * 6);
    valid[i] = v.valid ? 1u : 0u;
    tolerance[i] = v.tolerance;
  }
}

template <typename T>
void speed_batch_impl(const T *velocity, std::size_t n, double *out) noexcept
{
  const std::ptrdiff_t count = static_cast<std::ptrdiff_t>(n);
#pragma omp parallel for schedule(static) if (count >= 32768)
  for (std::ptrdiff_t i = 0; i < count; ++i) {
    const std::size_t base = static_cast<std::size_t>(i) * 3;
    out[i] = safe_speed3(double(velocity[base]), double(velocity[base + 1]), double(velocity[base + 2]));
  }
}

template <typename T>
void physical_k_batch_impl(const T *stress, const std::uint8_t *covered,
                           const std::uint8_t *valid, std::size_t n, double *out) noexcept
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::ptrdiff_t count = static_cast<std::ptrdiff_t>(n);
#pragma omp parallel for schedule(static) if (count >= 32768)
  for (std::ptrdiff_t i = 0; i < count; ++i) {
    if (!covered[i] || !valid[i]) {
      out[i] = nan;
      continue;
    }
    const std::size_t base = static_cast<std::size_t>(i) * 6;
    const double energy = 0.5 * (double(stress[base]) + double(stress[base + 3]) + double(stress[base + 5]));
    out[i] = energy > 0.0 ? energy : 0.0;
  }
}

template <typename TS, typename TV>
void streamwise_std_batch_impl(const TS *stress, const TV *velocity,
                               const std::uint8_t *covered, const std::uint8_t *valid,
                               const double *tolerance, std::size_t n,
                               double *std_out, double *ti_out) noexcept
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::ptrdiff_t count = static_cast<std::ptrdiff_t>(n);
#pragma omp parallel for schedule(static) if (count >= 32768)
  for (std::ptrdiff_t i = 0; i < count; ++i) {
    if (!covered[i] || !valid[i]) {
      std_out[i] = nan;
      if (ti_out) ti_out[i] = nan;
      continue;
    }
    const std::size_t vbase = static_cast<std::size_t>(i) * 3;
    const double u = double(velocity[vbase]);
    const double v = double(velocity[vbase + 1]);
    const double w = double(velocity[vbase + 2]);
    if (!std::isfinite(u) || !std::isfinite(v) || !std::isfinite(w)) {
      std_out[i] = nan;
      if (ti_out) ti_out[i] = nan;
      continue;
    }
    const double speed = safe_speed3(u, v, w);
    if (!std::isfinite(speed) || speed <= 0.0) {
      std_out[i] = nan;
      if (ti_out) ti_out[i] = nan;
      continue;
    }
    const double inv_speed = (speed >= 1e-300) ? (1.0 / speed) : 0.0;
    const double x = inv_speed != 0.0 ? (u * inv_speed) : (u / speed);
    const double y = inv_speed != 0.0 ? (v * inv_speed) : (v / speed);
    const double z = inv_speed != 0.0 ? (w * inv_speed) : (w / speed);
    const std::size_t sbase = static_cast<std::size_t>(i) * 6;
    const double projected = double(stress[sbase]) * x * x
                           + double(stress[sbase + 3]) * y * y
                           + double(stress[sbase + 5]) * z * z
                           + 2.0 * (double(stress[sbase + 1]) * x * y
                                  + double(stress[sbase + 2]) * x * z
                                  + double(stress[sbase + 4]) * y * z);
    if (!std::isfinite(projected) || projected < -tolerance[i]) {
      std_out[i] = nan;
      if (ti_out) ti_out[i] = nan;
      continue;
    }
    const double std_val = std::sqrt(projected > 0.0 ? projected : 0.0);
    std_out[i] = std_val;
    if (ti_out) {
      const double ti_val = std_val / speed;
      ti_out[i] = std::isfinite(ti_val) ? ti_val : nan;
    }
  }
}

template <typename T>
void transpose_zyx_to_yxz_impl(const T *src, T *dst,
                               std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept
{
  const std::size_t total = nz * ny * nx;
  if (total == 0 || c == 0) return;

  constexpr std::size_t BX = 16;
  constexpr std::size_t BZ = 16;
  const std::size_t plane_c = ny * nx * c;
  const std::size_t row_c = nx * c;
  const std::ptrdiff_t ny_i = static_cast<std::ptrdiff_t>(ny);
  const std::ptrdiff_t nx_blks = static_cast<std::ptrdiff_t>((nx + BX - 1) / BX);

  if (c <= 6) {
#pragma omp parallel for collapse(2) schedule(static) if (total >= 32768)
    for (std::ptrdiff_t y = 0; y < ny_i; ++y) {
      for (std::ptrdiff_t xb_idx = 0; xb_idx < nx_blks; ++xb_idx) {
        T tile[BX * BZ * 6];
        const std::size_t x0 = static_cast<std::size_t>(xb_idx) * BX;
        const std::size_t xb = std::min(BX, nx - x0);
        const std::size_t y_u = static_cast<std::size_t>(y);
        const std::size_t dst_y_base = y_u * nx * nz * c;
        const std::size_t src_y_off = y_u * row_c + x0 * c;

        for (std::size_t z0 = 0; z0 < nz; z0 += BZ) {
          const std::size_t zb = std::min(BZ, nz - z0);
          for (std::size_t dz = 0; dz < zb; ++dz) {
            const T *src_row = src + (z0 + dz) * plane_c + src_y_off;
            if (c == 1) {
              for (std::size_t dx = 0; dx < xb; ++dx) {
                tile[dx * zb + dz] = src_row[dx];
              }
            } else if (c == 3) {
              for (std::size_t dx = 0; dx < xb; ++dx) {
                T *dst_t = tile + (dx * zb + dz) * 3;
                const T *s = src_row + dx * 3;
                dst_t[0] = s[0];
                dst_t[1] = s[1];
                dst_t[2] = s[2];
              }
            } else if (c == 6) {
              for (std::size_t dx = 0; dx < xb; ++dx) {
                T *dst_t = tile + (dx * zb + dz) * 6;
                const T *s = src_row + dx * 6;
                dst_t[0] = s[0];
                dst_t[1] = s[1];
                dst_t[2] = s[2];
                dst_t[3] = s[3];
                dst_t[4] = s[4];
                dst_t[5] = s[5];
              }
            } else {
              for (std::size_t dx = 0; dx < xb; ++dx) {
                std::memcpy(tile + (dx * zb + dz) * c, src_row + dx * c, c * sizeof(T));
              }
            }
          }
          const std::size_t run_bytes = zb * c * sizeof(T);
          for (std::size_t dx = 0; dx < xb; ++dx) {
            T *dst_run = dst + dst_y_base + ((x0 + dx) * nz + z0) * c;
            std::memcpy(dst_run, tile + dx * zb * c, run_bytes);
          }
        }
      }
    }
    return;
  }

#pragma omp parallel for collapse(2) schedule(static) if (total >= 32768)
  for (std::ptrdiff_t y = 0; y < ny_i; ++y) {
    for (std::ptrdiff_t x = 0; x < static_cast<std::ptrdiff_t>(nx); ++x) {
      const std::size_t y_u = static_cast<std::size_t>(y);
      const std::size_t x_u = static_cast<std::size_t>(x);
      T *dst_col = dst + (y_u * nx + x_u) * nz * c;
      const std::size_t src_yx = (y_u * nx + x_u) * c;
      for (std::size_t z = 0; z < nz; ++z) {
        std::memcpy(dst_col + z * c, src + z * plane_c + src_yx, c * sizeof(T));
      }
    }
  }
}

template <typename T>
void transpose_zyx_to_yxz_masked_nan_impl(const T *src, const std::uint8_t *mask, T *dst,
                                          std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept
{
  const std::size_t total = nz * ny * nx;
  if (total == 0 || c == 0) return;

  const T nan = std::numeric_limits<T>::quiet_NaN();
  constexpr std::size_t BX = 16;
  constexpr std::size_t BZ = 16;
  const std::size_t plane = ny * nx;
  const std::size_t plane_c = plane * c;
  const std::size_t row_c = nx * c;
  const std::ptrdiff_t ny_i = static_cast<std::ptrdiff_t>(ny);
  const std::ptrdiff_t nx_blks = static_cast<std::ptrdiff_t>((nx + BX - 1) / BX);

  if (c <= 6) {
#pragma omp parallel for collapse(2) schedule(static) if (total >= 32768)
    for (std::ptrdiff_t y = 0; y < ny_i; ++y) {
      for (std::ptrdiff_t xb_idx = 0; xb_idx < nx_blks; ++xb_idx) {
        T tile[BX * BZ * 6];
        const std::size_t x0 = static_cast<std::size_t>(xb_idx) * BX;
        const std::size_t xb = std::min(BX, nx - x0);
        const std::size_t y_u = static_cast<std::size_t>(y);
        const std::size_t dst_y_base = y_u * nx * nz * c;
        const std::size_t mask_y_off = y_u * nx + x0;
        const std::size_t src_y_off = y_u * row_c + x0 * c;

        for (std::size_t z0 = 0; z0 < nz; z0 += BZ) {
          const std::size_t zb = std::min(BZ, nz - z0);
          for (std::size_t dz = 0; dz < zb; ++dz) {
            const std::uint8_t *m_row = mask + (z0 + dz) * plane + mask_y_off;
            const T *src_row = src + (z0 + dz) * plane_c + src_y_off;
            if (c == 1) {
              for (std::size_t dx = 0; dx < xb; ++dx) {
                tile[dx * zb + dz] = m_row[dx] ? src_row[dx] : nan;
              }
            } else if (c == 6) {
              for (std::size_t dx = 0; dx < xb; ++dx) {
                T *dst_t = tile + (dx * zb + dz) * 6;
                if (m_row[dx]) {
                  const T *s = src_row + dx * 6;
                  dst_t[0] = s[0];
                  dst_t[1] = s[1];
                  dst_t[2] = s[2];
                  dst_t[3] = s[3];
                  dst_t[4] = s[4];
                  dst_t[5] = s[5];
                } else {
                  dst_t[0] = nan;
                  dst_t[1] = nan;
                  dst_t[2] = nan;
                  dst_t[3] = nan;
                  dst_t[4] = nan;
                  dst_t[5] = nan;
                }
              }
            } else {
              for (std::size_t dx = 0; dx < xb; ++dx) {
                T *dst_t = tile + (dx * zb + dz) * c;
                if (m_row[dx]) {
                  std::memcpy(dst_t, src_row + dx * c, c * sizeof(T));
                } else {
                  for (std::size_t k = 0; k < c; ++k) dst_t[k] = nan;
                }
              }
            }
          }
          const std::size_t run_bytes = zb * c * sizeof(T);
          for (std::size_t dx = 0; dx < xb; ++dx) {
            T *dst_run = dst + dst_y_base + ((x0 + dx) * nz + z0) * c;
            std::memcpy(dst_run, tile + dx * zb * c, run_bytes);
          }
        }
      }
    }
    return;
  }

#pragma omp parallel for collapse(2) schedule(static) if (total >= 32768)
  for (std::ptrdiff_t y = 0; y < ny_i; ++y) {
    for (std::ptrdiff_t x = 0; x < static_cast<std::ptrdiff_t>(nx); ++x) {
      const std::size_t y_u = static_cast<std::size_t>(y);
      const std::size_t x_u = static_cast<std::size_t>(x);
      T *dst_col = dst + (y_u * nx + x_u) * nz * c;
      const std::size_t cell_yx = y_u * nx + x_u;
      for (std::size_t z = 0; z < nz; ++z) {
        if (mask[z * plane + cell_yx]) {
          std::memcpy(dst_col + z * c, src + z * plane_c + cell_yx * c, c * sizeof(T));
        } else {
          for (std::size_t k = 0; k < c; ++k) dst_col[z * c + k] = nan;
        }
      }
    }
  }
}

}  // namespace

void stress_validity_batch_f32(const float *stress, std::size_t n,
                               std::uint8_t *valid, double *tolerance) noexcept
{
  stress_validity_batch_impl(stress, n, valid, tolerance);
}

void stress_validity_batch_f64(const double *stress, std::size_t n,
                               std::uint8_t *valid, double *tolerance) noexcept
{
  stress_validity_batch_impl(stress, n, valid, tolerance);
}

void speed_batch_f32(const float *velocity, std::size_t n, double *out) noexcept
{
  speed_batch_impl(velocity, n, out);
}

void speed_batch_f64(const double *velocity, std::size_t n, double *out) noexcept
{
  speed_batch_impl(velocity, n, out);
}

void physical_k_batch_f32(const float *stress, const std::uint8_t *covered,
                          const std::uint8_t *valid, std::size_t n, double *out) noexcept
{
  physical_k_batch_impl(stress, covered, valid, n, out);
}

void physical_k_batch_f64(const double *stress, const std::uint8_t *covered,
                          const std::uint8_t *valid, std::size_t n, double *out) noexcept
{
  physical_k_batch_impl(stress, covered, valid, n, out);
}

void streamwise_std_batch_f32_f32(const float *stress, const float *velocity,
                                  const std::uint8_t *covered, const std::uint8_t *valid,
                                  const double *tolerance, std::size_t n,
                                  double *std_out, double *ti_out) noexcept
{
  streamwise_std_batch_impl(stress, velocity, covered, valid, tolerance, n, std_out, ti_out);
}

void streamwise_std_batch_f64_f64(const double *stress, const double *velocity,
                                  const std::uint8_t *covered, const std::uint8_t *valid,
                                  const double *tolerance, std::size_t n,
                                  double *std_out, double *ti_out) noexcept
{
  streamwise_std_batch_impl(stress, velocity, covered, valid, tolerance, n, std_out, ti_out);
}

void streamwise_std_batch_f32_f64(const float *stress, const double *velocity,
                                  const std::uint8_t *covered, const std::uint8_t *valid,
                                  const double *tolerance, std::size_t n,
                                  double *std_out, double *ti_out) noexcept
{
  streamwise_std_batch_impl(stress, velocity, covered, valid, tolerance, n, std_out, ti_out);
}

void streamwise_std_batch_f64_f32(const double *stress, const float *velocity,
                                  const std::uint8_t *covered, const std::uint8_t *valid,
                                  const double *tolerance, std::size_t n,
                                  double *std_out, double *ti_out) noexcept
{
  streamwise_std_batch_impl(stress, velocity, covered, valid, tolerance, n, std_out, ti_out);
}

void transpose_zyx_to_yxz_f32(const float *src, float *dst,
                              std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept
{
  transpose_zyx_to_yxz_impl(src, dst, nz, ny, nx, c);
}

void transpose_zyx_to_yxz_f64(const double *src, double *dst,
                              std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept
{
  transpose_zyx_to_yxz_impl(src, dst, nz, ny, nx, c);
}

void transpose_zyx_to_yxz_i32(const std::int32_t *src, std::int32_t *dst,
                              std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept
{
  transpose_zyx_to_yxz_impl(src, dst, nz, ny, nx, c);
}

void transpose_zyx_to_yxz_u8(const std::uint8_t *src, std::uint8_t *dst,
                             std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept
{
  transpose_zyx_to_yxz_impl(src, dst, nz, ny, nx, c);
}

void transpose_zyx_to_yxz_masked_nan_f32(const float *src, const std::uint8_t *mask, float *dst,
                                         std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept
{
  transpose_zyx_to_yxz_masked_nan_impl(src, mask, dst, nz, ny, nx, c);
}

void transpose_zyx_to_yxz_masked_nan_f64(const double *src, const std::uint8_t *mask, double *dst,
                                         std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept
{
  transpose_zyx_to_yxz_masked_nan_impl(src, mask, dst, nz, ny, nx, c);
}

}  // namespace dtcc_qes
