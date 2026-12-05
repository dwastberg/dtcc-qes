// SPDX-License-Identifier: GPL-3.0-only
#pragma once

// QES-free batch post-processing kernels shared between Python bindings and
// native consumers. Implementations live in dtcc/postprocess.cpp (compiled
// inside qesbridge with OpenMP enabled).
#include <cstddef>
#include <cstdint>

namespace dtcc_qes {

void stress_validity_batch_f32(const float *stress, std::size_t n,
                               std::uint8_t *valid, double *tolerance) noexcept;
void stress_validity_batch_f64(const double *stress, std::size_t n,
                               std::uint8_t *valid, double *tolerance) noexcept;

void speed_batch_f32(const float *velocity, std::size_t n, double *out) noexcept;
void speed_batch_f64(const double *velocity, std::size_t n, double *out) noexcept;

void physical_k_batch_f32(const float *stress, const std::uint8_t *covered,
                          const std::uint8_t *valid, std::size_t n, double *out) noexcept;
void physical_k_batch_f64(const double *stress, const std::uint8_t *covered,
                          const std::uint8_t *valid, std::size_t n, double *out) noexcept;

void streamwise_std_batch_f32_f32(const float *stress, const float *velocity,
                                  const std::uint8_t *covered, const std::uint8_t *valid,
                                  const double *tolerance, std::size_t n,
                                  double *std_out, double *ti_out) noexcept;
void streamwise_std_batch_f64_f64(const double *stress, const double *velocity,
                                  const std::uint8_t *covered, const std::uint8_t *valid,
                                  const double *tolerance, std::size_t n,
                                  double *std_out, double *ti_out) noexcept;
void streamwise_std_batch_f32_f64(const float *stress, const double *velocity,
                                  const std::uint8_t *covered, const std::uint8_t *valid,
                                  const double *tolerance, std::size_t n,
                                  double *std_out, double *ti_out) noexcept;
void streamwise_std_batch_f64_f32(const double *stress, const float *velocity,
                                  const std::uint8_t *covered, const std::uint8_t *valid,
                                  const double *tolerance, std::size_t n,
                                  double *std_out, double *ti_out) noexcept;

void transpose_zyx_to_yxz_f32(const float *src, float *dst,
                              std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept;
void transpose_zyx_to_yxz_f64(const double *src, double *dst,
                              std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept;
void transpose_zyx_to_yxz_i32(const std::int32_t *src, std::int32_t *dst,
                              std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept;
void transpose_zyx_to_yxz_u8(const std::uint8_t *src, std::uint8_t *dst,
                             std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept;

void transpose_zyx_to_yxz_masked_nan_f32(const float *src, const std::uint8_t *mask, float *dst,
                                         std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept;
void transpose_zyx_to_yxz_masked_nan_f64(const double *src, const std::uint8_t *mask, double *dst,
                                         std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept;

}  // namespace dtcc_qes
