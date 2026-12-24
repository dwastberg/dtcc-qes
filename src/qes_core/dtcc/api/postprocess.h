// SPDX-License-Identifier: GPL-3.0-only
#pragma once

// QES-free batch post-processing kernels shared between Python bindings and
// native consumers. Implementations and the instantiated data types live in
// dtcc/postprocess.cpp (compiled inside qesbridge with OpenMP enabled).
#include <cstddef>
#include <cstdint>

namespace dtcc_qes {

template <typename T>  // float, double
void stress_validity_batch(const T *stress, std::size_t n, std::uint8_t *valid, double *tolerance) noexcept;

template <typename T>  // float, double
void speed_batch(const T *velocity, std::size_t n, double *out) noexcept;

template <typename T>  // float, double
void physical_k_batch(const T *stress, const std::uint8_t *covered, const std::uint8_t *valid,
                      std::size_t n, double *out) noexcept;

template <typename TS, typename TV>  // float, double, in any combination
void streamwise_std_batch(const TS *stress, const TV *velocity, const std::uint8_t *covered,
                          const std::uint8_t *valid, const double *tolerance, std::size_t n,
                          double *std_out, double *ti_out) noexcept;

template <typename T>  // float, double, int32, uint8
void transpose_zyx_to_yxz(const T *src, T *dst, std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) noexcept;

template <typename T>  // float, double
void transpose_zyx_to_yxz_masked_nan(const T *src, const std::uint8_t *mask, T *dst, std::size_t nz, std::size_t ny,
                                     std::size_t nx, std::size_t c) noexcept;

}  // namespace dtcc_qes
