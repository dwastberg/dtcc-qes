// SPDX-License-Identifier: GPL-3.0-only
#pragma once

// QES-free numerical contract shared by extraction and derived statistics.
// Component order: xx, xy, xz, yy, yz, zz; values remain unmodified.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace dtcc_qes {
using StressTensor = std::array<float, 6>;
inline constexpr double stress_validity_relative_tolerance =
  32 * double(std::numeric_limits<float>::epsilon());

struct StressValidity {
  bool valid = false;
  double minimum_eigenvalue = std::numeric_limits<double>::quiet_NaN();
  double spectral_radius = std::numeric_limits<double>::quiet_NaN();
  double tolerance = std::numeric_limits<double>::quiet_NaN();
};

namespace detail {
inline StressValidity stress_validity_jacobi_normalized(double a[3][3], double scale) noexcept
{
  for (int iteration = 0; iteration < 32; ++iteration) {
    int p = 0, q = 1;
    if (std::abs(a[0][2]) > std::abs(a[p][q])) { p = 0; q = 2; }
    if (std::abs(a[1][2]) > std::abs(a[p][q])) { p = 1; q = 2; }
    if (std::abs(a[p][q]) <= 8 * std::numeric_limits<double>::epsilon()) break;
    const double offset = (a[q][q] - a[p][p]) / (2 * a[p][q]);
    const double t = std::copysign(1.0 / (std::abs(offset) + std::hypot(1.0, offset)), offset);
    const double c = 1.0 / std::hypot(1.0, t), s = t * c;
    const double off_diagonal = a[p][q];
    a[p][p] -= t * off_diagonal;
    a[q][q] += t * off_diagonal;
    a[p][q] = a[q][p] = 0;
    for (int r = 0; r < 3; ++r) {
      if (r == p || r == q) continue;
      const double rp = a[r][p], rq = a[r][q];
      a[r][p] = a[p][r] = c * rp - s * rq;
      a[r][q] = a[q][r] = s * rp + c * rq;
    }
  }
  if (std::max({std::abs(a[0][1]), std::abs(a[0][2]), std::abs(a[1][2])})
        > 8 * std::numeric_limits<double>::epsilon()) return {};
  const double minimum = std::min({a[0][0], a[1][1], a[2][2]}) * scale;
  const double radius = std::max({std::abs(a[0][0]), std::abs(a[1][1]), std::abs(a[2][2])}) * scale;
  const double tolerance = stress_validity_relative_tolerance * radius;
  return {minimum >= -tolerance, minimum, radius, tolerance};
}
}  // namespace detail

template <typename T>
inline StressValidity stress_validity_t(const T *stress) noexcept
{
  double scale = 0;
  for (int k = 0; k < 6; ++k) {
    const double value = double(stress[k]);
    if (!std::isfinite(value)) return {};
    scale = std::max(scale, std::abs(value));
  }
  if (scale == 0) return {true, 0, 0, 0};

  double a00, a01, a02, a11, a12, a22;
  if (scale >= 1e-300) {
    const double inv_scale = 1.0 / scale;
    a00 = double(stress[0]) * inv_scale;
    a01 = double(stress[1]) * inv_scale;
    a02 = double(stress[2]) * inv_scale;
    a11 = double(stress[3]) * inv_scale;
    a12 = double(stress[4]) * inv_scale;
    a22 = double(stress[5]) * inv_scale;
  } else {
    a00 = double(stress[0]) / scale;
    a01 = double(stress[1]) / scale;
    a02 = double(stress[2]) / scale;
    a11 = double(stress[3]) / scale;
    a12 = double(stress[4]) / scale;
    a22 = double(stress[5]) / scale;
  }

  const double p1 = a01 * a01 + a02 * a02 + a12 * a12;
  if (p1 == 0.0) {
    const double emin = std::min({a00, a11, a22});
    const double emax = std::max({a00, a11, a22});
    const double radius_norm = std::max(std::abs(emin), std::abs(emax));
    const double tol_norm = stress_validity_relative_tolerance * radius_norm;
    return {emin >= -tol_norm, emin * scale, radius_norm * scale, tol_norm * scale};
  }

  // Closed-form 3x3 symmetric eigensolver (Smith 1961 / Kopp 2008) on the
  // scale-normalized tensor, falling back to bounded Jacobi near the validity
  // boundary or when the deviatoric norm is nearly degenerate.
  const double q = (a00 + a11 + a22) * (1.0 / 3.0);
  const double b00 = a00 - q;
  const double b11 = a11 - q;
  const double b22 = a22 - q;
  const double p2 = b00 * b00 + b11 * b11 + b22 * b22 + 2.0 * p1;
  const double p = std::sqrt(p2 * (1.0 / 6.0));
  if (p > 1e-14) {
    const double inv_p = 1.0 / p;
    const double c00 = b00 * inv_p, c11 = b11 * inv_p, c22 = b22 * inv_p;
    const double c01 = a01 * inv_p, c02 = a02 * inv_p, c12 = a12 * inv_p;
    const double det_c = c00 * (c11 * c22 - c12 * c12)
                       - c01 * (c01 * c22 - c12 * c02)
                       + c02 * (c01 * c12 - c11 * c02);
    const double r_raw = 0.5 * det_c;
    if (std::abs(r_raw) <= 0.999) {
      const double phi = std::acos(r_raw) * (1.0 / 3.0);
      constexpr double two_pi_over_3 = 2.094395102393195492308428922186335256;
      const double eig_max = q + 2.0 * p * std::cos(phi);
      const double eig_min = q + 2.0 * p * std::cos(phi + two_pi_over_3);
      const double radius_norm = std::max(std::abs(eig_min), std::abs(eig_max));
      const double tol_norm = stress_validity_relative_tolerance * radius_norm;
      if (std::abs(eig_min + tol_norm) > 1e-8 * std::max(1.0, radius_norm)) {
        return {eig_min >= -tol_norm, eig_min * scale, radius_norm * scale, tol_norm * scale};
      }
    }
  }

  double a[3][3] = {{a00, a01, a02}, {a01, a11, a12}, {a02, a12, a22}};
  return detail::stress_validity_jacobi_normalized(a, scale);
}

inline StressValidity stress_validity(const StressTensor &stress) noexcept
{
  return stress_validity_t<float>(stress.data());
}

// Boolean-only consumers can prove PSD by symmetric diagonal dominance or
// Sylvester's criterion on the scale-normalized matrix. This does not change
// the raw eigenvalue/tolerance contract above: inconclusive tensors, including
// negative eigenvalues near its tolerance, use that policy.
inline bool stress_is_valid(const StressTensor &stress) noexcept
{
  double scale = 0;
  for (float value : stress) {
    const double v = double(value);
    if (!std::isfinite(v)) return false;
    scale = std::max(scale, std::abs(v));
  }
  if (scale == 0) return true;
  const double xy = std::abs(double(stress[1])), xz = std::abs(double(stress[2])), yz = std::abs(double(stress[4]));
  if (double(stress[0]) >= xy + xz && double(stress[3]) >= xy + yz && double(stress[5]) >= xz + yz) return true;
  const double inv_scale = 1.0 / scale;
  const double a00 = double(stress[0]) * inv_scale;
  const double a11 = double(stress[3]) * inv_scale;
  const double a22 = double(stress[5]) * inv_scale;
  if (a00 > 1e-12 && a11 > 1e-12 && a22 > 1e-12) {
    const double a01 = double(stress[1]) * inv_scale;
    const double m2 = a00 * a11 - a01 * a01;
    if (m2 > 1e-12) {
      const double a02 = double(stress[2]) * inv_scale;
      const double a12 = double(stress[4]) * inv_scale;
      const double det3 = a00 * (a11 * a22 - a12 * a12)
                        - a01 * (a01 * a22 - a12 * a02)
                        + a02 * (a01 * a12 - a11 * a02);
      if (det3 > 1e-12) return true;
    }
  }
  return stress_validity(stress).valid;
}

inline double streamwise_variance(const StressTensor &stress,
                                  const std::array<double, 3> &velocity) noexcept
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (const double value : velocity)
    if (!std::isfinite(value)) return nan;
  const double speed = std::hypot(velocity[0], velocity[1], velocity[2]);
  if (speed == 0 || !std::isfinite(speed)) return nan;
  const auto validity = stress_validity(stress);
  if (!validity.valid) return nan;
  const double x = velocity[0] / speed, y = velocity[1] / speed, z = velocity[2] / speed;
  const double projected = stress[0] * x * x + stress[3] * y * y + stress[5] * z * z
    + 2 * (stress[1] * x * y + stress[2] * x * z + stress[4] * y * z);
  if (projected < -validity.tolerance) return nan;
  return std::max(0.0, projected);
}
}
