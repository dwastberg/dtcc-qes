// SPDX-License-Identifier: GPL-3.0-only
#pragma once
/**
 * along_street_profile = mw_v1: the along-street speed in a street canyon from Wang (2012, 2014) as
 * parameterized and validated against CFD by Maison et al. (2022a, Atmosphere 13, 527, eq. 18-28).
 *
 *   u(z) = U_H |cos phi| [C1 I0(g(z)) + C2 K0(g(z))],  g(z) = 2 sqrt(alpha z / H),
 *   alpha = C_B (H/W) / (kappa s_H),  C_B = 0.31 [1 - exp(-1.6 H/W)] f_phi,
 *   f_phi = |cos 2 phi|^3 for phi <= 45 deg, else 0,  s_H = l_c / (l_c + kappa H),  l_c = W / 2,
 *   with u(z0) = 0 and u(H) = U_H |cos phi|. Without drag (f_phi = 0) it is ln(z/z0) / ln(H/z0).
 *
 * phi is the angle between the wind above the canyon and the street axis. The constants are the
 * published ones and are not tuned (docs/ALONG_STREET_PROFILE_PLAN.md, docs/SKEWED_VORTEX_PLAN.md).
 */
#include <cmath>

namespace along_street_profile {

inline constexpr double kappa = 0.41;

/** Modified Bessel function I0 (Abramowitz and Stegun 9.8.1-9.8.2, |error| < 2e-7 relative). */
inline double bessel_i0(double x)
{
  const double ax = std::abs(x);
  if (ax < 3.75) {
    const double t = (x / 3.75) * (x / 3.75);
    return 1.0 + t * (3.5156229 + t * (3.0899424 + t * (1.2067492 + t * (0.2659732 + t * (0.0360768 + t * 0.0045813)))));
  }
  const double t = 3.75 / ax;
  return (std::exp(ax) / std::sqrt(ax))
         * (0.39894228 + t * (0.01328592 + t * (0.00225319 + t * (-0.00157565 + t * (0.00916281
            + t * (-0.02057706 + t * (0.02635537 + t * (-0.01647633 + t * 0.00392377))))))));
}

/** Modified Bessel function K0 for x > 0 (Abramowitz and Stegun 9.8.5-9.8.6, |error| < 2e-7 relative). */
inline double bessel_k0(double x)
{
  if (x <= 2.0) {
    const double t = x * x / 4.0;
    return -std::log(x / 2.0) * bessel_i0(x)
           + (-0.57721566 + t * (0.42278420 + t * (0.23069756 + t * (0.03488590 + t * (0.00262698
              + t * (0.00010750 + t * 0.00000740))))));
  }
  const double t = 2.0 / x;
  return (std::exp(-x) / std::sqrt(x))
         * (1.25331414 + t * (-0.07832358 + t * (0.02189568 + t * (-0.01062446 + t * (0.00587872
            + t * (-0.00251540 + t * 0.00053208))))));
}

/** f_phi for phi in [0, pi/2]. */
inline double drag_weight(double phi)
{
  if (phi > 0.25 * M_PI)
    return 0.0;
  const double c = std::abs(std::cos(2.0 * phi));
  return c * c * c;
}

/** u(z) / (U_H |cos phi|) at height z in a canyon of height H and width W (all in m), phi in [0, pi/2]. */
inline double factor(double z, double H, double W, double phi, double z0)
{
  const double f = drag_weight(phi);
  if (!(f > 0.0))
    return std::log(z / z0) / std::log(H / z0);
  const double ar = H / W;
  const double lc = 0.5 * W;
  const double s_h = lc / (lc + kappa * H);
  const double alpha = 0.31 * (1.0 - std::exp(-1.6 * ar)) * f * ar / (kappa * s_h);
  const auto g = [&](double zz) { return 2.0 * std::sqrt(alpha * zz / H); };
  const double i_0 = bessel_i0(g(z0)), k_0 = bessel_k0(g(z0));
  const double c1 = 1.0 / (bessel_i0(g(H)) - i_0 * bessel_k0(g(H)) / k_0);
  const double c2 = -c1 * i_0 / k_0;
  return c1 * bessel_i0(g(z)) + c2 * bessel_k0(g(z));
}

}  // namespace along_street_profile
