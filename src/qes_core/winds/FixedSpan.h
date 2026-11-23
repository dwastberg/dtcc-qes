// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include <array>
#include <cmath>

// The width is measured between the two derivative samples in metres.
// Each interpolated endpoint needs a continuous path of valid cells.
namespace fixed_span {
constexpr double width = 8.0;

template<class Valid, class Velocity>
bool derivative(double spacing, int room, Valid valid, Velocity velocity,
                std::array<float, 3>& gradient)
{
  const double radius = (width / 2) / spacing;
  if (radius < 1 || radius > room) return false;
  const int outer = static_cast<int>(std::ceil(radius));
  for (int offset = 1; offset <= outer; ++offset)
    if (!valid(-offset) || !valid(offset)) return false;
  const int inner = static_cast<int>(std::floor(radius));
  const double fraction = radius - inner;
  const auto left = velocity(-inner), right = velocity(inner);
  const auto far_left = outer == inner ? left : velocity(-outer);
  const auto far_right = outer == inner ? right : velocity(outer);
  for (int c=0; c<3; ++c)
    gradient[c] = ((1-fraction)*(right[c]-left[c]) + fraction*(far_right[c]-far_left[c])) / width;
  return true;
}
}
