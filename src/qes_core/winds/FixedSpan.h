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

// Where the centred span is blocked (next to a wall), difference one-sided into the
// fluid from the cell itself over the longest clear run of whole cells, capped at
// `width` and never shorter than width/2, the radius of the centred span. Without
// this, every wall-adjacent cell falls back to a one-cell difference, and the
// notch/tip pattern of a stair-step wall becomes a strain that grows as the grid is
// refined. Averages both sides when both qualify. room_lo/room_hi bound the run in
// cells towards -/+ (the domain edge). Grids coarser than width/2 keep the fallback.
template<class Valid, class Velocity>
bool one_sided(double spacing, int room_lo, int room_hi, Valid valid, Velocity velocity,
               std::array<float, 3>& gradient)
{
  if ((width / 2) / spacing < 1) return false;
  const int longest = static_cast<int>(std::floor(width / spacing + 1e-9));
  const int shortest = static_cast<int>(std::ceil((width / 2) / spacing - 1e-9));
  const auto run = [&](int sign, int room) {
    int cells = 0;
    while (cells < longest && cells < room && valid(sign * (cells + 1))) ++cells;
    return cells;
  };
  const int ahead = run(1, room_hi), behind = run(-1, room_lo);
  if (ahead < shortest && behind < shortest) return false;
  const auto centre = velocity(0);
  std::array<double, 3> sum{0, 0, 0};
  int sides = 0;
  if (ahead >= shortest) {
    const auto far = velocity(ahead);
    for (int c = 0; c < 3; ++c) sum[c] += (far[c] - centre[c]) / (ahead * spacing);
    ++sides;
  }
  if (behind >= shortest) {
    const auto far = velocity(-behind);
    for (int c = 0; c < 3; ++c) sum[c] += (centre[c] - far[c]) / (behind * spacing);
    ++sides;
  }
  for (int c = 0; c < 3; ++c) gradient[c] = static_cast<float>(sum[c] / sides);
  return true;
}
}
