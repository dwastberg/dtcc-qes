// SPDX-License-Identifier: GPL-3.0-only
// fixed_span::one_sided: the 8 m derivative where the centred span is blocked.
#include "FixedSpan.h"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>

#define CHECK(condition)                                                           \
  do {                                                                             \
    if (!(condition)) {                                                            \
      std::fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #condition);     \
      std::exit(1);                                                                \
    }                                                                              \
  } while (0)

namespace {
// Fluid on offsets [lo, hi] (cell 0 is always fluid); u = x^2, v = 3x, w = 0 with x = offset * spacing.
struct Line {
  int lo, hi;
  double spacing;
  bool valid(int offset) const { return offset >= lo && offset <= hi; }
  std::array<double, 3> velocity(int offset) const
  {
    const double x = offset * spacing;
    return {x * x, 3 * x, 0};
  }
};

bool one_sided(const Line &line, int room_lo, int room_hi, std::array<float, 3> &g)
{
  return fixed_span::one_sided(line.spacing, room_lo, room_hi, [&](int o) { return line.valid(o); },
                               [&](int o) { return line.velocity(o); }, g);
}

bool centred(const Line &line, int room, std::array<float, 3> &g)
{
  return fixed_span::derivative(line.spacing, room, [&](int o) { return line.valid(o); },
                                [&](int o) { return line.velocity(o); }, g);
}

bool near(double a, double b) { return std::fabs(a - b) <= 1e-5 * std::max(1.0, std::fabs(b)); }

void wall_on_one_side_uses_eight_metres()
{
  const Line line{0, 30, 1.0};  // solid at -1: the centred span is blocked
  std::array<float, 3> g{};
  CHECK(!centred(line, 30, g));
  CHECK(one_sided(line, 30, 30, g));
  CHECK(near(g[0], 8.0));  // (8^2 - 0) / 8: the span is exactly 8 m, not the whole run
  CHECK(near(g[1], 3.0));  // a linear component is exact
  CHECK(near(g[2], 0.0));
}

void wall_on_negative_side_mirrors()
{
  const Line line{-30, 0, 1.0};
  std::array<float, 3> g{};
  CHECK(one_sided(line, 30, 30, g));
  CHECK(near(g[0], -8.0));  // (0 - 64) / 8
  CHECK(near(g[1], 3.0));
}

void short_run_is_truncated()
{
  const Line line{0, 5, 1.0};  // 5 m of fluid, then solid
  std::array<float, 3> g{};
  CHECK(one_sided(line, 30, 30, g));
  CHECK(near(g[0], 5.0));  // (25 - 0) / 5
}

void run_shorter_than_half_width_falls_back()
{
  const Line line{-3, 3, 1.0};  // 3 m each side: neither one-sided run reaches 4 m
  std::array<float, 3> g{};
  CHECK(!one_sided(line, 30, 30, g));
}

void domain_room_limits_the_run()
{
  const Line line{0, 30, 1.0};
  std::array<float, 3> g{};
  CHECK(!one_sided(line, 30, 3, g));  // only 3 cells of room towards +
  CHECK(one_sided(line, 30, 6, g));
  CHECK(near(g[0], 6.0));  // truncated by the room, not the geometry
}

void both_sides_average()
{
  const Line line{-4, 6, 1.0};
  std::array<float, 3> g{};
  CHECK(one_sided(line, 30, 30, g));
  CHECK(near(g[0], 0.5 * ((36.0 - 0) / 6 + (0 - 16.0) / 4)));
  CHECK(near(g[1], 3.0));
}

void coarse_grids_keep_the_local_fallback()
{
  std::array<float, 3> g{};
  CHECK(!one_sided(Line{0, 30, 5.0}, 30, 30, g));  // radius 4 m < one cell, as for the centred span
  CHECK(one_sided(Line{0, 30, 2.0}, 30, 30, g));
  CHECK(near(g[0], 8.0));                          // four cells of 2 m
  CHECK(!one_sided(Line{0, 1, 2.0}, 30, 30, g));   // 2 m < 4 m
}
}  // namespace

int main()
{
  wall_on_one_side_uses_eight_metres();
  wall_on_negative_side_mirrors();
  short_run_is_truncated();
  run_shorter_than_half_width_falls_back();
  domain_room_limits_the_run();
  both_sides_average();
  coarse_grids_keep_the_local_fallback();
  std::puts("fixed_span one_sided: ok");
  return 0;
}
