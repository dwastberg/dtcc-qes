// SPDX-License-Identifier: GPL-3.0-only
#pragma once
// Ring-aware geometry traversal for flattened closed polygon rings (outer ring first,
// followed by zero or more interior hole rings, indexed by ringOffsets).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace polygon_rings {

template<typename Fn>
inline void forEachRing(std::size_t vertex_count, const std::vector<std::size_t> &ring_offsets, Fn &&fn)
{
  if (ring_offsets.size() < 2) {
    if (vertex_count >= 4) fn(std::size_t{ 0 }, std::size_t{ 0 }, vertex_count);
    return;
  }
  const std::size_t ring_count = ring_offsets.size() - 1;
  for (std::size_t r = 0; r < ring_count; ++r) {
    const std::size_t begin = ring_offsets[r];
    const std::size_t end = std::min(ring_offsets[r + 1], vertex_count);
    if (end > begin && end - begin >= 4) fn(r, begin, end);
  }
}

template<typename Fn>
inline void forEachRingEdge(std::size_t vertex_count, const std::vector<std::size_t> &ring_offsets, Fn &&fn)
{
  forEachRing(vertex_count, ring_offsets, [&](std::size_t r, std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i + 1 < end; ++i) fn(r, i, i + 1);
  });
}

// Area of a closed outer ring minus its interior hole rings, independent of ring winding
// and numerically translation-invariant (each ring is shifted to its first vertex).
template<typename GetX, typename GetY>
inline double footprintArea(std::size_t vertex_count, const std::vector<std::size_t> &ring_offsets,
                            GetX &&get_x, GetY &&get_y)
{
  double outer = 0.0;
  double holes = 0.0;
  forEachRing(vertex_count, ring_offsets, [&](std::size_t r, std::size_t begin, std::size_t end) {
    const double x0 = get_x(begin), y0 = get_y(begin);
    double twice = 0.0;
    for (std::size_t i = begin; i + 1 < end; ++i) {
      const double ax = get_x(i) - x0, ay = get_y(i) - y0;
      const double bx = get_x(i + 1) - x0, by = get_y(i + 1) - y0;
      twice += ax * by - bx * ay;
    }
    const double ring_area = 0.5 * std::abs(twice);
    if (r == 0) outer = ring_area;
    else holes += ring_area;
  });
  return std::max(0.0, outer - holes);
}

// Squared Euclidean distance from (px, py) to a ring-based footprint; 0.0 inside solid
// (even-odd rule over outer and hole rings, so points inside a courtyard hole are outside).
template<typename GetX, typename GetY>
inline double distanceSqToRings(std::size_t vertex_count, const std::vector<std::size_t> &ring_offsets,
                                GetX &&get_x, GetY &&get_y, double px, double py)
{
  bool inside = false;
  double best2 = std::numeric_limits<double>::infinity();
  forEachRingEdge(vertex_count, ring_offsets, [&](std::size_t, std::size_t i, std::size_t j) {
    const double ax = get_x(i), ay = get_y(i);
    const double bx = get_x(j), by = get_y(j);
    if ((ay > py) != (by > py) && px < (bx - ax) * (py - ay) / (by - ay) + ax) inside = !inside;
    const double ex = bx - ax, ey = by - ay, len2 = ex * ex + ey * ey;
    const double t = len2 > 0.0 ? std::clamp(((px - ax) * ex + (py - ay) * ey) / len2, 0.0, 1.0) : 0.0;
    const double dx = px - ax - t * ex, dy = py - ay - t * ey;
    const double d2 = dx * dx + dy * dy;
    if (d2 < best2) best2 = d2;
  });
  return inside ? 0.0 : best2;
}

}  // namespace polygon_rings
