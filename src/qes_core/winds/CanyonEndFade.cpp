// SPDX-License-Identifier: GPL-3.0-only
#include "CanyonEndFade.h"
#include "WINDSGeneralData.h"
#include "util/QESLog.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace canyon_end_fade {
void apply(WINDSGeneralData &wind, const std::vector<float> &before_u, const std::vector<float> &before_v)
{
  const auto &d = wind.domain;
  const int nx = d.nx(), ny = d.ny(), cx = nx - 1, cy = ny - 1;
  const float dx = d.dx(), dy = d.dy(), diag = std::hypot(dx, dy);
  const float infinite = std::numeric_limits<float>::infinity();
  std::vector<float> dist(std::size_t(cx) * cy);
  std::vector<unsigned char> solid(std::size_t(cx) * cy);
  long faded = 0;
  for (int k = 1; k <= d.nz() - 2; ++k) {
    bool any = false;
    for (int j = 0; j < cy; ++j)
      for (int i = 0; i < cx; ++i) {
        const std::size_t c = i + std::size_t(j) * cx;
        const int flag = wind.icellflag[d.cell(i, j, k)];
        solid[c] = flag == 0 || flag == 2;
        dist[c] = flag == 6 ? infinite : solid[c] ? infinite : 0.f;
        any |= flag == 6;
      }
    if (!any) continue;
    // In-layer distance from canyon cells to the nearest fluid cell outside the canyon, through
    // fluid only (chamfer 1, sqrt 2; two sweeps each way so that concave regions settle).
    const auto at = [&](int i, int j) {
      return i < 0 || j < 0 || i >= cx || j >= cy || solid[i + std::size_t(j) * cx] ? infinite : dist[i + std::size_t(j) * cx];
    };
    for (int round = 0; round < 2; ++round)
      for (int pass = 0; pass < 2; ++pass)
        for (int jj = 0; jj < cy; ++jj)
          for (int ii = 0; ii < cx; ++ii) {
            const int i = pass ? cx - 1 - ii : ii, j = pass ? cy - 1 - jj : jj, s = pass ? 1 : -1;
            const std::size_t c = i + std::size_t(j) * cx;
            if (solid[c] || dist[c] == 0) continue;
            dist[c] = std::min({dist[c], at(i + s, j) + dx, at(i, j + s) + dy, at(i + s, j + s) + diag,
                                at(i - s, j + s) + diag});
          }
    const auto face_distance = [&](int i1, int j1, int i2, int j2) {
      float sum = 0;
      int n = 0;
      for (const auto [i, j] : {std::pair{i1, j1}, std::pair{i2, j2}})
        if (i >= 0 && j >= 0 && i < cx && j < cy && !solid[i + std::size_t(j) * cx]) sum += dist[i + std::size_t(j) * cx], ++n;
      return n ? sum / n : infinite;
    };
    const auto fade = [&](std::vector<float> &field, const std::vector<float> &before, const std::vector<float> &width,
                          long f, float distance) {
      const float s = width[f];
      if (!(s > 0) || !std::isfinite(distance)) return;
      const float t = 2 * distance / s;
      if (t >= 1) return;
      field[f] = before[f] + t * (2 - t) * (field[f] - before[f]);
      ++faded;
    };
    for (int j = 0; j < cy; ++j)
      for (int i = 0; i <= cx; ++i) {
        const long f = d.face(i, j, k);
        fade(wind.u0, before_u, wind.canyonWidthU, f, face_distance(i - 1, j, i, j));
      }
    for (int j = 0; j <= cy; ++j)
      for (int i = 0; i < cx; ++i) {
        const long f = d.face(i, j, k);
        fade(wind.v0, before_v, wind.canyonWidthV, f, face_distance(i, j - 1, i, j));
      }
  }
  qes::log::info() << "[QES-WINDS]\t canyon end fade: " << faded << " faces\n";
}
}  // namespace canyon_end_fade
