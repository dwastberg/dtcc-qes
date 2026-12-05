// SPDX-License-Identifier: GPL-3.0-only
#include "BlendedWake.h"
#include <algorithm>
#include <cmath>

using dtcc_qes::BlendedWakeModel;

WakeBlurKernels WakeBlurKernels::build(int max_rows, double x0, double h, double spread, double x_origin)
{
  WakeBlurKernels out;
  out.radius.resize(std::max(0, max_rows), 0);
  out.offset.resize(std::max(0, max_rows), 0);
  const double inv_sqrt2 = 1. / std::sqrt(2.);
  for (int n = 0; n < max_rows; ++n) {
    const double row_x = x0 + (n + .5) * h;
    const double scale = spread * std::max(0., row_x - x_origin) / h;
    const int radius = int(std::ceil(BlendedWakeModel::gaussian_cutoff * scale));
    out.radius[n] = radius;
    out.offset[n] = out.weights.size();
    if (radius == 0) continue;
    const std::size_t base = out.weights.size();
    out.weights.resize(base + 2 * radius + 1);
    double *kernel = out.weights.data() + base;
    // Integrate bins by differences of tail probabilities, avoiding cancellation
    // in the tails. Symmetry normalises the whole finite kernel only once.
    const double denom = std::sqrt(2.) * scale;
    (void)inv_sqrt2;
    double left = .5 * std::erfc(.5 / denom);
    kernel[radius] = 1. - 2. * left;
    for (int j = 1; j <= radius; ++j) {
      double right = .5 * std::erfc((j + .5) / denom);
      kernel[radius - j] = kernel[radius + j] = left - right;
      left = right;
    }
    const double norm = 1. - 2. * left;
    for (int j = 0; j < 2 * radius + 1; ++j) kernel[j] /= norm;
  }
  return out;
}

WakeLattice::WakeLattice(double x0, double y0, double h, int rows, int strips)
  : x0_(x0), y0_(y0), h_(h), rows_(rows), strips_(strips),
    data_(std::size_t(rows)*strips), eligible_(data_.size(), true)
{}

void WakeLattice::reset(double x0, double y0, double h, int rows, int strips)
{
  x0_ = x0;
  y0_ = y0;
  h_ = h;
  rows_ = rows;
  strips_ = strips;
  const std::size_t count = std::size_t(rows) * strips;
  data_.assign(count, WakeValues{});
  eligible_.assign(count, 1);
}

double blendedTaper(double ratio)
{
  double t = std::clamp((ratio - BlendedWakeModel::taper_from) /
                        (BlendedWakeModel::taper_to - BlendedWakeModel::taper_from), 0., 1.);
  return 1. - t*t*(3.-2.*t);
}

void WakeLattice::blurAcross(const WakeBlurKernels &kernels, WakeBlurScratch &scratch)
{
  scratch.filtered.resize(strips_);
  scratch.accumulation.resize(strips_);
  auto &filtered = scratch.filtered;
  auto &accumulation = scratch.accumulation;
  for (int n = 0; n < rows_; ++n) {
    const int radius = kernels.radius[n];
    auto *row = &values(n, 0);
    auto *allowed = &eligible_[index(n, 0)];
    if (radius == 0) {
      for (int t = 0; t < strips_; ++t) if (!allowed[t]) row[t] = {};
      continue;
    }
    const double *kernel = kernels.weights.data() + kernels.offset[n];
    std::fill(filtered.begin(), filtered.end(), WakeValues{});
    int begin = 0;
    while (begin < strips_) {
      while (begin < strips_ && !allowed[begin]) ++begin;
      int end = begin;
      while (end < strips_ && allowed[end]) ++end;
      // Padded nodes are eligible receivers. Restrict the dot products to
      // the actual nonzero donor interval to avoid quadratic work on padding.
      int first = begin, last = end;
      while (first < last && row[first] == WakeValues{}) ++first;
      while (first < last && row[last - 1] == WakeValues{}) --last;
      if (first < last) {
        const int lo = std::max(begin, first - radius), hi = std::min(end, last + radius);
        for (int f = 0; f < 5; ++f) {
          std::fill(accumulation.begin() + lo, accumulation.begin() + hi, 0.);
          for (int j = first; j < last; ++j) {
            const double value = row[j][f];
            if (value == 0.) continue;
            const int left = std::max(begin, j - radius), right = std::min(end, j + radius + 1);
            const double *weights = kernel + (radius + left - j);
            for (int t = left; t < right; ++t)
              accumulation[t] += value * weights[t - left];
          }
          for (int t = lo; t < hi; ++t) filtered[t][f] = float(accumulation[t]);
        }
      }
      begin = end;
    }
    std::copy(filtered.begin(), filtered.end(), row);
  }
}

void WakeLattice::blurAcross(double spread, double x_origin)
{
  const WakeBlurKernels kernels = WakeBlurKernels::build(rows_, x0_, h_, spread, x_origin);
  WakeBlurScratch scratch;
  blurAcross(kernels, scratch);
}
