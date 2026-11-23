// SPDX-License-Identifier: GPL-3.0-only
#include "BlendedWake.h"
#include <algorithm>
#include <cmath>

using dtcc_qes::BlendedWakeModel;

WakeLattice::WakeLattice(double x0, double y0, double h, int rows, int strips)
  : x0_(x0), y0_(y0), h_(h), rows_(rows), strips_(strips),
    data_(std::size_t(rows)*strips), eligible_(data_.size(), true)
{}

double blendedTaper(double ratio)
{
  double t = std::clamp((ratio - BlendedWakeModel::taper_from) /
                        (BlendedWakeModel::taper_to - BlendedWakeModel::taper_from), 0., 1.);
  return 1. - t*t*(3.-2.*t);
}

void WakeLattice::blurAcross(double spread, double x_origin)
{
  std::vector<double> kernel;
  std::vector<WakeValues> filtered(strips_);
  std::vector<double> accumulation(strips_);
  for (int n = 0; n < rows_; ++n) {
    const double scale = spread * std::max(0., rowX(n) - x_origin) / h_;
    const int radius = int(std::ceil(BlendedWakeModel::gaussian_cutoff * scale));
    auto *row = &values(n,0);
    auto *allowed = &eligible_[index(n,0)];
    if (radius == 0) {
      for (int t = 0; t < strips_; ++t) if (!allowed[t]) row[t] = {};
      continue;
    }
    kernel.resize(2*radius+1);
    // Integrate bins by differences of tail probabilities, avoiding cancellation
    // in the tails. Symmetry normalises the whole finite kernel only once.
    double left = .5*std::erfc(.5/(std::sqrt(2.)*scale));
    kernel[radius] = 1.-2.*left;
    for (int j = 1; j <= radius; ++j) {
      double right = .5*std::erfc((j+.5)/(std::sqrt(2.)*scale));
      kernel[radius-j] = kernel[radius+j] = left-right;
      left = right;
    }
    for (auto &weight : kernel) weight /= 1.-2.*left;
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
      while (first < last && row[last-1] == WakeValues{}) --last;
      if (first < last) {
        const int lo=std::max(begin,first-radius), hi=std::min(end,last+radius);
        for (int f=0; f<5; ++f) {
          std::fill(accumulation.begin()+lo,accumulation.begin()+hi,0.);
          for (int j=first; j<last; ++j) {
            const double value=row[j][f];
            if (value==0.) continue;
            const int left=std::max(begin,j-radius),right=std::min(end,j+radius+1);
            const double *weights=kernel.data()+(radius+left-j);
            for (int t=left;t<right;++t)
              accumulation[t]+=value*weights[t-left];
          }
          for (int t=lo;t<hi;++t) filtered[t][f]=float(accumulation[t]);
        }
      }
      begin = end;
    }
    std::copy(filtered.begin(), filtered.end(), row);
  }
}
