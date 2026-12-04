// SPDX-License-Identifier: GPL-3.0-only
#pragma once

#include "dtcc/api/wake_model.h"
#include <array>
#include <cmath>
#include <vector>

enum class WakeField : int { CavityWeight, CavityValue, FarWeight, FarDeficit, CavityW };

// Premultiplied contributions so interpolation and convolution remain linear.
struct WakeValues : std::array<float, 5>
{
  float horizontal(double roof, double incoming) const
  { return roof * (*this)[1] + incoming * (1. - (*this)[0] - (*this)[3]); }
  float vertical(double incoming) const
  { return (1. - (*this)[0] - (*this)[2]) * incoming + (*this)[4]; }
};

struct WakeBlurKernels
{
  std::vector<int> radius;
  std::vector<std::size_t> offset;
  std::vector<double> weights;

  static WakeBlurKernels build(int max_rows, double x0, double h, double spread, double x_origin);
};

struct WakeBlurScratch
{
  std::vector<WakeValues> filtered;
  std::vector<double> accumulation;
};

class WakeLattice
{
public:
  WakeLattice() = default;
  WakeLattice(double x0, double y0, double h, int rows, int strips);
  void reset(double x0, double y0, double h, int rows, int strips);
  double rowX(int n) const { return x0_ + (n + .5)*h_; }
  double stripY(int t) const { return y0_ + (t + .5)*h_; }
  int rows() const { return rows_; }
  int strips() const { return strips_; }
  float &at(WakeField f, int n, int t) { return values(n,t)[int(f)]; }
  float at(WakeField f, int n, int t) const { return data_[index(n,t)][int(f)]; }
  WakeValues &values(int n, int t) { return data_[index(n,t)]; }
  void setEligible(int n, int t, bool value) { eligible_[index(n,t)] = value; }
  void blurAcross(double spread, double x_origin);
  void blurAcross(const WakeBlurKernels &kernels, WakeBlurScratch &scratch);
  // The caller checks the physical target. A forbidden bin centre can lie
  // on the other side of a wall from that target. Retain the original weight
  // of each eligible, visible donor even when that nearest centre is blocked.
  template<class Visible>
  WakeValues sampleVisible(double x, double y, Visible visible) const;
  WakeValues sample(double x, double y) const
  { return sampleVisible(x,y,[](double,double){ return true; }); }
  float sample(WakeField f, double x, double y) const { return sample(x,y)[int(f)]; }

private:
  std::size_t index(int n, int t) const { return std::size_t(n)*strips_ + t; }
  double x0_ = 0., y0_ = 0., h_ = 1.;
  int rows_ = 0, strips_ = 0;
  std::vector<WakeValues> data_;
  std::vector<unsigned char> eligible_;
};

double blendedTaper(double ratio);

template<class Visible>
WakeValues WakeLattice::sampleVisible(double x, double y, Visible visible) const
{
  double rn = (x-x0_)/h_, rt = (y-y0_)/h_;
  if (rn < 0 || rn >= rows_ || rt < 0 || rt >= strips_) return {};
  int containing_n = int(rn), containing_t = int(rt);
  rn -= .5;
  rt -= .5;
  int n = int(std::floor(rn)), t = int(std::floor(rt));
  double a = rn-n, b = rt-t;
  WakeValues result{};
  for (int i = 0; i <= 1; ++i) {
    if (n+i < 0 || n+i >= rows_) continue;
    for (int j = 0; j <= 1; ++j) {
      if (t+j < 0 || t+j >= strips_) continue;
      auto pos = index(n+i,t+j);
      if (!eligible_[pos]) continue;
      // A diagonal donor cannot pass between two touching blocked bins.
      if (!eligible_[index(containing_n,t+j)] && !eligible_[index(n+i,containing_t)]) continue;
      if (!visible(rowX(n+i),stripY(t+j))) continue;
      double weight = (i ? a : 1-a)*(j ? b : 1-b);
      for (int f = 0; f < 5; ++f) result[f] += weight*data_[pos][f];
    }
  }
  return result;
}

// A bilinear donor is at most sqrt(2) half-cells from its receiver. In grid
// coordinates their segment can cross one x and one y grid line. When both
// endpoints are fluid, only a diagonal crossing can pass through a solid.
template<class IsSolid>
bool wakeDonorVisible(double x, double y, double donor_x, double donor_y, IsSolid solid)
{
  int i=int(std::floor(x)), j=int(std::floor(y));
  int di=int(std::floor(donor_x)), dj=int(std::floor(donor_y));
  if (i==di || j==dj) return true;
  double edge_x=di>i ? i+1 : i, edge_y=dj>j ? j+1 : j;
  double tx=(edge_x-x)/(donor_x-x), ty=(edge_y-y)/(donor_y-y);
  if (tx<ty) return !solid(di,j);
  if (ty<tx) return !solid(i,dj);
  return !solid(di,j) || !solid(i,dj);
}
