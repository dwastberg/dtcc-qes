#pragma once

#include "dtcc/api/wake_model.h"
#include <array>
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

class WakeLattice
{
public:
  WakeLattice(double x0, double y0, double h, int rows, int strips);
  double rowX(int n) const { return x0_ + (n + .5)*h_; }
  double stripY(int t) const { return y0_ + (t + .5)*h_; }
  int rows() const { return rows_; }
  int strips() const { return strips_; }
  float &at(WakeField f, int n, int t) { return values(n,t)[int(f)]; }
  float at(WakeField f, int n, int t) const { return data_[index(n,t)][int(f)]; }
  WakeValues &values(int n, int t) { return data_[index(n,t)]; }
  void setEligible(int n, int t, bool value) { eligible_[index(n,t)] = value; }
  void blurAcross(double spread, double x_origin);
  WakeValues sample(double x, double y) const;
  float sample(WakeField f, double x, double y) const { return sample(x,y)[int(f)]; }

private:
  std::size_t index(int n, int t) const { return std::size_t(n)*strips_ + t; }
  double x0_, y0_, h_;
  int rows_, strips_;
  std::vector<WakeValues> data_;
  std::vector<unsigned char> eligible_;
};

double blendedTaper(double ratio);
