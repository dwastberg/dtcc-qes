#include "winds/BlendedWake.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void check(bool passed, const char *message)
{
  if (!passed) throw std::runtime_error(message);
}
constexpr auto X = WakeField::CavityWeight;
void lattice_blur_conserves_row_integral()
{
  for (double scale : {.125, .25, .49999, .5, .50001, .99, 1., 1.01, 2., 4., 8.}) {
    WakeLattice grid(19.875, -12.5, .25, 1, 100);
    for (int t = 40; t < 60; ++t) grid.at(X, 0, t) = 1;
    const double sigma = .25 * scale;
    grid.blurAcross(sigma / 20, 0);
    double sum = 0;
    for (int t = 0; t < grid.strips(); ++t) {
      const double y = grid.stripY(t);
      const double exact = .5 * (std::erf((y+2.5)/(std::sqrt(2.)*sigma)) -
                                 std::erf((y-2.5)/(std::sqrt(2.)*sigma)));
      check(std::abs(exact-grid.at(X, 0, t)) < 1e-6, "Gaussian bin integral");
      sum += grid.at(X, 0, t);
    }
    check(std::abs(sum-20) < 1e-5, "Row integral");
  }
}

void lattice_identity_and_independence()
{
  WakeLattice pair(0, 0, 1, 2, 12);
  for (int n = 0; n < 2; ++n)
    for (int t = 0; t < 12; ++t) pair.at(X, n, t) = float(n+t);
  pair.blurAcross(1, .5);
  for (int n = 0; n < 2; ++n) {
    WakeLattice single(n, 0, 1, 1, 12);
    for (int t = 0; t < 12; ++t) single.at(X, 0, t) = float(n+t);
    single.blurAcross(1, .5);
    for (int t = 0; t < 12; ++t) {
      check(single.at(X, 0, t) == pair.at(X, n, t), "Row independence");
      if (!n) check(pair.at(X, n, t) == t, "Zero sigma");
    }
  }
}
void lattice_barriers_and_sampling()
{
  WakeLattice grid(0, 0, 1, 2, 12);
  for (int n = 0; n < 2; ++n) {
    for (int t = 0; t < 6; ++t) grid.at(X, n, t) = n + t;
    grid.setEligible(n, 5, false);
  }
  check(grid.sample(X, .5, 2.5) == 2 && grid.sample(X, 1., 3.) == 3 &&
        grid.sample(X, -1, 2.) == 0, "Bilinear sampling");
  grid.blurAcross(2, -1);
  for (int n = 0; n < 2; ++n)
    for (int t = 5; t < 12; ++t) check(grid.at(X, n, t) == 0, "Barrier leakage");
}
void displaced_barriers()
{
  // With a wall at y=1.15 the target at 1.1 is on the fluid side. Its
  // nearest node (1.5) is solid. The donor at .5 retains its 0.4 weight.
  WakeLattice wall(0,0,1,1,2);
  wall.at(X,0,0)=1;
  wall.setEligible(0,1,false);
  check(std::abs(wall.sample(X,.5,1.1)-.4)<1e-6,"Lost donor on fluid side of wall");

  WakeLattice diagonal(0,0,1,2,2);
  diagonal.at(X,1,1)=1;
  diagonal.setEligible(0,1,false);
  diagonal.setEligible(1,0,false);
  check(diagonal.sample(X,.9,.9)==0,"Donor crosses closed lattice corner");
  diagonal.setEligible(1,0,true);
  check(std::abs(diagonal.sample(X,.9,.9)-.16)<1e-6,"Open path to diagonal donor");

  // A real Cartesian solid can cut the diagonal segment even when its two
  // endpoints, and the wind-frame donors bracketing the target, are fluid.
  auto east=[](int i,int j){return i==1 && j==0;};
  auto north=[](int i,int j){return i==0 && j==1;};
  auto both=[&](int i,int j){return east(i,j) || north(i,j);};
  check(!wakeDonorVisible(.85,.80,1.25,1.10,east),"Donor crosses solid east cell");
  check(wakeDonorVisible(.85,.80,1.25,1.10,north),"Obstructed wrong diagonal");
  check(!wakeDonorVisible(.75,.75,1.25,1.25,both),"Closed physical corner");
  check(wakeDonorVisible(.75,.75,1.25,1.25,east),"Open physical corner");
  check(diagonal.sampleVisible(.9,.9,[](double,double){return false;})[0]==0,
        "Invisible physical donor");
}
void taper_and_mixing()
{
  check(blendedTaper(2.5)==1 && blendedTaper(3)==.5 && blendedTaper(3.5)==0, "Taper endpoints");
  for(int t=1;t<=400;++t) check(blendedTaper(.01*t)<=blendedTaper(.01*(t-1)), "Taper monotonicity");
  WakeValues f{.5f,-.15f,.5f,.4f,.2f};
  check(std::abs(f.horizontal(1, 3)-.15)<1e-6 && std::abs(f.vertical(2)-.2)<1e-6, "Weighted mix");
  for (double ratio : {2.5, 2.75, 3., 3.25, 3.5}) {
    WakeValues far{0, 0, float(blendedTaper(ratio)), 0, 0};
    check(std::abs(far.vertical(2) - 2*(1-blendedTaper(ratio)))<1e-6, "Vertical recovery");
  }
}
}

#include "check_wake_blend_geometry.h"

int main() try {
  lattice_blur_conserves_row_integral();
  lattice_identity_and_independence();
  lattice_barriers_and_sampling();
  displaced_barriers();
  taper_and_mixing();
  bool failed=false;
  auto run=[&](const char *name,void (*test)()) {
    try { test(); std::cout << "PASS " << name << std::endl; }
    catch(const std::exception &e) {
      std::cerr << "FAIL " << name << " " << e.what() << std::endl;
      failed=true;
    }
  };
  run("blend_off_is_code_two",blend_off_is_code_two);
  run("lateral_step_bounded_and_converges",lateral_step_bounded_and_converges);
  run("profiles",physical_profiles);
  run("domain_edge",domain_edge);
  run("courtyard_and_notch",courtyard_and_notch);
  run("tall_block_and_low_pass_over",tall_block_and_low_pass_over);
  run("rotated_wind_no_stripes",rotated_wind_no_stripes);
  run("tall_cavity_w_continuous",tall_cavity_w_continuous);
  run("thread_count_invariant",thread_count_invariant);
  return failed;
} catch(const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
