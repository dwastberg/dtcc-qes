#include "building_fixtures.h"
#include "solver/solver.h"
#include "winds/WINDSGeneralData.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace dtcc_qes;
using namespace dtcc_qes::solver;
static std::array<double,3> run(bool exposed,double obstacle_height,double x=150) {
  GridConfig g; g.nx=200;g.ny=100;g.nz=60;g.cell_size=2;g.max_cells=2000000;
  ModelSettings m;m.exposed_faces=exposed;
  auto b=test_fixture::rectangle(100,90,20,20,60);
  test_fixture::append(b,{x,97,x,103,x+6,103,x+6,97,x,97},obstacle_height);
  ModelInputs input(g,m,b);input.set_condition({5,270,10});
  WINDSGeneralData w(make_domain(input),input.buildings,input.parameterizations,input.inflow.site_z0);
  w.applyWindProfile(input.inflow);w.applyParametrizations();
  PoissonOperator op(w);SolverState<float> state(op);
  state.begin(ConditionInputs(w),500,StopRule::FixedSweeps);state.advance(500);state.finalize(FaceDestination(w));
  std::array<double,3> values;int index=0;
  for(int i:{85,100,120}) {
    const auto f=w.domain.face(i,50,1);
    values[index++]=std::hypot(.5*(w.u[f]+w.u[f+1]),.5*(w.v[f]+w.v[f+w.domain.nx()]));
  }
  return values;
}
// Isolate the upstream building's wake before projection or the blocker's own wake.
static void check_source_shadow(double blocker_height)
{
  GridConfig grid;
  grid.nx = 200;
  grid.ny = 100;
  grid.nz = 61;
  grid.dz_layers.assign(grid.nz, 2.0);
  grid.dz_layers[0] = grid.dz_layers[1] = 1.0;
  ModelSettings settings;
  settings.exposed_faces = true;
  auto buildings = test_fixture::rectangle(100, 90, 20, 20, 60);
  test_fixture::append(buildings, {150,97, 150,103, 156,103, 156,97, 150,97}, blocker_height);
  ModelInputs input(grid, settings, buildings);
  input.set_condition({5, 270, 10});
  WINDSGeneralData wind(make_domain(input), input.buildings, input.parameterizations, input.inflow.site_z0);
  wind.applyWindProfile(input.inflow);
  auto *source = wind.allBuildingsV.front();
  source->resetConditionState();
  const auto roof = wind.domain.face(source->i_building_cent, source->j_building_cent, source->k_end);
  source->incident_u = wind.u0[roof];
  source->incident_v = wind.v0[roof];
  source->incident_dir = std::atan2(source->incident_v, source->incident_u);

  // u-face centres (166, 101, 1.5) and (166, 105, 1.5) lie behind and beside the blocker.
  const auto shadow = wind.domain.face(83, 50, 2);
  const auto open = wind.domain.face(83, 52, 2);
  const float before_shadow = wind.u0[shadow], before_open = wind.u0[open];
  source->polygonWake(&wind, source->ID);
  const float deficit = before_shadow - wind.u0[shadow];
  if (before_open - wind.u0[open] <= 1e-4 * before_open)
    throw std::runtime_error("Open strip does not see the source wake");
  if (blocker_height == 48 && deficit != 0)
    throw std::runtime_error("Tall blocker lets the source wake enter its shadow");
  if (blocker_height == 4 && deficit <= 1e-4 * before_shadow)
    throw std::runtime_error("Low blocker terminates the source wake");
}

// Same transect and vertical faces as the solved-field Python reference.
static double sharp_lateral_gradient(double spacing)
{
  GridConfig grid;
  grid.cell_size = spacing;
  grid.nx = grid.ny = static_cast<int>(200 / spacing);
  grid.nz = 42;
  grid.max_cells = 12000000;
  grid.dz_layers.assign(24, 1.0);
  grid.dz_layers.insert(grid.dz_layers.end(), 18, 2.0);
  ModelInputs input(grid, ModelSettings{}, test_fixture::rectangle(90, 85, 20, 30, 20));
  input.set_condition({5, 270, 10});
  WINDSGeneralData wind(make_domain(input), input.buildings, input.parameterizations, input.inflow.site_z0);
  wind.applyWindProfile(input.inflow);
  wind.applyParametrizations();
  double peak = 0;
  for (int i = static_cast<int>(150 / spacing); i * spacing <= 170; ++i) {
    for (int j = 1; j < grid.ny - 2; ++j) {
      auto a = wind.domain.face(i, j, 2);
      auto b = wind.domain.face(i, j + 1, 2);
      peak = std::max(peak, std::abs(wind.u0[b] - wind.u0[a]) / spacing);
    }
  }
  return peak;
}

int main(int argc,char**) try {
  bool enforce=argc==1;
  const double coarse = sharp_lateral_gradient(1.0);
  const double fine = sharp_lateral_gradient(0.5);
  if (!(coarse > 0 && fine / coarse >= 1.6))
    throw std::runtime_error("Sharp wake fixture lost its grid-dependent gradient");
  check_source_shadow(48);
  check_source_shadow(4);
  for(auto scenario:{std::array<double,2>{4,150},{48,150},{4,120}}) {
    auto strict=run(false,scenario[0],scenario[1]),exposed=run(true,scenario[0],scenario[1]);
    std::cout<<"height "<<scenario[0]<<" x "<<scenario[1];
    for(int i=0;i<3;++i)std::cout<<" "<<strict[i]<<"/"<<exposed[i];std::cout<<std::endl;
    // F3 changes the pressure-corrected controls by <0.001 m/s; retain
    // the termination check without freezing unrelated roof-reference arithmetic.
    if(enforce && scenario[0]==48) {
      const double expected[]={.221810,2.09881,2.42385};
      for(int i=0;i<3;++i)if(std::abs(exposed[i]-expected[i])>1e-3)
        throw std::runtime_error("Tall obstacle wake changed");
    }
    if(enforce && scenario[1]==120) {
      const double expected[]={2.32239,2.34970,2.45106};
      for(int i=0;i<3;++i)if(std::abs(exposed[i]-expected[i])>1e-3)
        throw std::runtime_error("Touching obstacle wake changed");
    }
    if(enforce && scenario[0]==4 && scenario[1]==150)
      for(int i=0;i<3;++i)if(std::abs(strict[i]-exposed[i])>.15)throw std::runtime_error("Low obstacle terminates tower wake");
  }
} catch(const std::exception &e) {std::cerr<<e.what()<<'\n';return 1;}
