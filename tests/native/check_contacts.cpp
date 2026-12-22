#include "building_fixtures.h"
#include "model_inputs.h"
#include "wind_runner.h"
#include "winds/WINDSGeneralData.h"
#include "winds/PolyBuilding.h"
#include "winds/PolygonRings.h"
#include "winds/DistrictBackground.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <limits>
#include <memory>

using namespace dtcc_qes;
static void require(bool v, const char *message) { if (!v) throw std::runtime_error(message); }
static void rejects(const BuildingArrays &arrays)
{
  try { ModelInputs input(GridConfig{},ModelSettings{},arrays); }
  catch (const std::invalid_argument &) { return; }
  throw std::runtime_error("Malformed rings accepted");
}
using test_fixture::append;
int main()
{
  GridConfig grid; grid.nx=40; grid.ny=30; grid.nz=24; grid.cell_size=1;
  ModelSettings model; model.exposed_faces=true; model.sensor_x=5; model.sensor_y=5;
  BuildingArrays arrays{{},{0},{},{},{}};
  append(arrays,{8,8,8,20,20,20,20,8,8,8},6);
  append(arrays,{20,8,20,14,28,14,28,8,20,8},12);
  ModelInputs input(grid,model,arrays);
  WINDSGeneralData data(make_domain(input),input.buildings,input.parameterizations,.1);
  auto *low=dynamic_cast<PolyBuilding*>(data.allBuildingsV[0]);
  auto *high=dynamic_cast<PolyBuilding*>(data.allBuildingsV[1]);
  require(!low->faceExposed(&data,2,20,10,3),"Shared wall exposed below neighbor roof");
  require(low->faceExposed(&data,2,20,18,3),"Uncovered part of shared wall hidden");
  require(!high->faceExposed(&data,0,20,10,3),"High wall exposed below low roof");
  require(high->faceExposed(&data,0,20,10,9),"Height-step wall hidden above low roof");
  std::fill(data.icellflag.begin(),data.icellflag.end(),1);
  require(!low->faceExposed(&data,2,20,10,3),"Exposure used mutable parameterization flags");

  BuildingArrays blocked{{},{0},{},{},{}};
  append(blocked,{8,8,8,20,20,20,20,8,8,8},6);
  append(blocked,{20,8,20,20,28,20,28,8,20,8},12);
  ModelInputs blocked_input(grid,model,blocked);
  blocked_input.set_condition(WindCondition{});
  WINDSGeneralData blocked_data(make_domain(blocked_input),blocked_input.buildings,blocked_input.parameterizations,.1);
  blocked_data.applyWindProfile(blocked_input.inflow);
  const auto initial_flags=blocked_data.icellflag;
  auto *source=dynamic_cast<PolyBuilding*>(blocked_data.allBuildingsV[0]);
  source->polygonWake(&blocked_data,0); source->streetCanyon(&blocked_data);
  require(blocked_data.icellflag==initial_flags,"Hidden wall cast wake or canyon through neighbor");

  BuildingArrays shallow{{},{0},{},{},{}};
  append(shallow,{18,8,18,20,20,20,20,8,18,8},6);
  append(shallow,{20,8,20,20,28,20,28,8,20,8},12);
  ModelInputs shallow_input(grid,model,shallow); shallow_input.set_condition(WindCondition{});
  WINDSGeneralData shallow_data(make_domain(shallow_input),shallow_input.buildings,shallow_input.parameterizations,.1);
  shallow_data.applyWindProfile(shallow_input.inflow);
  const auto sample=shallow_data.domain.face(16,14,3);
  const auto before=shallow_data.u0[sample];
  shallow_data.allBuildingsV[1]->upwindCavity(&shallow_data);
  require(shallow_data.u0[sample]==before,"Hidden upwind wall projected cavity through shallow neighbor");

  BuildingArrays oblique{{},{0},{},{},{}};
  append(oblique,{8,8,8,20,20,8,8,8},6);
  append(oblique,{8,20,20,20,20,8,8,20},12);
  ModelInputs oblique_input(grid,model,oblique);
  WINDSGeneralData oblique_data(make_domain(oblique_input),oblique_input.buildings,oblique_input.parameterizations,.1);
  auto *oblique_low=dynamic_cast<PolyBuilding*>(oblique_data.allBuildingsV[0]);
  auto *oblique_high=dynamic_cast<PolyBuilding*>(oblique_data.allBuildingsV[1]);
  require(!oblique_low->faceExposed(&oblique_data,1,14,14,3),"Oblique shared wall exposed");
  require(oblique_high->faceExposed(&oblique_data,2,14,14,9),"Oblique step wall hidden above low roof");

  BuildingArrays junction{{},{0},{},{},{}};
  append(junction,{8,8,8,20,20,20,20,14,20,8,8,8},6);
  ModelInputs junction_input(grid,model,junction);
  WINDSGeneralData junction_data(make_domain(junction_input),junction_input.buildings,junction_input.parameterizations,.1);
  require(junction_data.allBuildingsV[0]->polygonVertices.size()==5,"Collinear topology vertex split parameterization face");
  require(junction_data.allBuildingsV[0]->maskVertices.size()==6,"Parameter face merge lost raster topology vertices");

  junction.ring_offsets=junction.offsets;
  auto disabled=model; disabled.exposed_faces=false;
  ModelInputs canonical_input(grid,disabled,junction);
  WINDSGeneralData canonical_data(make_domain(canonical_input),canonical_input.buildings,canonical_input.parameterizations,.1);
  require(canonical_data.allBuildingsV[0]->polygonVertices.size()==5,"Exposure-off changed canonical parameterization faces");

  BuildingArrays courtyard{{},{0},{},{},{}};
  append(courtyard,{8,8,8,20,20,20,20,8,8,8, 12,12,16,12,16,16,12,16,12,12},10);
  courtyard.ring_offsets={0,5,10};
  ModelInputs rings(grid,model,courtyard);
  WINDSGeneralData ring_data(make_domain(rings),rings.buildings,rings.parameterizations,.1);
  auto *building=dynamic_cast<PolyBuilding*>(ring_data.allBuildingsV[0]);
  require(!building->isFace(4) && !building->isFace(9),"Jump or closing sentinel treated as a face");
  require(building->previousFace(5)==8 && building->nextFace(8)==5,"Hole neighbors crossed rings");
  require(!building->containsXY(14,14) && building->containsXY(10,10),"Hole membership is wrong");
  // The reference point samples the incident wind and anchors the wind-aligned
  // frame, so it must be in the footprint; this block's vertex mean is the courtyard.
  require(building->containsXY(building->building_cent_x,building->building_cent_y),
          "Courtyard reference point outside footprint");
  BuildingArrays ell{{},{0},{},{},{}};
  append(ell,{8,8,8,20,12,20,12,12,20,12,20,8,8,8},10);
  ModelInputs ell_input(grid,model,ell);
  WINDSGeneralData ell_data(make_domain(ell_input),ell_input.buildings,ell_input.parameterizations,.1);
  const auto *ell_building=ell_data.allBuildingsV[0];
  require(ell_building->containsXY(ell_building->building_cent_x,ell_building->building_cent_y),
          "L-shape reference point outside footprint");
  // Footprints whose vertex mean is inside keep it bit-for-bit.
  require(low->building_cent_x==14.f && low->building_cent_y==14.f,"Convex reference point left the vertex mean");
  require(ring_data.icellflag_initial[ring_data.domain.cell(14,14,3)]==1,"Courtyard rasterized solid");
  require(building->faceExposed(&ring_data,5,14,12,3),"Courtyard wall not exposed");
  for (bool exposed: {false,true}) {
    auto settings=model; settings.exposed_faces=exposed;
    WindRunner courtyard_runner; Messages messages;
    courtyard_runner.prepare(grid,settings,courtyard,messages);
    SolverOptions options; options.max_iterations=3;
    for (double direction: {0.,90.,180.,270.,25.}) {
      auto condition=WindCondition{}; condition.direction=direction;
      const auto result=courtyard_runner.solve(condition,options,messages);
      for (auto v: result.velocity) require(std::isfinite(v),"Courtyard flow nonfinite");
    }
  }
  BuildingArrays tiny_hole{{},{0},{},{},{}};
  append(tiny_hole,{8,8,8,20,20,20,20,8,8,8, 14.1,14.1,14.3,14.1,14.3,14.3,14.1,14.3,14.1,14.1},10);
  tiny_hole.ring_offsets={0,5,10};
  ModelInputs tiny_input(grid,model,tiny_hole);
  WINDSGeneralData tiny_data(make_domain(tiny_input),tiny_input.buildings,tiny_input.parameterizations,.1);
  auto *tiny_building=dynamic_cast<PolyBuilding*>(tiny_data.allBuildingsV[0]);
  require(!tiny_building->faceExposed(&tiny_data,5,14.2,14.1,3),"Subcell courtyard ray passed through opposite source wall");

  auto modified=rings.parameterizations; modified.streetCanyonFlag=2; modified.upwindCavityFlag=3;
  WINDSGeneralData modified_data(make_domain(rings),rings.buildings,modified,.1);
  rings.set_condition(WindCondition{}); modified_data.applyWindProfile(rings.inflow);
  modified_data.applyParametrizations();
  for (auto v: modified_data.u0) require(std::isfinite(v),"Ring handling failed in modified parameterizations");
  for (auto v: modified_data.v0) require(std::isfinite(v),"Modified canyon ring flow nonfinite");

  auto bad=courtyard;
  bad.ring_offsets={0,4,10}; rejects(bad);
  bad.ring_offsets={0,std::numeric_limits<std::int64_t>::min(),10}; rejects(bad);
  bad=courtyard;
  for (int i=5; i<10; ++i) { bad.vertices[2*i]=courtyard.vertices[2*(14-i)]; bad.vertices[2*i+1]=courtyard.vertices[2*(14-i)+1]; }
  rejects(bad);
  bad=courtyard; bad.vertices[10]=30; rejects(bad);
  bad=courtyard; bad.vertices[14]=8; bad.vertices[15]=20; rejects(bad);

  // The upstream cavity is fitted to the gap in front of a separated downstream
  // neighbour with exposed faces as with strict footprints (WAKE_UPDATE_V2.md,
  // section 3.5): two equal 80 m slabs 15 m apart, wind across, canyon model off.
  {
    GridConfig slab_grid; slab_grid.nx=112; slab_grid.ny=80; slab_grid.nz=24; slab_grid.cell_size=2.5;
    BuildingArrays slabs{{},{0},{},{},{}};
    append(slabs,{60,60,60,140,70,140,70,60,60,60},20);
    append(slabs,{85,60,85,140,95,140,95,60,85,60},20);
    const auto initial=[&](bool exposed) {
      ModelSettings settings; settings.sensor_x=5; settings.sensor_y=5; settings.street_canyon_flag=0; settings.sidewall_flag=0;
      settings.exposed_faces=exposed;
      auto arrays=slabs;
      if (exposed) arrays.ring_offsets=arrays.offsets;
      ModelInputs input(slab_grid,settings,arrays); input.set_condition(WindCondition{});
      auto data=std::make_unique<WINDSGeneralData>(make_domain(input),input.buildings,input.parameterizations,.1);
      data->applyWindProfile(input.inflow);
      data->applyParametrizations();
      return data;
    };
    const auto strict=initial(false), exposed=initial(true);
    require(strict->icellflag==exposed->icellflag,"Exposed faces changed the gap cavity flags");
    require(strict->u0==exposed->u0 && strict->v0==exposed->v0 && strict->w0==exposed->w0,
            "Exposed faces changed the gap cavity velocities");
    // The gap strips close their cavity at the downstream wall and write no far wake.
    const auto &d=exposed->domain;
    int cavity=0;
    for (int k=1;k<d.nz()-1;++k) for (int j=25;j<55;++j) for (int i=28;i<34;++i) {
      const auto flag=exposed->icellflag[d.cell(i,j,k)];
      require(flag!=5,"Far wake written in the gap between the slabs");
      cavity+=flag==4;
    }
    require(cavity>0,"No cavity in the gap between the slabs");
  }

  // An explicit ring ending replaces the old 0.1 m closure heuristic in opt-in mode.
  BuildingArrays close{{},{0},{},{},{}};
  append(close,{8,8,8.04,8.04,8,20,20,20,20,8,8,8},10);
  WindRunner runner; Messages messages; runner.prepare(grid,model,close,messages);
  SolverOptions options; options.max_iterations=3;
  const auto result=runner.solve(WindCondition{},options,messages);
  for (auto v: result.velocity) require(std::isfinite(v),"Near-closure vertex produced nonfinite flow");

  // Ring-aware area and boundary distance: courtyard outer 20x20 minus hole 8x8 = 336 m^2.
  {
    const std::vector<std::size_t> offsets{0, 5, 10};
    auto check_courtyard = [&](double ox, double oy, bool flip_hole) {
      // Outer CW starting at (0,0); inner hole offset asymmetrically at [6,14]x[10,18] so the
      // fictitious jump segment from (0,0) to (6,10) differs from any diagonal symmetry.
      std::vector<double> x{ox+0, ox+0, ox+20, ox+20, ox+0,  ox+6, ox+14, ox+14, ox+6, ox+6};
      std::vector<double> y{oy+0, oy+20, oy+20, oy+0, oy+0,  oy+10, oy+10, oy+18, oy+18, oy+10};
      if (flip_hole) {
        std::reverse(x.begin() + 5, x.end());
        std::reverse(y.begin() + 5, y.end());
      }
      const double a = polygon_rings::footprintArea(
        x.size(), offsets, [&](std::size_t i){ return x[i]; }, [&](std::size_t i){ return y[i]; });
      require(std::abs(a - 336.0) < 1e-9, "Courtyard footprintArea is not 336 or varies with translation/winding");
      // Inside solid wall -> 0; at courtyard centre (10,14) -> distance 4 to inner wall (d^2 = 16).
      const double d_solid = polygon_rings::distanceSqToRings(
        x.size(), offsets, [&](std::size_t i){ return x[i]; }, [&](std::size_t i){ return y[i]; }, ox+2, oy+2);
      require(d_solid == 0.0, "Solid wall point reported nonzero distance");
      const double d_hole = polygon_rings::distanceSqToRings(
        x.size(), offsets, [&](std::size_t i){ return x[i]; }, [&](std::size_t i){ return y[i]; }, ox+10, oy+14);
      require(std::abs(d_hole - 16.0) < 1e-9, "Courtyard interior point distanceSq is wrong");
      // If outer starts at (0,0) and hole starts at (14,18), the fictitious jump edge passes right
      // through (7,9) -> shift hole start to (14,18) so the jump chord crosses the courtyard interior (10,13).
    };
    for (auto [ox, oy] : std::vector<std::pair<double,double>>{{0,0}, {500,0}, {0,300}, {10000,-5000}}) {
      check_courtyard(ox, oy, false);
      check_courtyard(ox, oy, true);
    }
    // Explicit jump-chord test: outer ends at (0,0), hole starts at (14,14) -> fictitious chord passes
    // through courtyard centre (10,10). True distance from (10,10) to hole walls [6,14]x[6,14] is 4 (d^2=16).
    std::vector<double> x{0, 0, 20, 20, 0,  14, 6, 6, 14, 14};
    std::vector<double> y{0, 20, 20, 0, 0,  14, 14, 6, 6, 14};
    const double d_chord = polygon_rings::distanceSqToRings(
      x.size(), offsets, [&](std::size_t i){ return x[i]; }, [&](std::size_t i){ return y[i]; }, 10.0, 10.0);
    require(std::abs(d_chord - 16.0) < 1e-9, "Fictitious jump chord polluted courtyard distanceSq");
  }

  // District background and tall-building models: courtyard area and zone weights must match exact
  // (outer - hole) area and remain invariant under asymmetric translation within the domain.
  {
    GridConfig big; big.nx = 120; big.ny = 60; big.nz = 24; big.cell_size = 4.0; // 480 m x 240 m
    auto make_scene = [&](double shift_x) {
      BuildingArrays arr{{},{0},{},{},{}};
      // Courtyard block: 20x20 outer, 8x8 hole (area = 336 m^2), H = 10 m.
      const double cx0 = 40.0 + shift_x, cy0 = 80.0;
      append(arr, {cx0,cy0, cx0,cy0+20, cx0+20,cy0+20, cx0+20,cy0, cx0,cy0,
                   cx0+6,cy0+10, cx0+14,cy0+10, cx0+14,cy0+18, cx0+6,cy0+18, cx0+6,cy0+10}, 10.0);
      arr.ring_offsets = {0, 5, 10};
      // Solid mid-rise block: 10x10 (area = 100 m^2), H = 30 m.
      const double sx0 = 80.0 + shift_x, sy0 = 84.0;
      append(arr, {sx0,sy0, sx0,sy0+10, sx0+10,sy0+10, sx0+10,sy0, sx0,sy0}, 30.0);
      arr.ring_offsets.push_back(15);
      // Tall tower: 10x10, H = 48 m, placed between them so both are neighbours.
      const double tx0 = 64.0 + shift_x, ty0 = 108.0;
      append(arr, {tx0,ty0, tx0,ty0+10, tx0+10,ty0+10, tx0+10,ty0, tx0,ty0}, 48.0);
      arr.ring_offsets.push_back(20);
      return arr;
    };
    ModelSettings s; s.sensor_x = 10; s.sensor_y = 10; s.wake_flag = 2;
    s.district_background = true; s.tall_buildings_flag = 1;
    auto eval = [&](double shift_x) {
      auto arr = make_scene(shift_x);
      ModelInputs inp(big, s, arr);
      WindCondition cond; cond.speed = 5.0; cond.direction = 270.0; cond.reference_height = 10.0;
      inp.set_condition(cond);
      auto data = std::make_unique<WINDSGeneralData>(make_domain(inp), inp.buildings, inp.parameterizations, .1);
      data->applyWindProfile(inp.inflow);
      data->applyParametrizations();
      return data;
    };
    auto a = eval(0.0), b = eval(200.0); // asymmetric shift along +x only (50 cells)
    // Check district mean height at the neighbourhood centre matches exact (336*10 + 100*30 + 100*48) / 536.
    const double expected_h = (336.0 * 10.0 + 100.0 * 30.0 + 100.0 * 48.0) / (336.0 + 100.0 + 100.0);
    const auto cell_at = [&](const district_background::Field &f, double x, double y) {
      return int(x / district_background::coarse) + int(y / district_background::coarse) * f.nx;
    };
    const float ha = a->district.height[cell_at(a->district, 70.0, 100.0)];
    const float hb = b->district.height[cell_at(b->district, 270.0, 100.0)];
    require(std::abs(ha - expected_h) < 1e-3 && std::abs(hb - expected_h) < 1e-3,
            "District mean height did not use exact ring-aware courtyard area");
    // Check tallBuildingWeight around the tower is identical after shifting by 50 cells in x.
    float max_w = 0.0f;
    for (int k = 1; k < 5; ++k)
      for (int j = 20; j < 36; ++j)
        for (int i = 10; i < 26; ++i) {
          const float wa = a->tallBuildingWeight[a->domain.face(i, j, k)];
          const float wb = b->tallBuildingWeight[b->domain.face(i + 50, j, k)];
          require(std::abs(wa - wb) < 1e-5f, "Tall-building weight changed under asymmetric translation");
          max_w = std::max(max_w, wa);
        }
    require(max_w > 0.1f, "Tall-building zone was not active in courtyard translation test");
  }
}
