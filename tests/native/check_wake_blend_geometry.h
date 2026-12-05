#pragma once
#include "building_fixtures.h"
#include "winds/WINDSGeneralData.h"
#include "winds/PolyBuilding.h"
#include <memory>
#include <cstring>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
using namespace dtcc_qes;
GridConfig profile_grid(double spacing, double length = 200)
{
  GridConfig grid;
  grid.cell_size = spacing;
  grid.nx = int(length/spacing);
  grid.ny = int(200/spacing);
  grid.nz = 42;
  grid.max_cells = 16000000;
  grid.dz_layers.assign(24,1.);
  grid.dz_layers.insert(grid.dz_layers.end(),18,2.);
  return grid;
}

std::unique_ptr<WINDSGeneralData> make_wind(GridConfig grid, BuildingArrays buildings,
    double blend, double direction=270, ModelSettings settings={})
{
  ModelInputs input(grid, settings, buildings);
  if (blend >= 0) input.parameterizations.wakeBlend = blend;
  input.set_condition({5, direction, 10});
  auto w = std::make_unique<WINDSGeneralData>(make_domain(input),input.buildings,
                                               input.parameterizations,input.inflow.site_z0);
  w->applyWindProfile(input.inflow);
  return w;
}

double lateral_peak(const WINDSGeneralData &w, double spacing)
{
  double peak = 0;
  for (int i = int(150/spacing); i*spacing <= 170; ++i) {
    for (int j=1; j < w.domain.ny()-3; ++j) {
      auto f=w.domain.face(i,j,2);
      peak=std::max(peak,std::abs(w.u0[f+w.domain.nx()]-w.u0[f])/spacing);
    }
  }
  return peak;
}
void lateral_step_bounded_and_converges()
{
  for (double c : {.072,0.}) {
    double coarse=0;
    for (double dx : {1.,.5}) {
      auto w=make_wind(profile_grid(dx),test_fixture::rectangle(90,85,20,30,20),c);
      w->applyParametrizations();
      double peak=lateral_peak(*w,dx);
      std::cout << "native gradient c=" << c << " dx=" << dx << " peak=" << peak << std::endl;
      if (dx==1) coarse=peak;
      else check(c>0 ? peak/coarse <= 1.25 : peak/coarse >= 1.6,"Native gradient ratio");
    }
  }
}
}

namespace {
void source_wake(WINDSGeneralData &w)
{
  auto *b=w.allBuildingsV.front();
  b->resetConditionState();
  auto f=w.domain.face(b->i_building_cent,b->j_building_cent,b->k_end);
  b->incident_u=w.u0[f]; b->incident_v=w.v0[f];
  b->incident_dir=std::atan2(b->incident_v,b->incident_u);
  b->polygonWake(&w,b->ID);
}

struct NativeFields
{
  std::vector<float> u,v,w;
  std::vector<int> flags;
  explicit NativeFields(const WINDSGeneralData &a) : u(a.u0), v(a.v0), w(a.w0), flags(a.icellflag) {}
  bool matches(const WINDSGeneralData &a) const {
    auto equal=[](const auto &x,const auto &y) {
      return x.size()==y.size() && std::memcmp(x.data(),y.data(),x.size()*sizeof(x[0]))==0;
    };
    return equal(u,a.u0) && equal(v,a.v0) && equal(w,a.w0) && equal(flags,a.icellflag);
  }
};

void blend_off_is_code_two()
{
  auto b=test_fixture::rectangle(90,85,20,30,20);
  auto a=make_wind(profile_grid(2),b,-1);
  a->applyParametrizations();
  auto zero=make_wind(profile_grid(2),b,0);
  zero->applyParametrizations();
  check(NativeFields(*a).matches(*zero),"Explicit zero differs from default");
}

struct Profile
{
  double integral=0, dn=0, u_step=0, w_step=0;
  std::array<int,3> counts{};
  std::vector<double> centre;
};

Profile measure_profile(double dx,double c)
{
  auto w=make_wind(profile_grid(dx,285),test_fixture::rectangle(90,85,20,30,20),c);
  constexpr float background_w=1.f;
  std::fill(w->w0.begin(),w->w0.end(),background_w);
  const float inlet=w->u0[w->domain.face(2,2,2)];
  source_wake(*w);
  Profile p;
  const auto &d=w->domain;
  const int jc=int(100/dx);
  // Interpolate the two u-faces bracketing the physical centreline.
  auto u=[&](int i) {return .5*(w->u0[d.face(i,jc-1,2)]+w->u0[d.face(i,jc,2)])/inlet;};
  auto vertical=[&](int i) {return double(w->w0[d.face(i,jc,2)]);};
  p.dn=w->allBuildingsV.front()->Lr*std::sqrt(1.-std::pow(d.z[2]/20.,2));
  for (int j=1;j<d.ny()-2;++j) p.integral+=dx*(1.-w->u0[d.face(int(140/dx),j,2)]/inlet);
  for (int i=1;i<d.nx()-3;++i) {
    double ratio=(i*dx-110)/p.dn;
    if (ratio>=1.2 && ratio<=2.4) p.centre.push_back(u(i));
    if (ratio>=2 && ratio<=4) {
      p.u_step=std::max(p.u_step,std::abs(u(i+1)-u(i)));
      p.w_step=std::max(p.w_step,std::abs(vertical(i+1)-vertical(i)));
      int interval=ratio<2.5 ? 0 : ratio<3.5 ? 1 : 2;
      ++p.counts[interval];
      if (c==.072 && i*dx-110>3.5*p.dn+2*dx) {
        check(w->u0[d.face(i,jc,2)]==inlet,"Horizontal recovery");
        check(vertical(i)==background_w,"Vertical background recovery");
      }
    }
  }
  return p;
}

void physical_profiles()
{
  bool conserved=true, matched=true;
  for (double dx : {1.,.5}) {
    auto sharp=measure_profile(dx,0), tiny=measure_profile(dx,1e-6), blend=measure_profile(dx,.072);
    auto max_delta=[&](const Profile &p,const Profile &q){
      check(!p.centre.empty() && p.centre.size()==q.centre.size(),"Matching interior samples");
      double maximum=0;
      for (size_t i=0;i<p.centre.size();++i) maximum=std::max(maximum,std::abs(p.centre[i]-q.centre[i]));
      return maximum;
    };
    // Largest amount by which p's centreline is slower than q's.
    auto max_slower=[&](const Profile &p,const Profile &q){
      double maximum=0;
      for (size_t i=0;i<p.centre.size();++i) maximum=std::max(maximum,q.centre[i]-p.centre[i]);
      return maximum;
    };
    std::cout<<"profiles dx="<<dx<<" dn="<<blend.dn<<" integrals legacy/tiny/blend "
             <<sharp.integral<<' '<<tiny.integral<<' '<<blend.integral
             <<" centreline max abs delta blend/tiny="<<max_delta(blend,tiny)
             <<" blend/legacy="<<max_delta(blend,sharp)<<" tiny/legacy="<<max_delta(tiny,sharp)
             <<" tail max du/U="<<blend.u_step<<" max dw="<<blend.w_step<<std::endl;
    for (auto *p : {&sharp,&tiny,&blend}) {
      std::cout<<"centreline U/Uin dx="<<dx<<" c="<<(p==&sharp ? 0. : p==&tiny ? 1e-6 : .072);
      for(double speed:p->centre) std::cout<<' '<<speed;
      std::cout<<std::endl;
    }
    check(*std::min_element(blend.counts.begin(),blend.counts.end())>0,"Empty taper interval");
    check(blend.u_step<=.03 && blend.w_step<.05,"Downstream taper steps");
    conserved &= std::abs(blend.integral/tiny.integral-1)<=.03;
    // Each strip's far wake scales with its own cavity length, so the sharp deficit is dome-shaped across
    // the wake, not flat-topped: a lateral blur that conserves the integral must lower its peak (here by
    // about 0.09 Uin at both spacings), never deepen it.
    matched &= max_slower(blend,tiny)<=.01;
  }
  check(conserved,"Lateral deficit integral outside 3%");
  check(matched,"Blend deepens the centreline deficit by more than 0.01 Uin");
}

BuildingArrays rotated(BuildingArrays a,double degrees,double cx,double cy)
{
  double cs=std::cos(degrees*M_PI/180.),sn=std::sin(degrees*M_PI/180.);
  for(size_t t=0;t<a.vertices.size();t+=2) {
    double x=a.vertices[t]-cx,y=a.vertices[t+1]-cy;
    a.vertices[t]=cx+cs*x-sn*y; a.vertices[t+1]=cy+sn*x+cs*y;
  }
  return a;
}

GridConfig obstacle_grid()
{
  GridConfig g;
  g.nx=200;g.ny=100;g.nz=61;
  g.dz_layers.assign(61,2.);
  g.dz_layers[0]=g.dz_layers[1]=1.;
  return g;
}
std::unique_ptr<WINDSGeneralData> obstacle(double height,double angle)
{
  auto a=test_fixture::rectangle(100,90,20,20,60);
  test_fixture::append(a,{150,97,150,103,156,103,156,97,150,97},height);
  ModelSettings m;
  m.exposed_faces=true;
  return make_wind(obstacle_grid(),rotated(a,angle,110,100),.072,270-angle,m);
}

void check_protected(const WINDSGeneralData &w,const NativeFields &before)
{
  const auto &d=w.domain;
  int active=0;
  for (int k=0;k<d.nz();++k) for (int j=0;j<d.ny();++j) for (int i=0;i<d.nx();++i) {
    auto face=d.face(i,j,k);
    bool boundary=i<1 || j<1 || k<1 || i>=d.nx()-2 || j>=d.ny()-2 || k>=d.nz()-2;
    for(int c=0;c<3;++c) {
      bool solid=false;
      if (!boundary) {
        auto blocked=[&](int ii,int jj,int kk) {
          auto flag=before.flags[d.cell(ii,jj,kk)];
          return flag==0 || flag==2;
        };
        solid=blocked(i,j,k) || blocked(i-(c==0),j-(c==1),k-(c==2));
      }
      float old=c==0 ? before.u[face] : c==1 ? before.v[face] : before.w[face];
      float now=c==0 ? w.u0[face] : c==1 ? w.v0[face] : w.w0[face];
      if(boundary || solid) check(now==old,"Write to boundary or solid face");
      else active+=now!=old;
    }
    if(i<d.nx()-1 && j<d.ny()-1 && k<d.nz()-1) {
      auto p=d.cell(i,j,k);
      if(boundary || before.flags[p]==0 || before.flags[p]==2 || before.flags[p]==7 || before.flags[p]==8)
        check(before.flags[p]==w.icellflag[p],"Changed protected label");
    }
  }
  check(active>0,"Empty wake field");
}

void tall_block_and_low_pass_over()
{
  for(double angle : {0.,22.5}) for(double height : {48.,4.}) {
    auto w=obstacle(height,angle);
    std::fill(w->w0.begin(),w->w0.end(),.7f);
    NativeFields before(*w);
    source_wake(*w);
    check_protected(*w,before);
    const double cs=std::cos(angle*M_PI/180.), sn=std::sin(angle*M_PI/180.);
    auto deficit=[&](double rx,double ry) {
      int i=std::lround((110+cs*rx-sn*ry)/2.);
      int j=std::lround((100+sn*rx+cs*ry)/2.-.5);
      auto f=w->domain.face(i,j,2);
      return (before.u[f]-w->u0[f])/before.u[f];
    };
    double shadow=deficit(56,0),open=deficit(56,6);
    std::cout<<"obstacle angle="<<angle<<" height="<<height<<" normalized shadow="<<shadow<<" open="<<open<<std::endl;
    check(height==48 ? shadow==0 : shadow>1e-4,"Blocker shadow or low pass-over");
    check(open>1e-4,"Open strip beside blocker");
  }
}

void thread_count_invariant()
{
#ifdef _OPENMP
  omp_set_dynamic(0);
  std::unique_ptr<NativeFields> serial;
  for(int threads : {1,4,4}) {
    omp_set_num_threads(threads);
    int actual=0;
#pragma omp parallel
    {
#pragma omp single
      actual=omp_get_num_threads();
    }
    check(actual==threads,"OpenMP team size");
    auto w=obstacle(4,22.5);
    source_wake(*w);
    int labels=0;
    int kk=1;
    while(w->domain.z[kk]<45) ++kk;
    for (int j=1;j<w->domain.ny()-2;++j) for(int i=1;i<w->domain.nx()-2;++i) {
      int flag=w->icellflag[w->domain.cell(i,j,kk)];
      labels+=flag==4 || flag==5;
    }
    check(labels>0,"Obstacle reference slice has no wake labels");
    if (!serial) serial=std::make_unique<NativeFields>(*w);
    else check(serial->matches(*w),"OpenMP field differs across runs");
  }
#endif
}

void domain_edge()
{
  auto w=make_wind(profile_grid(2),test_fixture::rectangle(160,85,20,30,20),.072);
  // The incoming values serve as distinct sentinels, including vertical wind.
  std::fill(w->v0.begin(),w->v0.end(),.21f);
  std::fill(w->w0.begin(),w->w0.end(),-.85f);
  w->icellflag[w->domain.cell(92,50,2)]=7;
  w->icellflag[w->domain.cell(93,50,2)]=8;
  NativeFields before(*w);
  source_wake(*w);
  check_protected(*w,before);
}

void courtyard_and_notch()
{
  auto court=test_fixture::rectangle(70,80,40,40,20);
  const double inner[]={85,95,95,95,95,105,85,105,85,95};
  court.vertices.insert(court.vertices.end(),std::begin(inner),std::end(inner));
  court.offsets.back()=10;
  court.ring_offsets={0,5,10};
  auto w=make_wind(profile_grid(1),court,.072);
  NativeFields before(*w);
  source_wake(*w);
  check_protected(*w,before);
  for(int j=96;j<104;++j) for(int i=86;i<94;++i) {
    auto f=w->domain.face(i,j,2);
    check(w->u0[f]==before.u[f] && w->v0[f]==before.v[f] && w->w0[f]==before.w[f],
          "Wake inside fluid courtyard");
  }
  BuildingArrays notch=test_fixture::empty_buildings();
  test_fixture::append(notch,{70,80,70,120,110,120,110,100,104,100,104,80,70,80},20);
  auto straight=test_fixture::rectangle(70,80,40,40,20);
  auto step=[&](const BuildingArrays &a) {
    auto v=make_wind(profile_grid(1),a,.072);
    float incoming=v->u0[v->domain.face(2,2,2)];
    NativeFields old(*v);
    source_wake(*v);
    check_protected(*v,old);
    return lateral_peak(*v,1)/incoming;
  };
  double straight_step=step(straight),notched_step=step(notch);
  std::cout<<"normalized far lateral step straight="<<straight_step<<" notch="<<notched_step<<std::endl;
  check(notched_step<=straight_step+.02,"Notch seam exceeds straight facade allowance");
}

double interpolate_u(const WINDSGeneralData &w,double gx,double gy)
{
  const auto &d=w.domain;
  double x=gx/d.dx(),y=gy/d.dy()-.5;
  int i=int(x), j=int(y);
  double f=x-i,g=y-j;
  return (1-f)*((1-g)*w.u0[d.face(i,j,2)]+g*w.u0[d.face(i,j+1,2)])
        +f*((1-g)*w.u0[d.face(i+1,j,2)]+g*w.u0[d.face(i+1,j+1,2)]);
}

void rotated_wind_no_stripes()
{
  double reference=0;
  for(double angle : {0.,22.5,45.}) {
    auto b=rotated(test_fixture::rectangle(90,85,20,30,20),angle,100,100);
    auto w=make_wind(profile_grid(1),b,.072,270-angle);
    source_wake(*w);
    double cs=std::cos(angle*M_PI/180.),sn=std::sin(angle*M_PI/180.);
    auto transect=[&](double x,double y) {
      // Recover the along-wind component from its u face, at common
      // physical locations for the three rotations.
      return interpolate_u(*w,100+cs*x-sn*y,100+sn*x+cs*y)/cs;
    };
    double peak=0;
    for(int x=50;x<=70;++x) for(int y=-35;y<=35;++y)
      peak=std::max(peak,std::abs(transect(x,y+1)-transect(x,y)));
    std::cout<<"rotated far lateral step angle="<<angle<<" peak="<<peak<<std::endl;
    if(angle==0) reference=peak;
    else check(peak<=1.2*reference,"Rotated far-wake stripes");
  }
}

void tall_cavity_w_continuous()
{
  auto g=obstacle_grid();
  g.cell_size=1; g.nx=230;g.ny=110;g.max_cells=3000000;
  ModelSettings m;
  m.high_rise_flag=1;
  auto w=make_wind(g,test_fixture::rectangle(45,45,15,15,60),.072,270,m);
  source_wake(*w);
  auto *b=static_cast<PolyBuilding*>(w->allBuildingsV.front());
  PolyBuilding::WakePreamble pre;
  b->prepareWake(w.get(),pre);
  check(pre.tall_flag && pre.z_s>0,"Tall saddle fixture");
  int k=1;
  while(w->domain.z[k]<pre.z_s+4) ++k;
  const double z=w->domain.z[k], zz=(z-pre.z_s)/(pre.wake_height-pre.z_s);
  double dn=std::sqrt(1.-zz*zz)*b->Lr;
  const int j=52;
  const float uin=w->u0[w->domain.face(10,j,k)];
  double up=0,down=0,external=0;
  for(int i=61;i<g.nx-3;++i) {
    double ratio=(i+.5-60)/dn;
    auto f=w->domain.face(i,j,k);
    if(ratio>=.15 && ratio<.45) up=std::max(up,double(w->w0[f]));
    if(ratio>=.55 && ratio<.8) down=std::min(down,double(w->w0[f]));
    if(ratio>=.8 && ratio<=1.3) external=std::max(external,double(std::abs(w->w0[f+1]-w->w0[f]))/uin);
  }
  std::cout<<"tall cavity dn="<<dn<<" z="<<z<<" up="<<up<<" down="<<down<<" max external dw/U="<<external<<std::endl;
  check(up>0 && down<0 && external<=.1,"Tall vertical branch or external transition");

  // At 3 m from the centreline the below-saddle vertical and horizontal
  // cavity lengths differ appreciably. Use a weak spread to independently
  // resolve which formula drives the vertical velocity.
  auto lower=make_wind(g,test_fixture::rectangle(45,45,15,15,60),1e-6,270,m);
  source_wake(*lower);
  int kl=2;
  while(lower->domain.z[kl]<20.) ++kl;
  double zl=lower->domain.z[kl];
  double zr=(zl-pre.z_s)/pre.z_s;
  double longitudinal=std::sqrt(1.-zr*zr)*(b->Lr-pre.x_sep);
  auto expected=[&](bool vertical) {
    double sum=0;
    // Physical face (72.5,55.5), halfway between four lattice nodes.
    for(double xu : {12.25,12.75}) for(double y : {2.75,3.25}) {
      double lateral=std::sqrt(1.-(y/7.5)*(y/7.5));
      double dn=vertical ? lateral*std::abs(longitudinal)+pre.x_sep
                         : lateral*(longitudinal+pre.x_sep);
      double speed=std::pow(1.-xu/(lower->cavity_factor*dn),2)*std::sqrt(1.-y/7.5);
      sum+=.25*2.*(pre.z_s-zl)/pre.wake_height*b->u0_h*speed;
    }
    return sum;
  };
  const double actual=lower->w0[lower->domain.face(72,55,kl)];
  const double target=expected(true),horizontal=expected(false);
  std::cout<<"below-saddle reference w="<<target<<" actual="<<actual
           <<" horizontal-dn alternative="<<horizontal<<std::endl;
  check(std::abs(actual-target)<2e-5 && std::abs(target-horizontal)>.01,
        "Below-saddle vertical shape");
}
}
