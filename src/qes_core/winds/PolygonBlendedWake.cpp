// SPDX-License-Identifier: GPL-3.0-only
// Experimental shear-layer blend of the code-2 Röckle / Fackrell wake.
#include "BlendedWake.h"
#include "PolyBuilding.h"
#include "WINDSGeneralData.h"
#include <algorithm>
#include <limits>
#include <cstdint>
#include <climits>

namespace {
using Model = dtcc_qes::BlendedWakeModel;
constexpr double infinity = std::numeric_limits<double>::infinity();

struct Frame
{
  double cx, cy, cs, sn;
  double x(double gx, double gy) const { return (gx-cx)*cs + (gy-cy)*sn; }
  double y(double gx, double gy) const { return -(gx-cx)*sn + (gy-cy)*cs; }
  double gx(double x, double y) const { return cx+x*cs-y*sn; }
  double gy(double x, double y) const { return cy+x*sn+y*cs; }
};

struct Ray
{
  double y, lee, length=0, canyon=1;
  int edge=-1;
  double query_end=-infinity;
};
struct CellBox
{
  int i0, i1, j0, j1;
  int index(int i, int j) const { return (j-j0)*(i1-i0+1)+i-i0; }
  int size() const { return (i1-i0+1)*(j1-j0+1); }
};

// Only pre-pass solids, their ownership and obstacle exposure affect a trace.
// Identical consecutive slices share both their mask and their expensive ray walks.
enum Occupancy { Solid=1, ExposureSolid=2, Own=4 };
struct Slice
{
  int k0, k1;
  std::vector<unsigned char> occupancy;
  std::vector<double> last_obstacle;
};

struct Receiver
{
  int i, j, component, ray;
  double x;
};

double cavityLength(const Ray &r, double lateral, double z, int k,
                    const PolyBuilding::WakePreamble &wake, bool vertical)
{
  if (r.edge < 0 || !(r.length > 0) || !(z < wake.wake_height)) return 0;
  const bool above = vertical ? k >= wake.k_s : z > wake.z_s;
  if (!wake.tall_flag || above) {
    const double saddle = wake.tall_flag ? wake.z_s : 0;
    const double zz = (z-saddle)/(wake.wake_height-saddle);
    return lateral*std::sqrt(std::max(0.,1.-zz*zz))*std::abs(r.canyon*r.length);
  }
  const double zz = (z-wake.z_s)/wake.z_s;
  const double lower = std::sqrt(std::max(0.,1.-zz*zz))*r.canyon*(r.length-wake.x_sep);
  return vertical ? lateral*std::abs(lower)+wake.x_sep : lateral*(lower+wake.x_sep);
}

WakeValues sharpValues(double xu, double dn, double sigma, double lateral_speed,
                       double canyon, double cavity_factor, double wake_factor,
                       double u, double v, double z, const PolyBuilding::WakePreamble &wake)
{
  const double b = std::min(sigma,.5*dn);
  const double t = b > 0 ? std::clamp(.5 + .5*(xu-dn)/b,0.,1.) : double(xu>dn);
  const double s = t*t*(3.-2*t);
  const double X = 1.-s, F = canyon == 1. ? s*blendedTaper(xu/dn) : 0.;
  const double profile = std::max(1.-xu/(cavity_factor*dn),0.);
  const double raw = -std::min(1.,profile*profile)*lateral_speed;
  double w = 0;
  if (wake.tall_flag && X > 0) {
    const bool downward = z >= wake.z_s && xu > .5*dn;
    double coeff = std::abs(z-wake.z_s)/wake.wake_height;
    if (!downward) coeff *= z < wake.z_s ? -2 : -1;
    w = downward ? std::min(coeff*u*raw,coeff*v*raw) : std::max(coeff*u*raw,coeff*v*raw);
  }
  double deficit = 0;
  if (F > 0) {
    const double ratio = dn/(xu+wake_factor*dn);
    deficit = F*std::min(1.,ratio*std::sqrt(ratio));
  }
  return {float(X),float(X*raw),float(F),float(deficit),float(X*w)};
}
}

void PolyBuilding::applyBlendedWake(WINDSGeneralData *wind, int building_id, const WakePreamble &wake)
{
  if (!(wake.wake_height>0 && y2>y1 && Lr>0)) return;
  const auto &domain = wind->domain;
  const int nx=domain.nx(), ny=domain.ny(), nz=domain.nz();
  const double dx=domain.dx(), dy=domain.dy(), dxy=domain.dxy(), h=Model::lattice_step*dxy;
  const double spread=wind->parameterizations.wakeBlend;
  const Frame frame{building_cent_x,building_cent_y,std::cos(double(upwind_dir)),std::sin(double(upwind_dir))};
  const bool exposed=wind->parameterizations.exposedFaces;
  int bottom=1, top=k_start, kk=1;
  while (bottom<k_start && base_height>domain.z[bottom]) ++bottom;
  while (top<nz-3 && wake.wake_height>=domain.z[top+1]) ++top;
  for (int k=k_start; k<k_end; ++k) {
    kk=k;
    if (.75*H+base_height<=domain.z[k]) break;
  }
  if (top<bottom) return;

  // Bound even a canyon fitted to an oblique face; clip to the wind-frame
  // projection of the actual domain before sizing a lattice.
  double max_len=0;
  for (double l : wake.Lr_node) if (std::isfinite(l)) max_len=std::max(max_len,std::abs(l));
  if (!(max_len>0)) return;
  double max_canyon=std::max(1.,std::ceil(max_len/dxy)*dxy/Lr);
  double reach=x2+Model::taper_to*(max_canyon*(max_len+std::abs(wake.x_sep))+std::abs(wake.x_sep));
  double domain_end=-infinity, domain_left=infinity, domain_right=-infinity;
  for (double gx : {0.,(nx-1)*dx}) for (double gy : {0.,(ny-1)*dy}) {
    domain_end=std::max(domain_end,frame.x(gx,gy)+2*h);
    domain_left=std::min(domain_left,frame.y(gx,gy)-2*h);
    domain_right=std::max(domain_right,frame.y(gx,gy)+2*h);
  }
  reach=std::min(reach,domain_end);
  if (!(reach>x1)) return;
  double margin=Model::gaussian_cutoff*spread*(reach-x1)+h;
  // Anchor source strips at y1 for every c and layer.
  const int first_strip=int(std::floor((std::max(y1-margin,domain_left)-y1)/h));
  const int end_strip=int(std::ceil((std::min(y2+margin,domain_right)-y1)/h));
  const int strips=end_strip-first_strip;
  if (strips<=0) return;
  const double left=y1+first_strip*h, right=left+strips*h;
  double gx0=x_min, gx1=x_max, gy0=y_min, gy1=y_max;
  for (double x : {double(x1),reach}) for (double y : {left,right}) {
    gx0=std::min(gx0,frame.gx(x,y)); gx1=std::max(gx1,frame.gx(x,y));
    gy0=std::min(gy0,frame.gy(x,y)); gy1=std::max(gy1,frame.gy(x,y));
  }
  const CellBox box{std::clamp(int(std::floor(gx0/dx))-2,0,nx-2),
                    std::clamp(int(std::ceil(gx1/dx))+2,0,nx-2),
                    std::clamp(int(std::floor(gy0/dy))-2,0,ny-2),
                    std::clamp(int(std::ceil(gy1/dy))+2,0,ny-2)};
  const auto bin=[&](double y){return std::clamp(int(std::floor((y-left)/h)),0,strips-1);};
  std::vector<unsigned char> inside(box.size());
  for (int j=box.j0;j<=box.j1;++j) for (int i=box.i0;i<=box.i1;++i) {
    const double gx=(i+.5)*dx, gy=(j+.5)*dy;
    inside[box.index(i,j)]=gx>=x_min && gx<=x_max && gy>=y_min && gy<=y_max && containsXY(gx,gy);
  }

  std::vector<Slice> slices;
  std::vector<int> slice_at(nz);
  const double half_x=.5*(std::abs(frame.cs)*dx+std::abs(frame.sn)*dy);
  const double half_y=.5*(std::abs(frame.sn)*dx+std::abs(frame.cs)*dy);
  std::vector<unsigned char> mask(box.size());
  for (int k=std::min(bottom-1,kk); k<=std::max(kk,top); ++k) {
    for (int j=box.j0;j<=box.j1;++j) for (int i=box.i0;i<=box.i1;++i) {
      auto pos=domain.cell(i,j,k);
      int flag=wind->icellflag[pos], initial=wind->icellflag_initial[pos];
      mask[box.index(i,j)] = (flag==0 || flag==2 ? Solid : 0) |
          (initial==0 || initial==2 || initial==7 ? ExposureSolid : 0) |
          (wind->ibuilding_flag[pos]==building_id ? Own : 0);
    }
    if (slices.empty() || mask!=slices.back().occupancy) {
      Slice slice{k,k,mask,std::vector<double>(strips,-infinity)};
      for (int j=box.j0;j<=box.j1;++j) for (int i=box.i0;i<=box.i1;++i) {
        if (!(slice.occupancy[box.index(i,j)] & (Solid|ExposureSolid))) continue;
        const double gx=(i+.5)*dx, gy=(j+.5)*dy;
        const double x=frame.x(gx,gy), y=frame.y(gx,gy);
        for (int t=bin(y-half_y); t<=bin(y+half_y); ++t)
          slice.last_obstacle[t]=std::max(slice.last_obstacle[t],x+half_x+h);
      }
      slices.push_back(std::move(slice));
    }
    slices.back().k1=k;
    slice_at[k]=int(slices.size())-1;
  }
  const auto &upper=slices[slice_at[kk]];
  const auto cellAt=[&](double x,double y) {
    int i=int(std::floor(frame.gx(x,y)/dx)), j=int(std::floor(frame.gy(x,y)/dy));
    if (i<=0 || i>=nx-2 || j<=0 || j>=ny-2 ||
        i<box.i0 || i>box.i1 || j<box.j0 || j>box.j1) return -1;
    return box.index(i,j);
  };

  // Trace both the lattice strips and the exact crosswind coordinates of the
  // three staggerings. Canonicalize -0.0 -> +0.0 and deduplicate with a flat
  // sorted vector instead of std::unordered_map<double, int>.
  auto canonicalY = [](double y) { return y == 0.0 ? 0.0 : y; };
  struct Candidate { int i, j, component; double x, y; };
  std::vector<Candidate> candidates;
  std::vector<double> ray_ys;
  ray_ys.reserve(std::size_t(strips) + std::size_t(box.size()));
  for (int t=0;t<strips;++t) {
    ray_ys.push_back(canonicalY(left+(t+.5)*h));
  }
  for (int j=std::max(box.j0+1,1);j<=std::min(box.j1,ny-3);++j)
    for (int i=std::max(box.i0+1,1);i<=std::min(box.i1,nx-3);++i)
      for (int component=0;component<3;++component) {
        double gx=(i+(component==0 ? 0. : .5))*dx, gy=(j+(component==1 ? 0. : .5))*dy;
        double x=frame.x(gx,gy), y=frame.y(gx,gy);
        if (x<=x1 || x>=reach+h || y<=left || y>=right) continue;
        const double radius=Model::gaussian_cutoff*spread*(x-x1)+2*h;
        if (y<y1-radius || y>y2+radius) continue;
        y = canonicalY(y);
        ray_ys.push_back(y);
        candidates.push_back({i,j,component,x,y});
      }
  std::sort(ray_ys.begin(), ray_ys.end());
  ray_ys.erase(std::unique(ray_ys.begin(), ray_ys.end()), ray_ys.end());

  std::vector<Ray> rays(ray_ys.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(rays.size()>2048)
#endif
  for (size_t q=0;q<ray_ys.size();++q) {
    const double y = ray_ys[q];
    Ray r{y,x1};
    if (y>y1 && y<y2) {
      for (int e=0;e<=wake.stop_id;++e) {
        if (!isFace(e) || (yi[e]>y)==(yi[e+1]>y)) continue;
        double f=(y-yi[e])/(yi[e+1]-yi[e]);
        double crossing=xi[e]+f*(xi[e+1]-xi[e]);
        if (r.edge<0 || crossing>r.lee) {
          r.lee=crossing; r.edge=e;
          r.length=wake.Lr_node[e]+f*(wake.Lr_node[e+1]-wake.Lr_node[e]);
        }
      }
      if (r.edge>=0 && std::abs(upwind_rel_dir[r.edge])>=.5*M_PI) r.length=0;
    }
    if (r.length>0) {
      bool seen_fluid=false;
      const double last=std::min(r.lee+std::ceil(r.length/dxy)*dxy,upper.last_obstacle[bin(y)]);
      for (int n=1; r.lee+n*dxy<=last; ++n) {
        int pos=cellAt(r.lee+n*dxy,y);
        if (pos<0) break;
        int m=upper.occupancy[pos];
        if (exposed && !seen_fluid && inside[pos]) continue;
        if ((exposed && (m&ExposureSolid)) || (seen_fluid && (m&Solid))) {
          if (seen_fluid) r.canyon=n*dxy/Lr;
          break;
        }
        if (!(m&Solid)) seen_fluid=true;
      }
    }
    rays[q] = r;
  }
  auto lookupRay = [&](double y) {
    return int(std::lower_bound(ray_ys.begin(), ray_ys.end(), y) - ray_ys.begin());
  };
  std::vector<int> strip_ray(strips);
  for (int t=0;t<strips;++t) {
    strip_ray[t]=lookupRay(canonicalY(left+(t+.5)*h));
    rays[strip_ray[t]].query_end=reach;
  }
  std::vector<Receiver> receivers;
  receivers.reserve(candidates.size());
  for (const Candidate &c : candidates) {
    int ray=lookupRay(c.y);
    if (c.x>rays[ray].lee) {
      rays[ray].query_end=std::max(rays[ray].query_end,c.x);
      receivers.push_back({c.i,c.j,c.component,ray,c.x});
    }
  }

  // Precompute all 1D Gaussian blur kernels once per building (rows <= max_rows).
  const int max_rows = int(std::ceil((reach - x1) / h)) + 1;
  const WakeBlurKernels blur_kernels = WakeBlurKernels::build(max_rows, x1, h, spread, x1);
  std::vector<unsigned char> near_solid(box.size());

  // The sampling points on an exact ray do not depend on layer. Walk once
  // for up to 32 distinct obstacle slices, tracking the legacy state for
  // each slice as its own bit. Integer stop distances preserve wall ties.
  for (size_t group=0;group<slices.size();group+=32) {
    const size_t count=std::min(size_t(32),slices.size()-group);
    using Bits=uint32_t;
    std::vector<Bits> solid(box.size()), owned(box.size());
    std::vector<std::vector<int>> stops(count,std::vector<int>(rays.size(),INT_MAX));
    for(size_t s=0;s<count;++s) {
      const Bits bit=Bits(1)<<s;
      const auto &occ=slices[group+s].occupancy;
      for(int pos=0;pos<box.size();++pos) {
        if(occ[pos]&Solid) solid[pos]|=bit;
        if(occ[pos]&Own) owned[pos]|=bit;
      }
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(rays.size()>2048)
#endif
    for(size_t q=0;q<rays.size();++q) {
      const auto &r=rays[q];
      if (r.query_end<=r.lee) continue;
      const int t=bin(r.y);
      Bits active=0;
      double last=-infinity;
      for(size_t s=0;s<count;++s) {
        const auto &slice=slices[group+s];
        int k0=std::max(bottom,slice.k0);
        if(std::min(top,slice.k1)<k0) continue;
        if (r.edge>=0 && (!(r.length>0) ||
            !faceExposed(wind,r.edge,frame.gx(r.lee,r.y),frame.gy(r.lee,r.y),k0))) {
          stops[s][q]=0;
        } else {
          active|=Bits(1)<<s;
          last=std::max(last,slice.last_obstacle[t]);
        }
      }
      last=std::min(last,r.query_end);
      Bits seen=0;
      bool entered=false;
      for(int n=1;active && r.lee+n*h<=last;++n) {
        const double x=r.lee+n*h;
        const int pos=cellAt(x,r.y);
        if (pos<0) {
          if (!entered && r.edge<0) continue;
          for (size_t s=0;s<count;++s)
            if ((active & (Bits(1)<<s)) && x<=slices[group+s].last_obstacle[t]) stops[s][q]=n;
          break;
        }
        entered=true;
        // An exposed seed can leave its own raster cells before entering
        // fluid. Each bit follows the same transitions as one scalar ray.
        const Bits consider=exposed && inside[pos] ? active&seen : active;
        const Bits occupied=consider&solid[pos];
        const bool blocked=r.canyon<1. || (upper.occupancy[pos]&Solid);
        Bits terminated=exposed ? occupied&(~seen | (blocked ? ~Bits(0) : 0)) : 0;
        if (blocked) terminated|=occupied&seen&~owned[pos];
        seen=(seen | (consider&~occupied)) & ~(occupied&owned[pos]);
        for (Bits dead=terminated, s=0;dead;dead>>=1, ++s)
          if (dead & 1) stops[s][q]=n;
        active&=~terminated;
      }
    }
    for(size_t s=0;s<count;++s) {
      const auto &slice=slices[group+s];
      int k0=std::max(bottom,slice.k0), k1=std::min(top,slice.k1);
      if(k1<k0) continue;
      // The segment to a donor can cross a closed corner even when both
      // endpoints are fluid. Most receivers have four open side neighbours,
      // so their interpolation needs no physical corner tests.
      std::fill(near_solid.begin(), near_solid.end(), static_cast<unsigned char>(0));
      for (int j=std::max(1,box.j0+1);j<std::min(ny-2,box.j1);++j)
        for (int i=std::max(1,box.i0+1);i<std::min(nx-2,box.i1);++i) {
          const auto &occ=slice.occupancy;
          near_solid[box.index(i,j)]=(occ[box.index(i-1,j)] | occ[box.index(i+1,j)] |
              occ[box.index(i,j-1)] | occ[box.index(i,j+1)]) & Solid;
        }
      const auto &nstop=stops[s];
      auto stop=[&](size_t q) { return nstop[q]==INT_MAX ? infinity : rays[q].lee+nstop[q]*h; };
      // Each iteration owns its layer's fields and labels. All cross-layer
      // queries above and below use the immutable occupancy slices.
#ifdef _OPENMP
#pragma omp parallel if(k1>k0)
#endif
      {
        std::vector<double> dn(strips), lateral_speed(strips);
        WakeLattice grid;
        WakeBlurScratch blur_scratch;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int k=k0;k<=k1;++k) {
          const double z=domain.z[k]-base_height;
          const bool separate=wake.tall_flag && (z<=wake.z_s || k<wake.k_s);
          for (int pass=0;pass<(separate ? 2 : 1);++pass) {
            double max_dn=0, max_lee=-infinity;
            for (int t=0;t<strips;++t) {
              const int q=strip_ray[t];
              const auto &r=rays[q];
              if (r.edge<0 || stop(q)<=r.lee) {
                dn[t]=0.;
                continue;
              }
              const double yn=std::abs(r.y/(r.y>=0 ? y2 : y1));
              const double lateral=std::sqrt(std::max(0.,1.-yn*yn));
              lateral_speed[t]=std::sqrt(std::max(0.,1.-yn));
              dn[t]=cavityLength(r,lateral,z,k,wake,pass==1);
              if (dn[t]>0) { max_dn=std::max(max_dn,dn[t]); max_lee=std::max(max_lee,r.lee); }
            }
            if (!(max_dn>0)) continue;
            const double end=std::min(reach,max_lee+Model::taper_to*max_dn);
            const double pad=Model::gaussian_cutoff*spread*(end-x1)+h;
            const int t0=bin(y1-pad), t1=bin(y2+pad);
            grid.reset(x1,left+t0*h,h,int(std::ceil((end-x1)/h))+1,t1-t0+1);
            for (int n=0;n<grid.rows();++n) {
              const double x=grid.rowX(n);
              const double sigma=spread*(x-x1);
              for (int t=t0;t<=t1;++t) {
                int q=strip_ray[t];
                const auto &r=rays[q];
                int pos=cellAt(x,r.y);
                if (x<=r.lee || x>=stop(q) || pos<0 || (slice.occupancy[pos]&Solid)) {
                  grid.setEligible(n,t-t0,false);
                  continue;
                }
                const double xu=x-r.lee;
                if (dn[t]>0 && xu<=Model::taper_to*dn[t])
                  grid.values(n,t-t0)=sharpValues(xu,dn[t],sigma,lateral_speed[t],r.canyon,
                          wind->cavity_factor,wind->wake_factor,u0_h,v0_h,z,wake);
              }
            }
            grid.blurAcross(blur_kernels, blur_scratch);
            for (const Receiver &p : receivers) {
              if (separate && ((p.component==2)!=(pass==1))) continue;
              if (p.x>=stop(p.ray) || p.x>end+h) continue;
              const auto pos=box.index(p.i,p.j);
              if (slice.occupancy[pos]&Solid) continue;
              if (p.component==0 && (slice.occupancy[box.index(p.i-1,p.j)]&Solid)) continue;
              if (p.component==1 && (slice.occupancy[box.index(p.i,p.j-1)]&Solid)) continue;
              const double yr=rays[p.ray].y;
              WakeValues f;
              if (near_solid[pos]) {
                const double tx=p.i+(p.component==0 ? 0. : .5);
                const double ty=p.j+(p.component==1 ? 0. : .5);
                auto solid=[&](int i,int j) { return (slice.occupancy[box.index(i,j)]&Solid)!=0; };
                f=grid.sampleVisible(p.x,yr,[&](double x,double y) {
                  return wakeDonorVisible(tx,ty,frame.gx(x,y)/dx,frame.gy(x,y)/dy,solid);
                });
              } else {
                f=grid.sample(p.x,yr);
              }
              if (std::max(f[0],f[2])<Model::skip) continue;
              auto face=domain.face(p.i,p.j,k);
              if (p.component==0) wind->u0[face]=f.horizontal(u0_h,wind->u0[face]);
              else if (p.component==1) wind->v0[face]=f.horizontal(v0_h,wind->v0[face]);
              else {
                if (!(slices[slice_at[k-1]].occupancy[pos]&Solid)) wind->w0[face]=f.vertical(wind->w0[face]);
                auto &flag=wind->icellflag[domain.cell(p.i,p.j,k)];
                if (flag!=7 && flag!=8) {
                  if (f[0]>=Model::flag_threshold) flag=4;
                  else if (f[2]>=Model::flag_threshold) flag=5;
                }
              }
            }
          }
        }
      }
    }
  }
}
