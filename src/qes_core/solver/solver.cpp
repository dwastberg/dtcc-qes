// SPDX-License-Identifier: GPL-3.0-only
// QES-derived workspace and phase driver; GPL-3.0-only.
#include "solver.h"
#include "mass_diagnostics.h"
#include "winds/WINDSGeneralData.h"
#include "util/QESException.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace dtcc_qes::solver {
PoissonOperator::PoissonOperator(const WINDSGeneralData &wind, OperatorStorage storage)
  : domain(wind.domain) { build(wind,nullptr,storage); }
PoissonOperator::PoissonOperator(WINDSGeneralData &wind, CoefficientOwnership, OperatorStorage storage)
  : domain(wind.domain) { build(wind,&wind,storage); }
void PoissonOperator::build(const WINDSGeneralData &wind, WINDSGeneralData *take, OperatorStorage storage) {
  if (storage != OperatorStorage::Automatic && storage != OperatorStorage::Explicit)
    throw qes::InputError("Invalid operator storage preference");
  const std::array<const std::vector<float> *,6> arrays{&wind.e,&wind.f,&wind.g,&wind.h,&wind.m,&wind.n};
  const auto count = std::size_t(domain.numCellCentered());
  const int cx = domain.nx() - 1;
  const int cy = domain.ny() - 1;
  const int cz = domain.nz() - 1;
  const std::size_t plane = std::size_t(cx) * cy;

  const auto build_tables = [&]() {
    tables_.resize(std::size_t(cz) * 64);
    for (int k = 0; k < cz; ++k) {
      // Wall only scales solved layers; preserve the unscaled shell exactly.
      std::array<float,6> constants{1,1,1,1,1,1};
      if (k >= 1 && k < cz - 1) {
        constants = {1.0f/(domain.dx()*domain.dx()),1.0f/(domain.dx()*domain.dx()),
                     1.0f/(domain.dy()*domain.dy()),1.0f/(domain.dy()*domain.dy()),
                     1.0f/(domain.dz_array[k]*0.5f*(domain.dz_array[k]+domain.dz_array[k+1])),
                     1.0f/(domain.dz_array[k]*0.5f*(domain.dz_array[k]+domain.dz_array[k-1]))};
      }
      for (float v : constants)
        if (!std::isfinite(v))
          throw qes::InputError("Solver coefficients must have the expected length and finite values");
      for (unsigned mask = 0; mask < 64; ++mask)
        tables_[std::size_t(k)*64+mask] = {mask&1 ? constants[0] : 0.0f,mask&2 ? constants[1] : 0.0f,
          mask&4 ? constants[2] : 0.0f,mask&8 ? constants[3] : 0.0f,
          mask&16 ? constants[4] : 0.0f,mask&32 ? constants[5] : 0.0f};
    }
  };

  const bool all_empty = std::all_of(arrays.begin(), arrays.end(),
                                     [](const std::vector<float> *a) { return a->empty(); });
  if (all_empty) {
    if (wind.icellflag.size() != count)
      throw qes::InputError("Solver cell flags must have the expected length");
    build_tables();
    masks_.resize(count);
    rb_masks_.resize(count);
    const int *flags = wind.icellflag.data();
    std::uint8_t *masks_ptr = masks_.data();
    std::uint8_t *rb_ptr = rb_masks_.data();
#pragma omp parallel for collapse(2) schedule(static)
    for (int k = 0; k < cz; ++k) {
      for (int j = 0; j < cy; ++j) {
        const std::size_t row = (std::size_t(k) * cy + j) * cx;
        std::uint8_t *dst_mask = masks_ptr + row;
        std::uint8_t *dst_red = rb_ptr + half_row_off(k, j, 0, cx, cy, cz);
        std::uint8_t *dst_blk = rb_ptr + half_row_off(k, j, 1, cx, cy, cz);
        const int p0 = (j + k) & 1;
        if (k == 0 || k == cz - 1) {
          for (int i = 0; i < cx; ++i) {
            dst_mask[i] = 63u;
            if (((i + p0) & 1) == 0) dst_red[i >> 1] = 63u;
            else dst_blk[i >> 1] = 63u;
          }
          continue;
        }
        const auto solid_f = [](int fl) { return fl == 0 || fl == 2; };
        for (int i = 0; i < cx; ++i) {
          const std::size_t c = row + std::size_t(i);
          std::uint8_t mask = 63u;
          if (!solid_f(flags[c])) {
            if (solid_f(flags[c + 1])) mask &= ~1u;
            if (i > 0 && solid_f(flags[c - 1])) mask &= ~2u;
            if (solid_f(flags[c + cx])) mask &= ~4u;
            if (j > 0 && solid_f(flags[c - cx])) mask &= ~8u;
            if (solid_f(flags[c + plane])) mask &= ~16u;
            if (solid_f(flags[c - plane])) mask &= ~32u;
          }
          dst_mask[i] = mask;
          if (((i + p0) & 1) == 0) dst_red[i >> 1] = mask;
          else dst_blk[i >> 1] = mask;
        }
      }
    }
    if (storage == OperatorStorage::Explicit) {
      compact_ = false;
      for (unsigned axis = 0; axis < 6; ++axis) explicit_[axis].resize(count);
      const Stencil *tbl = tables_.data();
#pragma omp parallel for collapse(2) schedule(static)
      for (int k = 0; k < cz; ++k) {
        for (int j = 0; j < cy; ++j) {
          const std::size_t row = (std::size_t(k) * cy + j) * cx;
          const Stencil *kt = tbl + std::size_t(k) * 64;
          for (int i = 0; i < cx; ++i) {
            const std::size_t c = row + std::size_t(i);
            const Stencil &s = kt[masks_ptr[c]];
            explicit_[0][c] = s.e; explicit_[1][c] = s.f;
            explicit_[2][c] = s.g; explicit_[3][c] = s.h;
            explicit_[4][c] = s.m; explicit_[5][c] = s.n;
          }
        }
      }
      std::vector<std::uint8_t>().swap(masks_);
      std::vector<std::uint8_t>().swap(rb_masks_);
      std::vector<Stencil>().swap(tables_);
    } else {
      compact_ = true;
    }
    resources_.set_bytes(storage_bytes());
    return;
  }

  for (const auto *a : arrays)
    if (a->size() != count)
      throw qes::InputError("Solver coefficients must have the expected length and finite values");
  int nonfinite = 0;
  const float *ep = arrays[0]->data(), *fp = arrays[1]->data();
  const float *gp = arrays[2]->data(), *hp = arrays[3]->data();
  const float *mp = arrays[4]->data(), *np = arrays[5]->data();
#pragma omp parallel for schedule(static) reduction(| : nonfinite)
  for (std::size_t c = 0; c < count; ++c) {
    nonfinite |= (!std::isfinite(ep[c]) || !std::isfinite(fp[c]) || !std::isfinite(gp[c])
                  || !std::isfinite(hp[c]) || !std::isfinite(mp[c]) || !std::isfinite(np[c])) ? 1 : 0;
  }
  if (nonfinite)
    throw qes::InputError("Solver coefficients must have the expected length and finite values");

  const auto same = [](float a, float b) { return std::memcmp(&a, &b, sizeof(float)) == 0; };
  if (storage == OperatorStorage::Automatic) {
    masks_.resize(count);
    rb_masks_.resize(count);
    build_tables();
    int not_compact = 0;
    std::uint8_t *masks_ptr = masks_.data();
    std::uint8_t *rb_ptr = rb_masks_.data();
    const Stencil *tbl = tables_.data();
#pragma omp parallel for collapse(2) schedule(static) reduction(| : not_compact)
    for (int k = 0; k < cz; ++k) {
      for (int j = 0; j < cy; ++j) {
        const Stencil &full = tbl[std::size_t(k) * 64 + 63];
        const float cval[6] = {full.e, full.f, full.g, full.h, full.m, full.n};
        const std::size_t row = (std::size_t(k) * cy + j) * cx;
        std::uint8_t *dst_mask = masks_ptr + row;
        std::uint8_t *dst_red = rb_ptr + half_row_off(k, j, 0, cx, cy, cz);
        std::uint8_t *dst_blk = rb_ptr + half_row_off(k, j, 1, cx, cy, cz);
        const int p0 = (j + k) & 1;
        int row_not_compact = 0;
        for (int i = 0; i < cx; ++i) {
          const std::size_t c = row + std::size_t(i);
          const float vals[6] = {ep[c], fp[c], gp[c], hp[c], mp[c], np[c]};
          unsigned mask = 0;
          for (unsigned axis = 0; axis < 6; ++axis) {
            if (same(vals[axis], cval[axis])) mask |= 1u << axis;
            else if (!same(vals[axis], 0.0f)) row_not_compact = 1;
          }
          const auto m8 = std::uint8_t(mask);
          dst_mask[i] = m8;
          if (((i + p0) & 1) == 0) dst_red[i >> 1] = m8;
          else dst_blk[i >> 1] = m8;
        }
        not_compact |= row_not_compact;
      }
    }
    compact_ = (not_compact == 0);
  }
  if (!compact_) {
    std::vector<std::uint8_t>().swap(masks_); std::vector<std::uint8_t>().swap(rb_masks_); std::vector<Stencil>().swap(tables_);
    if (take) {
      std::array<std::vector<float> *,6> owned{&take->e,&take->f,&take->g,&take->h,&take->m,&take->n};
      for (unsigned axis = 0; axis < 6; ++axis) explicit_[axis].swap(*owned[axis]);
    } else for (unsigned axis = 0; axis < 6; ++axis) explicit_[axis] = *arrays[axis];
  }
  if (take) for (auto *a : {&take->e,&take->f,&take->g,&take->h,&take->m,&take->n}) std::vector<float>().swap(*a);
  resources_.set_bytes(storage_bytes());
}
std::size_t PoissonOperator::storage_bytes() const {
  std::size_t bytes = (masks_.capacity()+rb_masks_.capacity())*sizeof(std::uint8_t)+tables_.capacity()*sizeof(Stencil);
  for (const auto &a : explicit_) bytes += a.capacity()*sizeof(float);
  return bytes;
}
float PoissonOperator::coefficient(int axis,std::size_t c) const {
  const auto a = stencil(c,int(c/std::size_t(domain.numHorizontalCellCentered())));
  switch (axis) { case 0: return a.e; case 1: return a.f; case 2: return a.g;
                  case 3: return a.h; case 4: return a.m; case 5: return a.n; }
  throw qes::InputError("Invalid coefficient axis");
}
ConditionInputs::ConditionInputs(const WINDSGeneralData &wind)
  : domain(wind.domain),u0(wind.u0),v0(wind.v0),w0(wind.w0),icellflag(wind.icellflag) {}
FaceDestination::FaceDestination(WINDSGeneralData &wind) : u(wind.u),v(wind.v),w(wind.w) {}

template<class Real> SolverState<Real>::SolverState(const PoissonOperator &op,
    double tolerance, SweepOrder order, float relaxation)
  : operator_(op),domain(op.domain),tolerance_(std::is_same_v<Real,float> ? double(float(tolerance)) : tolerance),
    order_(order),omega(Real(relaxation)) {
  if (!std::isfinite(tolerance_) || tolerance_ < std::numeric_limits<Real>::epsilon())
    throw qes::InputError("Solver tolerance must be finite and at least the arithmetic epsilon");
  if (order != SweepOrder::Lexicographic && order != SweepOrder::RedBlack)
    throw qes::InputError("Invalid CPU sweep order");
  if (!std::isfinite(relaxation) || relaxation <= 0 || relaxation >= 2)
    throw qes::InputError("Relaxation must be finite and between zero and two");
  R.resize(domain.numCellCentered(),0);
  lambda.resize(domain.numCellCentered(),0);
  if (op.compact()) {
    factors_.reserve(op.tables().size());
    for (const auto &a : op.tables()) {
      const Real diagonal = Real(a.e)+a.f+a.g+a.h+a.m+a.n;
      // Zero diagonals are handled by the existing solve-time nonfinite gate.
      factors_.push_back(omega/diagonal);
    }
  }
  resources_.set_bytes(workspace_bytes());
}

EstimateCheck estimate_step(int iteration, double change, std::optional<double> previous,
                            std::optional<double> two_back, double floor) {
  EstimateCheck out{iteration,change,std::numeric_limits<double>::quiet_NaN(),
                    std::numeric_limits<double>::infinity(),floor};
  if (change == 0) { out.estimate = 0; if (previous && two_back) out.contraction = 0; return out; }
  if (!previous || !two_back) return out;
  // A zero earlier change makes its ratio infinite (or undefined); both clip to the limit.
  const double latest = change / *previous, earlier = *previous / *two_back;
  out.contraction = std::isnan(earlier) ? latest : std::max(latest,earlier);
  const double r = std::isfinite(out.contraction) ? std::min(out.contraction,estimate_contraction_limit)
                                                   : estimate_contraction_limit;
  out.estimate = estimate_safety_factor*change*r/(1-r);
  return out;
}

template<class Real> void SolverState<Real>::begin(ConditionInputs input, int sweeps, StopRule rule,
                                                  std::atomic<int> *completed_sweeps, EstimateOptions estimate) {
  completed_sweeps_=completed_sweeps;
  if (completed_sweeps_) completed_sweeps_->store(0,std::memory_order_relaxed);
  phase_ = Phase::Failed;
  fields_.reset();
  last_trend_.reset(); collect_residual_ = false;
  ++condition_epoch_;
  if (sweeps < 1 || (rule != StopRule::LegacyTolerance && rule != StopRule::FixedSweeps
                     && rule != StopRule::VelocityEstimate))
    throw qes::InputError("A positive total sweep limit and valid stop rule are required");
  if (rule == StopRule::VelocityEstimate && !estimate.enabled)
    throw qes::InputError("The velocity stop rule requires an enabled estimate");
  if (estimate.enabled && (!std::isfinite(estimate.reference_speed) || estimate.reference_speed <= 0
      || !std::isfinite(estimate.tolerance) || estimate.tolerance <= 0 || estimate.interval < 1))
    throw qes::InputError("The velocity estimate requires a positive reference speed and tolerance and a positive interval");
  if (input.domain.getDomainCellNum() != domain.getDomainCellNum() || input.domain.dx() != domain.dx()
      || input.domain.dy() != domain.dy() || input.domain.dz_array != domain.dz_array)
    throw qes::InputError("Solver and wind-field domains differ");
  const std::size_t face_count = std::size_t(domain.numFaceCentered());
  if (input.u0.size() != face_count || input.v0.size() != face_count || input.w0.size() != face_count)
    throw qes::InputError("Initial wind arrays must have the expected length and finite values");
  {
    int nonfinite_in = 0;
    const float *u0p = input.u0.data();
    const float *v0p = input.v0.data();
    const float *w0p = input.w0.data();
#pragma omp parallel for schedule(static) reduction(| : nonfinite_in)
    for (std::size_t idx = 0; idx < face_count; ++idx) {
      nonfinite_in |= (!std::isfinite(u0p[idx]) || !std::isfinite(v0p[idx]) || !std::isfinite(w0p[idx])) ? 1 : 0;
    }
    if (nonfinite_in)
      throw qes::InputError("Initial wind arrays must have the expected length and finite values");
  }
  const std::size_t cell_count = std::size_t(domain.numCellCentered());
  if (input.icellflag.size() != cell_count)
    throw qes::InputError("Condition cell flags have the wrong length");
  // The snapshot starts as the zero initial iterate.
  estimate_ = estimate;
  if (estimate_.enabled) {
    snapshot_.resize(cell_count);
    Real *lam_p = lambda.data();
    Real *snap_p = snapshot_.data();
#pragma omp parallel for schedule(static)
    for (std::size_t idx = 0; idx < cell_count; ++idx) {
      lam_p[idx] = Real(0);
      snap_p[idx] = Real(0);
    }
  } else {
    std::vector<Real>().swap(snapshot_);
    Real *lam_p = lambda.data();
#pragma omp parallel for schedule(static)
    for (std::size_t idx = 0; idx < cell_count; ++idx) lam_p[idx] = Real(0);
  }
  // build_rhs() overwrites every cell in k in [1, cz - 2]; only k = 0 and k = cz - 1 need zeroing.
  {
    const int cx = domain.nx() - 1, cy = domain.ny() - 1, cz = domain.nz() - 1;
    const std::size_t plane = std::size_t(cx) * cy;
    Real *r_p = R.data();
    auto zero_r_plane = [&](int k) {
      if (order_ == SweepOrder::RedBlack) {
#pragma omp parallel for schedule(static) if(cy > 32)
        for (int j = 0; j < cy; ++j) {
          const int p0 = (j + k) & 1;
          const int n_red = (cx + 1 - p0) >> 1;
          const int n_blk = (cx + p0) >> 1;
          std::fill_n(r_p + PoissonOperator::half_row_off(k, j, 0, cx, cy, cz), n_red, Real(0));
          std::fill_n(r_p + PoissonOperator::half_row_off(k, j, 1, cx, cy, cz), n_blk, Real(0));
        }
      } else {
        std::fill_n(r_p + std::size_t(k) * plane, plane, Real(0));
      }
    };
    if (cz >= 1) zero_r_plane(0);
    if (cz >= 2) zero_r_plane(cz - 1);
  }
  iterations_ = 0; last_change_ = 0; total_sweeps_ = sweeps; stop_rule_ = rule;
  history_.clear(); history_truncated_ = false;
  checks_ = passes_ = floor_passes_ = 0; recent_[0] = recent_[1] = 0;
  estimate_stop_ = Termination::None;
  stagnation_ = {}; stagnation_floor_ = false;
  minimum_spacing_ = std::min(double(domain.dx()),double(domain.dy()));
  for (int k = 1; k < domain.nz()-2; ++k) minimum_spacing_ = std::min(minimum_spacing_,double(domain.dz_array[k]));
  resources_.set_bytes(workspace_bytes());
  fields_.emplace(KernelFields{input.u0,input.v0,input.w0,input.icellflag});
  try { build_rhs(); phase_ = Phase::Active; }
  catch (...) { fields_.reset(); throw; }
}

template<class Real> void SolverState<Real>::require_iterate() const {
  if (!fields_ || (phase_ != Phase::Active && phase_ != Phase::Finalized))
    throw qes::InputError("Begin a valid condition before accessing solver state");
}
template<class Real> SolveDiagnostics SolverState<Real>::diagnostics() const {
  require_iterate();
  return {iterations_,double(last_change_),tolerance_,iterations_ > 0 && std::isfinite(last_change_)
          && last_change_ <= tolerance_};
}
template<class Real> Termination SolverState<Real>::termination() const {
  require_iterate();
  if (stop_rule_ == StopRule::LegacyTolerance && diagnostics().converged) return Termination::LegacyTolerance;
  if (estimate_stop_ != Termination::None) return estimate_stop_;
  if (iterations_ == total_sweeps_) return stop_rule_ == StopRule::FixedSweeps ? Termination::FixedBudget : Termination::IterationLimit;
  return Termination::None;
}
template<class Real> std::optional<EstimateReport> SolverState<Real>::estimate_report() const {
  if (!estimate_.enabled) return std::nullopt;
  return EstimateReport{estimate_,history_,history_truncated_,checks_,stagnation_floor_};
}
// The faces and expressions of corrected_face, applied to the block change of
// the multipliers. Max reductions are exact, so teams cannot change the result.
template<class Real> void SolverState<Real>::check_estimate() {
  const auto &d = domain;
  const double dx = d.dx(), dy = d.dy();
  double change = 0, magnitude = 0;
  const int cx = d.nx() - 1, cy = d.ny() - 1, cz = d.nz() - 1;
  const int *flags = fields_->icellflag.data();
  const Real *lam_ptr = lambda.data();
  const Real *snap_ptr = snapshot_.data();
  const bool rb = order_ == SweepOrder::RedBlack;
  const std::size_t plane = std::size_t(cx) * cy;
#pragma omp parallel for collapse(2) schedule(guided, 4) reduction(max : change, magnitude) if(rb)
  for (int k = 1; k < cz - 1; ++k) {
    for (int j = 1; j < cy; ++j) {
      const double dz_k = double(d.dz_array[k]);
      const std::size_t row = std::size_t(k) * plane + std::size_t(j) * cx;
      const int *fl_c = flags + row;
      const int *fl_s = fl_c - cx;
      const int *fl_d = fl_c - plane;
      const std::size_t r_c0 = rb ? PoissonOperator::half_row_off(k, j, 0, cx, cy, cz) : 0;
      const std::size_t r_c1 = rb ? PoissonOperator::half_row_off(k, j, 1, cx, cy, cz) : 0;
      const std::size_t r_s0 = rb ? PoissonOperator::half_row_off(k, j - 1, 0, cx, cy, cz) : 0;
      const std::size_t r_s1 = rb ? PoissonOperator::half_row_off(k, j - 1, 1, cx, cy, cz) : 0;
      const std::size_t r_d0 = rb ? PoissonOperator::half_row_off(k - 1, j, 0, cx, cy, cz) : 0;
      const std::size_t r_d1 = rb ? PoissonOperator::half_row_off(k - 1, j, 1, cx, cy, cz) : 0;
      const int p0 = (j + k) & 1;
      for (int i = 1; i < cx; ++i) {
        const int f_here = fl_c[i];
        if (f_here == 0 || f_here == 2) continue;
        const std::size_t c = row + i;
        const auto a = operator_.stencil(c, k);
        std::size_t idx_here, idx_w, idx_s, idx_d;
        if (rb) {
          const int col = (i + p0) & 1;
          const int h = i >> 1;
          idx_here = (col ? r_c1 : r_c0) + h;
          idx_w = (col ? r_c0 : r_c1) + ((i - 1) >> 1);
          idx_s = (col ? r_s0 : r_s1) + h;
          idx_d = (col ? r_d0 : r_d1) + h;
        } else {
          idx_here = c;
          idx_w = c - 1;
          idx_s = c - cx;
          idx_d = c - plane;
        }
        const double here = double(lam_ptr[idx_here]) - double(snap_ptr[idx_here]);
        magnitude = std::max(magnitude, std::abs(double(lam_ptr[idx_here])));
        const int fw = fl_c[i - 1];
        if (fw != 0 && fw != 2) {
          change = std::max(change, std::abs(.5 * double(a.f) * dx * (here - (double(lam_ptr[idx_w]) - double(snap_ptr[idx_w])))));
        }
        const int fs = fl_s[i];
        if (fs != 0 && fs != 2) {
          change = std::max(change, std::abs(.5 * double(a.h) * dy * (here - (double(lam_ptr[idx_s]) - double(snap_ptr[idx_s])))));
        }
        if (k == 1 || (fl_d[i] != 0 && fl_d[i] != 2)) {
          change = std::max(change, std::abs(.5 * double(a.n) * dz_k * (here - (double(lam_ptr[idx_d]) - double(snap_ptr[idx_d])))));
        }
      }
    }
  }
  const double scale = estimate_.reference_speed;
  const double relative = change/scale;
  const double floor = estimate_floor_factor*double(std::numeric_limits<Real>::epsilon())*magnitude/(minimum_spacing_*scale);
  if (!std::isfinite(relative) || !std::isfinite(floor))
    throw qes::RuntimeError("Non-finite velocity-change estimate");
  const auto check = estimate_step(iterations_,relative,
      checks_ >= 1 ? std::optional<double>(recent_[0]) : std::nullopt,
      checks_ >= 2 ? std::optional<double>(recent_[1]) : std::nullopt,floor);
  recent_[1] = recent_[0]; recent_[0] = relative; ++checks_;
  const bool counted = checks_ >= estimate_first_counted_check;
  passes_ = counted && check.estimate <= estimate_.tolerance ? passes_+1 : 0;
  floor_passes_ = counted && relative <= floor ? floor_passes_+1 : 0;
  const bool stagnated = stagnation_.update(relative, floor, counted);
  if (history_.size() < estimate_history_limit) history_.push_back(check);
  else history_truncated_ = true;
  if (stop_rule_ == StopRule::VelocityEstimate) {
    if (passes_ >= estimate_required_passes) estimate_stop_ = Termination::VelocityEstimate;
    else if (floor_passes_ >= estimate_required_passes) estimate_stop_ = Termination::PrecisionFloor;
    else if (stagnated) {
      estimate_stop_ = Termination::PrecisionFloor;
      stagnation_floor_ = true;
    }
  }
  const std::size_t n = lambda.size();
  const Real *src = lambda.data();
  Real *dst = snapshot_.data();
#pragma omp parallel for schedule(static) if(order_ == SweepOrder::RedBlack)
  for (std::size_t idx = 0; idx < n; ++idx) dst[idx] = src[idx];
}
template<class Real> WorkReport SolverState<Real>::advance(int sweeps, bool collect_residual_trend) {
  require_iterate();
  if (phase_ != Phase::Active || sweeps < 0)
    throw qes::InputError("Advance requires an active condition and nonnegative work");
  collect_residual_ = collect_residual_trend;
  if (!collect_residual_) last_trend_.reset();
  const int before = iterations_;
  const int work = std::min(sweeps,total_sweeps_-iterations_);
  try {
    if (order_ == SweepOrder::RedBlack) {
      int done = 0;
      const bool check_legacy = stop_rule_ == StopRule::LegacyTolerance;
      while (done < work && termination() == Termination::None) {
        int chunk = work - done;
        if (estimate_.enabled) {
          const int to_est = estimate_.interval - (iterations_ % estimate_.interval);
          chunk = std::min(chunk, to_est);
        }
        bool trend_on_last = false;
        if (collect_residual_) {
          if (check_legacy) {
            chunk = 1;
            trend_on_last = true;
          } else {
            trend_on_last = (done + chunk == work);
          }
        }
        Real batch_change = 0;
        const int executed = sweep_red_black_batch(chunk, check_legacy, trend_on_last, batch_change);
        last_change_ = batch_change;
        iterations_ += executed;
        done += executed;
        if (estimate_.enabled && iterations_ % estimate_.interval == 0) check_estimate();
        if (completed_sweeps_) completed_sweeps_->store(iterations_,std::memory_order_relaxed);
      }
    } else {
      for (int i = 0; i < work && termination() == Termination::None; ++i) {
        last_change_ = sweep_lexicographic();
        ++iterations_;
        if (estimate_.enabled && iterations_ % estimate_.interval == 0) check_estimate();
        if (completed_sweeps_) completed_sweeps_->store(iterations_,std::memory_order_relaxed);
      }
    }
  } catch (...) { phase_ = Phase::Failed; fields_.reset(); throw; }
  return {iterations_-before,diagnostics(),termination()};
}
template<class Real> bool SolverState<Real>::solid(int i,int j,int k) const {
  if (i < 0 || i >= domain.nx()-1 || j < 0 || j >= domain.ny()-1 || k < 1 || k >= domain.nz()-1) return false;
  const auto flag = fields_->icellflag[domain.cell(i,j,k)];
  return flag == 0 || flag == 2;
}
template<class Real> float SolverState<Real>::face_value(int component,int i,int j,int k) const {
  // Match the original face-owned mask, including the excluded ground ghost.
  if (k >= 1 && (solid(i,j,k) || solid(i-(component==0),j-(component==1),k-(component==2)))) return 0;
  if (k >= 1 && k < domain.nz()-2 && i >= 1 && i < domain.nx()-1 && j >= 1 && j < domain.ny()-1)
    return corrected_face(component,i,j,k);
  const auto f = domain.face(i,j,k);
  return component == 0 ? fields_->u0[f] : component == 1 ? fields_->v0[f] : fields_->w0[f];
}

// The same collocation expression is used for pure observation and full output.
template<class FaceValue> static void centers(const qes::Domain &domain, const std::vector<int> &flags,
    LayerRange layers, CenteredDestination out, FaceValue face, bool parallel = false) {
  const int nx = domain.nx()-1, ny = domain.ny()-1;
  if (layers.first < 0 || layers.last < layers.first || layers.last > domain.nz()-2)
    throw qes::InputError("Observation layers are outside the physical grid");
  const auto count = std::size_t(layers.last-layers.first)*ny*nx;
  out.velocity.resize(count*3); out.cell_flags.resize(count);
  const int nlayers = layers.last - layers.first;
#pragma omp parallel for collapse(2) schedule(static) if(parallel && nlayers > 0)
  for (int k = layers.first+1; k <= layers.last; ++k)
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
      const auto c = (std::size_t(k-1-layers.first)*ny+j)*nx+i;
      out.velocity[3*c] = 0.5f * (face(0,i+1,j,k) + face(0,i,j,k));
      out.velocity[3*c+1] = 0.5f * (face(1,i,j+1,k) + face(1,i,j,k));
      out.velocity[3*c+2] = 0.5f * (face(2,i,j,k+1) + face(2,i,j,k));
      out.cell_flags[c] = flags[domain.cell(i,j,k)];
    }
}
template<class Real> Observation SolverState<Real>::observe(LayerRange layers) const {
  require_iterate();
  Observation result{layers,domain.nx()-1,domain.ny()-1,{}, {}};
  observe(layers,{result.velocity,result.cell_flags});
  return result;
}
template<class Real> void SolverState<Real>::observe(LayerRange layers, CenteredDestination out) const {
  require_iterate();
  if (&out.velocity == &fields_->u0 || &out.velocity == &fields_->v0 || &out.velocity == &fields_->w0
      || static_cast<const void *>(&out.cell_flags) == static_cast<const void *>(&fields_->icellflag))
    throw qes::InputError("Observation destinations must not alias condition inputs");
  centers(domain,fields_->icellflag,layers,out,
          [&](int c,int i,int j,int k) { return face_value(c,i,j,k); }, order_ == SweepOrder::RedBlack);
}
template<class Real> MassDiagnostics SolverState<Real>::diagnose(MassRegion region, FluxOptions flux) const {
  require_iterate();
  return mass_diagnostics(operator_,fields_->icellflag,
      [&](int c,int i,int j,int k) { return face_value(c,i,j,k); },region,flux);
}
template<class Real> void SolverState<Real>::observe_faces(FaceDestination out) const {
  require_iterate();
  const auto immutable = [&](const std::vector<float> &a) {
    return &a == &fields_->u0 || &a == &fields_->v0 || &a == &fields_->w0;
  };
  if (immutable(out.u) || immutable(out.v) || immutable(out.w)
      || &out.u == &out.v || &out.u == &out.w || &out.v == &out.w)
    throw qes::InputError("Observation face destinations must be distinct from immutable solver inputs");
  const auto count = std::size_t(domain.numFaceCentered());
  out.u.resize(count); out.v.resize(count); out.w.resize(count);
#pragma omp parallel for collapse(2) schedule(static) if(order_ == SweepOrder::RedBlack)
  for (int k = 0; k < domain.nz(); ++k)
    for (int j = 0; j < domain.ny(); ++j) for (int i = 0; i < domain.nx(); ++i) {
      const auto f = domain.face(i,j,k);
      out.u[f] = face_value(0,i,j,k); out.v[f] = face_value(1,i,j,k); out.w[f] = face_value(2,i,j,k);
    }
}

template<class Real>
template<bool Compact, bool RedBlack>
void SolverState<Real>::finalize_impl(std::optional<FaceDestination> out,
                                      std::optional<CenteredDestination> centered,
                                      MassDiagnostics *final_mass, LayerRange layers) {
  const int nx = domain.nx(), ny = domain.ny(), nz = domain.nz();
  const int cx = nx - 1, cy = ny - 1, cz = nz - 1;
  const std::size_t cplane = std::size_t(cx) * cy;
  const std::size_t fplane = std::size_t(nx) * ny;
  const bool need_faces = out.has_value();
  const bool need_center = centered.has_value();
  const bool need_mass = (final_mass != nullptr);

  if (need_center) {
    if (layers.first < 0 || layers.last < layers.first || layers.last > nz - 2)
      throw qes::InputError("Observation layers are outside the physical grid");
    const auto pcount = std::size_t(layers.last - layers.first) * cy * cx;
    centered->velocity.resize(pcount * 3);
    centered->cell_flags.resize(pcount);
  }

  float *out_u = nullptr, *out_v = nullptr, *out_w = nullptr;
  if (need_faces) {
    const auto count = std::size_t(domain.numFaceCentered());
    out->u.resize(count);
    out->v.resize(count);
    out->w.resize(count);
    out_u = out->u.data();
    out_v = out->v.data();
    out_w = out->w.data();
  }

  float *cen_vel = need_center ? centered->velocity.data() : nullptr;
  std::int32_t *cen_fl = need_center ? centered->cell_flags.data() : nullptr;

  const int *flags = fields_->icellflag.data();
  const float *u0 = fields_->u0.data();
  const float *v0 = fields_->v0.data();
  const float *w0 = fields_->w0.data();
  const Real *lam = lambda.data();
  const std::uint8_t *masks_ptr = Compact ? operator_.masks().data() : nullptr;
  const Stencil *tables_ptr = Compact ? operator_.tables().data() : nullptr;

  const float dx_f = domain.dx(), dy_f = domain.dy();
  const double dx_d = double(dx_f), dy_d = double(dy_f);
  const float half_inv_a1 = 1.0f / (2.0f * float(alpha1) * float(alpha1));
  const float half_inv_a2 = 1.0f / (2.0f * float(alpha2) * float(alpha2));

  const auto is_solid = [](int fl) -> bool { return fl == 0 || fl == 2; };
  const auto stencil_at = [&](std::size_t c, int k) -> Stencil {
    if constexpr (Compact) return tables_ptr[std::size_t(k) * 64 + masks_ptr[c]];
    else return operator_.stencil<false>(c, k);
  };

  if (need_faces) {
    // k = 0 face plane: exact copy of u0, v0, w0.
    std::copy_n(u0, fplane, out_u);
    std::copy_n(v0, fplane, out_v);
    std::copy_n(w0, fplane, out_w);
    // k = nz - 1 face plane: u, v copy u0, v0; w zeros cells above solid top-shell cells.
    if (nz >= 2) {
      const std::size_t top_base = std::size_t(nz - 1) * fplane;
      std::copy_n(u0 + top_base, fplane, out_u + top_base);
      std::copy_n(v0 + top_base, fplane, out_v + top_base);
      const int *fl_top = (cz >= 2) ? (flags + std::size_t(cz - 1) * cplane) : nullptr;
      for (int j = 0; j < ny; ++j) {
        const std::size_t frow = top_base + std::size_t(j) * nx;
        if (fl_top && j < cy) {
          const int *fl_r = fl_top + std::size_t(j) * cx;
          for (int i = 0; i < cx; ++i)
            out_w[frow + i] = is_solid(fl_r[i]) ? 0.0f : w0[frow + i];
          out_w[frow + cx] = w0[frow + cx];
        } else {
          std::copy_n(w0 + frow, nx, out_w + frow);
        }
      }
    }
  }

  int k_lo = 1, k_hi = 0;
  if (need_faces || need_mass || std::is_same_v<Real, double>) {
    k_lo = 1;
    const bool need_top_shell = need_faces || (need_center && (cz - 1) >= layers.first + 1 && (cz - 1) <= layers.last);
    k_hi = need_top_shell ? (cz - 1) : (cz - 2);
  } else if (need_center && layers.last > layers.first) {
    k_lo = layers.first + 1;
    k_hi = layers.last;
  }

  struct LayerAccum {
    double interior_max = 0, top_band_max = 0, weighted_square = 0, volume_sum = 0;
    std::size_t cells = 0, top_band_cells = 0;
    int bad_face = 0, bad_div = 0;
  };
  const int mass_nlayers = (need_mass && cz > 2) ? (cz - 2) : 0;
  std::vector<LayerAccum> mass_layers(static_cast<std::size_t>(mass_nlayers));
  int nonfinite_face = 0;

  const int n_k = std::max(0, k_hi - k_lo + 1);
#pragma omp parallel for schedule(static) reduction(| : nonfinite_face) if(RedBlack && n_k > 1)
  for (int k = k_lo; k <= k_hi; ++k) {
    const bool k_solved = (k < cz - 1);
    const bool k_next_solved = (k + 1 < cz - 1);
    const bool do_center = need_center && (k >= layers.first + 1 && k <= layers.last);
    const bool do_mass = need_mass && k_solved;
    const float dz_k = domain.dz_array[k];
    const float dz_kp1 = (k + 1 < cz) ? domain.dz_array[k + 1] : 0.0f;
    const double dz_d = double(dz_k);
    const double volume = dx_d * dy_d * dz_d;
    const double z_up_scale = k_solved ? (dz_d * 0.5 * (dz_d + double(domain.dz_array[k + 1]))) : 0.0;
    const double z_dn_scale = k_solved ? (dz_d * 0.5 * (dz_d + double(domain.dz_array[k - 1]))) : 0.0;
    const bool top_band = (k == cz - 2);
    LayerAccum *acc = do_mass ? &mass_layers[static_cast<std::size_t>(k - 1)] : nullptr;

    std::vector<float> row_v(static_cast<std::size_t>(cx));
    const std::size_t c_plane_off = std::size_t(k) * cplane;
    const std::size_t f_plane_off = std::size_t(k) * fplane;
    const int *fl_j0 = flags + c_plane_off;
    for (int i = 0; i < cx; ++i) {
      const float v_south = is_solid(fl_j0[i]) ? 0.0f : v0[f_plane_off + i];
      row_v[static_cast<std::size_t>(i)] = v_south;
      if (need_faces) out_v[f_plane_off + i] = v_south;
    }
    if (need_faces) out_v[f_plane_off + cx] = v0[f_plane_off + cx];

    int local_nf = 0;
    for (int j = 0; j < cy; ++j) {
      const std::size_t crow = c_plane_off + std::size_t(j) * cx;
      const std::size_t frow = f_plane_off + std::size_t(j) * nx;
      const int *fl_c = flags + crow;
      const int *fl_n = (j + 1 < cy) ? (fl_c + cx) : nullptr;
      const int *fl_d = (k > 1) ? (fl_c - cplane) : nullptr;
      const int *fl_u = (k + 1 < cz) ? (fl_c + cplane) : nullptr;

      const Real *lam_c0 = nullptr, *lam_c1 = nullptr;
      const Real *lam_n0 = nullptr, *lam_n1 = nullptr;
      const Real *lam_d0 = nullptr, *lam_d1 = nullptr;
      const Real *lam_u0 = nullptr, *lam_u1 = nullptr;
      if constexpr (RedBlack) {
        lam_c0 = lam + PoissonOperator::half_row_off(k, j, 0, cx, cy, cz);
        lam_c1 = lam + PoissonOperator::half_row_off(k, j, 1, cx, cy, cz);
        if (j + 1 < cy) {
          lam_n0 = lam + PoissonOperator::half_row_off(k, j + 1, 0, cx, cy, cz);
          lam_n1 = lam + PoissonOperator::half_row_off(k, j + 1, 1, cx, cy, cz);
        }
        lam_d0 = lam + PoissonOperator::half_row_off(k - 1, j, 0, cx, cy, cz);
        lam_d1 = lam + PoissonOperator::half_row_off(k - 1, j, 1, cx, cy, cz);
        if (k + 1 < cz) {
          lam_u0 = lam + PoissonOperator::half_row_off(k + 1, j, 0, cx, cy, cz);
          lam_u1 = lam + PoissonOperator::half_row_off(k + 1, j, 1, cx, cy, cz);
        }
      }
      const int p0 = (j + k) & 1;

      float uw = is_solid(fl_c[0]) ? 0.0f : u0[frow];
      if (need_faces) out_u[frow] = uw;

      const std::size_t out_row_base = do_center
          ? (std::size_t(k - 1 - layers.first) * cy + std::size_t(j)) * cx
          : 0;

      for (int i = 0; i < cx; ++i) {
        const std::size_t c = crow + std::size_t(i);
        const std::size_t f = frow + std::size_t(i);
        const int fl_here = fl_c[i];
        const bool solid_here = is_solid(fl_here);

        Real lc = Real(0), le = Real(0), ln = Real(0), ld = Real(0), lu = Real(0);
        if (k_solved || k_next_solved) {
          if constexpr (RedBlack) {
            const int col = (i + p0) & 1;
            const int h = i >> 1;
            lc = (col ? lam_c1 : lam_c0)[h];
            if (i + 1 < cx) le = (col ? lam_c0 : lam_c1)[(i + 1) >> 1];
            if (j + 1 < cy) ln = (col ? lam_n0 : lam_n1)[h];
            ld = (col ? lam_d0 : lam_d1)[h];
            if (k + 1 < cz) lu = (col ? lam_u0 : lam_u1)[h];
          } else {
            lc = lam[c];
            if (i + 1 < cx) le = lam[c + 1];
            if (j + 1 < cy) ln = lam[c + cx];
            ld = lam[c - cplane];
            if (k + 1 < cz) lu = lam[c + cplane];
          }
        }

        // East face u(i + 1, j, k)
        float ue;
        if (solid_here || (i + 1 < cx && is_solid(fl_c[i + 1]))) {
          ue = 0.0f;
        } else if (k_solved && j >= 1 && i + 1 < cx) {
          const float af = stencil_at(c + 1, k).f;
          if constexpr (std::is_same_v<Real, double>)
            ue = float(double(u0[f + 1]) + 0.5 * double(af) * dx_d * (le - lc));
          else
            ue = u0[f + 1] + half_inv_a1 * af * dx_f * (le - lc);
        } else {
          ue = u0[f + 1];
        }

        // North face v(i, j + 1, k)
        const float vs = row_v[static_cast<std::size_t>(i)];
        float vn;
        if (solid_here || (fl_n && is_solid(fl_n[i]))) {
          vn = 0.0f;
        } else if (k_solved && i >= 1 && j + 1 < cy) {
          const float ah = stencil_at(c + cx, k).h;
          if constexpr (std::is_same_v<Real, double>)
            vn = float(double(v0[f + nx]) + 0.5 * double(ah) * dy_d * (ln - lc));
          else
            vn = v0[f + nx] + half_inv_a1 * ah * dy_f * (ln - lc);
        } else {
          vn = v0[f + nx];
        }
        row_v[static_cast<std::size_t>(i)] = vn;

        // Bottom face w(i, j, k)
        float wb;
        if (solid_here || (fl_d && is_solid(fl_d[i]))) {
          wb = 0.0f;
        } else if (k_solved && i >= 1 && j >= 1) {
          const float an = stencil_at(c, k).n;
          if constexpr (std::is_same_v<Real, double>)
            wb = float(double(w0[f]) + 0.5 * double(an) * dz_d * (lc - ld));
          else
            wb = w0[f] + half_inv_a2 * an * dz_k * (lc - ld);
        } else {
          wb = w0[f];
        }

        // Top face w(i, j, k + 1) — only needed when centered or mass diagnostics are active.
        float wt = 0.0f;
        if (do_center || (do_mass && j >= 1 && j < cy - 1 && i >= 1 && i < cx - 1 && !solid_here)) {
          if (solid_here || (fl_u && is_solid(fl_u[i]))) {
            wt = 0.0f;
          } else if (k_next_solved && i >= 1 && j >= 1) {
            const float an_u = stencil_at(c + cplane, k + 1).n;
            if constexpr (std::is_same_v<Real, double>)
              wt = float(double(w0[f + fplane]) + 0.5 * double(an_u) * double(dz_kp1) * (lu - lc));
            else
              wt = w0[f + fplane] + half_inv_a2 * an_u * dz_kp1 * (lu - lc);
          } else {
            wt = w0[f + fplane];
          }
        }

        if constexpr (std::is_same_v<Real, double>) {
          if (!std::isfinite(ue) || !std::isfinite(vn) || !std::isfinite(wb)) local_nf = 1;
        }

        if (need_faces) {
          out_u[f + 1] = ue;
          out_v[f + nx] = vn;
          out_w[f] = wb;
        }

        if (do_center) {
          const std::size_t out_c = out_row_base + std::size_t(i);
          cen_vel[3 * out_c]     = 0.5f * (ue + uw);
          cen_vel[3 * out_c + 1] = 0.5f * (vn + vs);
          cen_vel[3 * out_c + 2] = 0.5f * (wt + wb);
          cen_fl[out_c] = fl_here;
        }

        if (do_mass && j >= 1 && j < cy - 1 && i >= 1 && i < cx - 1 && !solid_here) {
          const double due = ue, duw = uw, dvn = vn, dvs = vs, dwt = wt, dwb = wb;
          if (!std::isfinite(due) || !std::isfinite(duw) || !std::isfinite(dvn)
              || !std::isfinite(dvs) || !std::isfinite(dwt) || !std::isfinite(dwb)) {
            acc->bad_face = 1;
          } else {
            const Stencil a = stencil_at(c, k);
            const double east = a.e * dx_d * dx_d, west = a.f * dx_d * dx_d;
            const double north = a.g * dy_d * dy_d, south = a.h * dy_d * dy_d;
            const double above = a.m * z_up_scale;
            const double below = a.n * z_dn_scale;
            const double net = (east * due - west * duw) * dy_d * dz_d
                             + (north * dvn - south * dvs) * dx_d * dz_d
                             + (above * dwt - below * dwb) * dx_d * dy_d;
            const double divergence = net / volume;
            if (!std::isfinite(divergence)) {
              acc->bad_div = 1;
            } else if (top_band) {
              acc->top_band_max = std::max(acc->top_band_max, std::abs(divergence));
              ++acc->top_band_cells;
            } else {
              acc->interior_max = std::max(acc->interior_max, std::abs(divergence));
              acc->weighted_square += volume * divergence * divergence;
              acc->volume_sum += volume;
              ++acc->cells;
            }
          }
        }

        uw = ue;
      }

      if (need_faces) {
        out_v[frow + nx + cx] = v0[frow + nx + cx];
        out_w[frow + cx] = w0[frow + cx];
      }
    }

    if (need_faces) {
      const std::size_t f_last_row = f_plane_off + std::size_t(cy) * nx;
      std::copy_n(u0 + f_last_row, nx, out_u + f_last_row);
      std::copy_n(w0 + f_last_row, nx, out_w + f_last_row);
    }

    nonfinite_face |= local_nf;
  }

  if constexpr (std::is_same_v<Real, double>) {
    if (nonfinite_face)
      throw qes::RuntimeError("Non-finite corrected velocity during solve");
  }

  if (need_mass) {
    MassDiagnostics stats;
    double weighted_square = 0.0, volume_sum = 0.0;
    for (int li = 0; li < mass_nlayers; ++li) {
      const auto &acc = mass_layers[static_cast<std::size_t>(li)];
      if (acc.bad_face) throw std::runtime_error("Non-finite face velocity in divergence diagnostic");
      if (acc.bad_div) throw std::runtime_error("Non-finite conservative divergence");
      stats.interior_max = std::max(stats.interior_max, acc.interior_max);
      stats.top_band_max = std::max(stats.top_band_max, acc.top_band_max);
      weighted_square += acc.weighted_square;
      volume_sum += acc.volume_sum;
      stats.cells += acc.cells;
      stats.top_band_cells += acc.top_band_cells;
    }
    if (stats.cells) stats.interior_rms = std::sqrt(weighted_square / volume_sum);
    *final_mass = stats;
  }
}

template<class Real> void SolverState<Real>::finalize(std::optional<FaceDestination> out,
                                                     std::optional<CenteredDestination> centered,
                                                     MassDiagnostics *final_mass, LayerRange centered_layers) {
  require_iterate();
  if (!iterations_) throw qes::InputError("Finalize requires at least one complete sweep");
  const auto immutable = [&](const std::vector<float> &a) {
    return &a == &fields_->u0 || &a == &fields_->v0 || &a == &fields_->w0;
  };
  if (out) {
    if (immutable(out->u) || immutable(out->v) || immutable(out->w))
      throw qes::InputError("Finalization destinations must not alias immutable solver inputs");
    if (&out->u == &out->v || &out->u == &out->w || &out->v == &out->w)
      throw qes::InputError("Finalization face destinations must not alias each other");
  }
  if (centered) {
    if (immutable(centered->velocity)
        || (out && (&centered->velocity == &out->u || &centered->velocity == &out->v || &centered->velocity == &out->w))
        || static_cast<const void *>(&centered->cell_flags) == static_cast<const void *>(&fields_->icellflag))
      throw qes::InputError("Finalization destinations must not alias immutable solver inputs");
  }
  try {
    const LayerRange layers = centered_layers.last < 0 ? LayerRange{0, domain.nz() - 2} : centered_layers;
    const bool compact = operator_.compact();
    const bool rb = order_ == SweepOrder::RedBlack;
    if (compact) {
      if (rb) finalize_impl<true, true>(out, centered, final_mass, layers);
      else    finalize_impl<true, false>(out, centered, final_mass, layers);
    } else {
      if (rb) finalize_impl<false, true>(out, centered, final_mass, layers);
      else    finalize_impl<false, false>(out, centered, final_mass, layers);
    }
    phase_ = Phase::Finalized;
  } catch (...) { phase_ = Phase::Failed; fields_.reset(); throw; }
}
template<class Real> std::size_t SolverState<Real>::workspace_bytes() const {
  return (R.capacity()+lambda.capacity()+factors_.capacity()+snapshot_.capacity())*sizeof(Real);
}
template<class Real> StudyState<Real> SolverState<Real>::copy_state_for_study() const {
  require_iterate();
  if (order_ != SweepOrder::RedBlack) return {lambda,R};
  StudyState<Real> out;
  out.multipliers.resize(lambda.size());
  out.rhs.resize(R.size());
  const int cx = domain.nx() - 1;
  const int cy = domain.ny() - 1;
  const int cz = domain.nz() - 1;
  for (int k = 0; k < cz; ++k) {
    for (int j = 0; j < cy; ++j) {
      const std::size_t row = (std::size_t(k) * cy + j) * cx;
      const std::size_t r0 = PoissonOperator::half_row_off(k, j, 0, cx, cy, cz);
      const std::size_t r1 = PoissonOperator::half_row_off(k, j, 1, cx, cy, cz);
      const Real *lam_red = lambda.data() + r0;
      const Real *lam_blk = lambda.data() + r1;
      const Real *r_red = R.data() + r0;
      const Real *r_blk = R.data() + r1;
      const int p0 = (j + k) & 1;
      for (int i = 0; i < cx; ++i) {
        if (((i + p0) & 1) == 0) {
          out.multipliers[row + i] = lam_red[i >> 1];
          out.rhs[row + i] = r_red[i >> 1];
        } else {
          out.multipliers[row + i] = lam_blk[i >> 1];
          out.rhs[row + i] = r_blk[i >> 1];
        }
      }
    }
  }
  return out;
}

template<class Real> double SolverState<Real>::row_residual(int i, int j, int k) const {
  const auto c = domain.cell(i,j,k);
  const auto a = operator_.stencil(c,k);
  const auto idx = cell_index(i,j,k);
  const double values[] = {double(lambda[idx]),double(R[idx]),
    double(lambda[cell_index(i+1,j,k)]),double(lambda[cell_index(i-1,j,k)]),
    double(lambda[cell_index(i,j+1,k)]),double(lambda[cell_index(i,j-1,k)]),
    double(lambda[cell_index(i,j,k+1)]),double(lambda[cell_index(i,j,k-1)])};
  for (double value : values) if (!std::isfinite(value))
    throw qes::RuntimeError("Non-finite completed-iterate residual operand");
  const double neighbours = double(a.e)*values[2]+double(a.f)*values[3]
    +double(a.g)*values[4]+double(a.h)*values[5]+double(a.m)*values[6]+double(a.n)*values[7];
  const double diagonal = double(a.e)+a.f+a.g+a.h+a.m+a.n;
  const double r = (neighbours-values[1])-diagonal*values[0];
  if (!std::isfinite(r)) throw qes::RuntimeError("Non-finite completed-iterate residual");
  return r;
}
template<class Real> EquationResidual SolverState<Real>::equation_residual(
    MassRegion region, ResidualNormalization floors) const {
  require_iterate();
  if (!std::isfinite(floors.maximum_floor) || floors.maximum_floor <= 0
      || !std::isfinite(floors.rms_floor) || floors.rms_floor <= 0)
    throw qes::InputError("Residual normalization floors must be finite and positive");
  const int cx = domain.nx() - 1, cy = domain.ny() - 1, cz = domain.nz() - 1;
  const int nx = cx, ny = cy, nz = domain.nz() - 2;
  if (region.i_last == -1) region.i_last = nx - 1;
  if (region.j_last == -1) region.j_last = ny - 1;
  if (region.k_last == -1) region.k_last = nz - 1;
  if (region.i_first < 1 || region.i_last > nx - 1 || region.i_last < region.i_first
      || region.j_first < 1 || region.j_last > ny - 1 || region.j_last < region.j_first
      || region.k_first < 0 || region.k_last > nz - 1 || region.k_last < region.k_first)
    throw qes::InputError("Residual region is outside the solved cells");
  EquationResidual out; out.iteration = iterations_; out.floors = floors;
  const int k_first = region.k_first + 1;
  const int k_last = region.k_last + 1;
  const int nlayers = std::max(0, k_last - k_first);
  struct LayerAccum {
    double maximum = 0, rhs_maximum = 0, square = 0, rhs_square = 0, volume = 0;
    std::size_t fluid_cells = 0, excluded_solid_cells = 0;
    int bad_operand = 0, bad_residual = 0;
  };
  std::vector<LayerAccum> layers(static_cast<std::size_t>(nlayers));
  const bool rb = order_ == SweepOrder::RedBlack;
  const bool compact = operator_.compact();
  const int *flags = fields_->icellflag.data();
  const Real *lam = lambda.data();
  const Real *rhs = R.data();
  const std::uint8_t *masks_ptr = compact ? operator_.masks().data() : nullptr;
  const Stencil *tables_ptr = compact ? operator_.tables().data() : nullptr;
  const std::size_t plane = std::size_t(cx) * cy;
  const double dx_dy = double(domain.dx()) * domain.dy();
#pragma omp parallel for schedule(static) if(nlayers > 1)
  for (int li = 0; li < nlayers; ++li) {
    const int k = k_first + li;
    auto &acc = layers[static_cast<std::size_t>(li)];
    const double volume = dx_dy * domain.dz_array[k];
    const Stencil *k_tbl = compact ? (tables_ptr + std::size_t(k) * 64) : nullptr;
    for (int j = region.j_first; j < region.j_last; ++j) {
      const std::size_t row = std::size_t(k) * plane + std::size_t(j) * cx;
      const int *fl_r = flags + row;
      const Real *lam_c0 = nullptr, *lam_c1 = nullptr;
      const Real *rhs_c0 = nullptr, *rhs_c1 = nullptr;
      const Real *lam_n0 = nullptr, *lam_n1 = nullptr;
      const Real *lam_s0 = nullptr, *lam_s1 = nullptr;
      const Real *lam_u0 = nullptr, *lam_u1 = nullptr;
      const Real *lam_d0 = nullptr, *lam_d1 = nullptr;
      if (rb) {
        const std::size_t off_c0 = PoissonOperator::half_row_off(k, j, 0, cx, cy, cz);
        const std::size_t off_c1 = PoissonOperator::half_row_off(k, j, 1, cx, cy, cz);
        lam_c0 = lam + off_c0; lam_c1 = lam + off_c1;
        rhs_c0 = rhs + off_c0; rhs_c1 = rhs + off_c1;
        lam_n0 = lam + PoissonOperator::half_row_off(k, j + 1, 0, cx, cy, cz);
        lam_n1 = lam + PoissonOperator::half_row_off(k, j + 1, 1, cx, cy, cz);
        lam_s0 = lam + PoissonOperator::half_row_off(k, j - 1, 0, cx, cy, cz);
        lam_s1 = lam + PoissonOperator::half_row_off(k, j - 1, 1, cx, cy, cz);
        lam_u0 = lam + PoissonOperator::half_row_off(k + 1, j, 0, cx, cy, cz);
        lam_u1 = lam + PoissonOperator::half_row_off(k + 1, j, 1, cx, cy, cz);
        lam_d0 = lam + PoissonOperator::half_row_off(k - 1, j, 0, cx, cy, cz);
        lam_d1 = lam + PoissonOperator::half_row_off(k - 1, j, 1, cx, cy, cz);
      }
      const int p0 = (j + k) & 1;
      for (int i = region.i_first; i < region.i_last; ++i) {
        if (fl_r[i] == 0 || fl_r[i] == 2) {
          ++acc.excluded_solid_cells;
          continue;
        }
        const std::size_t c = row + std::size_t(i);
        const Stencil a = compact ? k_tbl[masks_ptr[c]] : operator_.stencil<false>(c, k);
        double vc, b, ve, vw, vn, vs, vu, vd;
        if (rb) {
          const int col = (i + p0) & 1;
          const int h = i >> 1;
          vc = double((col ? lam_c1 : lam_c0)[h]);
          b  = double((col ? rhs_c1 : rhs_c0)[h]);
          ve = double((col ? lam_c0 : lam_c1)[(i + 1) >> 1]);
          vw = double((col ? lam_c0 : lam_c1)[(i - 1) >> 1]);
          vn = double((col ? lam_n0 : lam_n1)[h]);
          vs = double((col ? lam_s0 : lam_s1)[h]);
          vu = double((col ? lam_u0 : lam_u1)[h]);
          vd = double((col ? lam_d0 : lam_d1)[h]);
        } else {
          vc = double(lam[c]);
          b  = double(rhs[c]);
          ve = double(lam[c + 1]);
          vw = double(lam[c - 1]);
          vn = double(lam[c + cx]);
          vs = double(lam[c - cx]);
          vu = double(lam[c + plane]);
          vd = double(lam[c - plane]);
        }
        if (!std::isfinite(vc) || !std::isfinite(b) || !std::isfinite(ve) || !std::isfinite(vw)
            || !std::isfinite(vn) || !std::isfinite(vs) || !std::isfinite(vu) || !std::isfinite(vd)) {
          acc.bad_operand = 1;
          continue;
        }
        const double neighbours = double(a.e) * ve + double(a.f) * vw
          + double(a.g) * vn + double(a.h) * vs + double(a.m) * vu + double(a.n) * vd;
        const double diagonal = double(a.e) + a.f + a.g + a.h + a.m + a.n;
        const double r = (neighbours - b) - diagonal * vc;
        if (!std::isfinite(r)) {
          acc.bad_residual = 1;
          continue;
        }
        acc.maximum = std::max(acc.maximum, std::abs(r));
        acc.rhs_maximum = std::max(acc.rhs_maximum, std::abs(b));
        acc.square += volume * r * r;
        acc.rhs_square += volume * b * b;
        acc.volume += volume;
        ++acc.fluid_cells;
      }
    }
  }
  double square = 0, rhs_square = 0;
  for (int li = 0; li < nlayers; ++li) {
    const auto &acc = layers[static_cast<std::size_t>(li)];
    if (acc.bad_operand) throw qes::RuntimeError("Non-finite completed-iterate residual operand");
    if (acc.bad_residual) throw qes::RuntimeError("Non-finite completed-iterate residual");
    out.maximum = std::max(out.maximum, acc.maximum);
    out.rhs_maximum = std::max(out.rhs_maximum, acc.rhs_maximum);
    square += acc.square;
    rhs_square += acc.rhs_square;
    out.volume += acc.volume;
    out.fluid_cells += acc.fluid_cells;
    out.excluded_solid_cells += acc.excluded_solid_cells;
  }
  if (!std::isfinite(square) || !std::isfinite(rhs_square) || !std::isfinite(out.volume))
    throw qes::RuntimeError("Non-finite completed-iterate residual norm");
  if (out.fluid_cells) {
    out.volume_weighted_rms = std::sqrt(square / out.volume);
    out.rhs_volume_weighted_rms = std::sqrt(rhs_square / out.volume);
    out.relative_maximum = out.maximum / std::max(out.rhs_maximum, floors.maximum_floor);
    out.relative_volume_weighted_rms = out.volume_weighted_rms / std::max(out.rhs_volume_weighted_rms, floors.rms_floor);
    if (!std::isfinite(*out.relative_maximum) || !std::isfinite(*out.relative_volume_weighted_rms))
      throw qes::RuntimeError("Non-finite normalized completed-iterate residual");
  }
  return out;
}
template<class Real> CellDiagnostics SolverState<Real>::diagnose_cell(int i,int j,int k) const {
  require_iterate();
  // Neighbour access requires a lateral interior cell and a solved layer.
  if (i<1 || i>=domain.nx()-2 || j<1 || j>=domain.ny()-2 || k<0 || k>=domain.nz()-3)
    throw qes::InputError("Cell diagnostic requires an interior solved physical cell");
  const int sk=k+1;
  const auto c=domain.cell(i,j,sk);
  const auto idx=cell_index(i,j,sk);
  CellDiagnostics out; out.i=i; out.j=j; out.k=k; out.flag=fields_->icellflag[c];
  out.assessed=out.flag!=0 && out.flag!=2; out.top_band=sk==domain.nz()-3;
  out.multiplier=double(lambda[idx]); out.rhs=double(R[idx]); out.coefficients=operator_.stencil(c,sk);
  // Residual on excluded solid rows is retained as evidence, never assessed.
  out.equation_residual=row_residual(i,j,sk);
  const int di[]={1,-1,0,0,0,0}, dj[]={0,0,1,-1,0,0}, dk[]={0,0,0,0,1,-1};
  for (int a=0;a<6;++a) out.neighbour_multipliers[a]=double(lambda[cell_index(i+di[a],j+dj[a],sk+dk[a])]);
  out.faces={face_value(0,i+1,j,sk),face_value(0,i,j,sk),face_value(1,i,j+1,sk),
             face_value(1,i,j,sk),face_value(2,i,j,sk+1),face_value(2,i,j,sk)};
  out.initial_faces={fields_->u0[domain.face(i+1,j,sk)],fields_->u0[domain.face(i,j,sk)],
    fields_->v0[domain.face(i,j+1,sk)],fields_->v0[domain.face(i,j,sk)],
    fields_->w0[domain.face(i,j,sk+1)],fields_->w0[domain.face(i,j,sk)]};
  for (const auto &values : {out.faces,out.initial_faces}) for (double value : values)
    if (!std::isfinite(value)) throw qes::RuntimeError("Non-finite cell diagnostic face");
  return out;
}

template<class Real> void SolverState<Real>::TrendTotals::merge(const TrendTotals &b) {
  maximum = std::max(maximum,b.maximum); weighted_square += b.weighted_square;
  volume += b.volume; cells += b.cells;
}
template<class Real> void SolverState<Real>::finish_residual(const TrendTotals &out, int iteration) {
  if (!std::isfinite(out.maximum) || !std::isfinite(out.weighted_square))
    throw qes::RuntimeError("Non-finite algebraic residual trend");
  last_trend_ = ResidualTrend{iteration,out.maximum,
    out.cells ? std::sqrt(out.weighted_square/out.volume) : 0,out.cells};
}

template class SolverState<float>;
template class SolverState<double>;
}
