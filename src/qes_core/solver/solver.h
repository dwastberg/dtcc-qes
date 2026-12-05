// SPDX-License-Identifier: GPL-3.0-only
// QES-derived mass-consistency solver; GPL-3.0-only. See cpu_float32.cpp
// for the original University of Utah / Minnesota Duluth contributor notices.
#pragma once

#include "qes/Domain.h"
#include <array>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <limits>
#include <vector>
#include <atomic>
#include "dtcc/api/resource_usage.h"

class WINDSGeneralData;

namespace dtcc_qes::solver {

enum class SweepOrder { Lexicographic, RedBlack };
enum class StopRule { LegacyTolerance, FixedSweeps, VelocityEstimate };
enum class Phase { Empty, Active, Finalized, Failed };
// Exact: the right-hand side is zero, so the zero multiplier field solves it (MGCG).
enum class Termination { None, LegacyTolerance, IterationLimit, FixedBudget, VelocityEstimate, PrecisionFloor, Exact };

constexpr SweepOrder default_order() { return SweepOrder::RedBlack; }

// Remaining-velocity-error estimate (docs/solver-control.md, stop rules). Every interval
// sweeps, the largest velocity change over the block is measured on the faces
// the solver corrects, relative to the reference speed. r is the larger of the
// last two block-to-block ratios, so a contraction that still rises during the
// early transient is followed; the remaining change is S*change*r/(1-r), with r
// clipped to the limit below. Disabled by default; VelocityEstimate requires it.
struct EstimateOptions {
  bool enabled = false;
  double reference_speed = 0; // velocity scale; positive and finite when enabled
  double tolerance = 1e-3;    // VelocityEstimate stops at or below this fraction of the scale
  int interval = 25;          // sweeps per block
};
struct EstimateCheck {
  int iteration = 0;
  double change = 0;      // largest face-velocity change over the block / reference speed
  double contraction = 0; // larger of the last two block ratios; NaN before the third check
  double estimate = 0;    // remaining change; +inf before the third check
  double floor = 0;       // rounding level of change for this iterate
};
inline constexpr double estimate_contraction_limit = 0.99;
inline constexpr double estimate_safety_factor = 2;
// Stop-rule study E1: factor 4 delayed floor stops at fast relaxations on
// 1 m grids; the estimate fell short only at the third and fourth checks, so passes count from the fourth.
inline constexpr double estimate_floor_factor = 6;
inline constexpr int estimate_required_passes = 2, estimate_first_counted_check = 4;
inline constexpr std::size_t estimate_history_limit = 2000;
inline constexpr int estimate_stagnation_checks = 8;
inline constexpr double estimate_stagnation_floor_factor = 2;
// Requires a sustained plateau near the arithmetic floor, not merely a dip.
struct PrecisionStagnation {
  double minimum = std::numeric_limits<double>::infinity();
  int without_improvement = 0, near_floor = 0;
  bool update(double change, double floor, bool counted) {
    if (change < minimum) { minimum = change; without_improvement = 0; }
    else without_improvement = std::min(without_improvement+1, estimate_stagnation_checks);
    near_floor = counted && change <= estimate_stagnation_floor_factor*floor
      ? std::min(near_floor+1, estimate_stagnation_checks) : 0;
    return without_improvement >= estimate_stagnation_checks && near_floor >= estimate_stagnation_checks;
  }
};
struct EstimateReport {
  EstimateOptions options;
  std::vector<EstimateCheck> history; // the first estimate_history_limit checks
  bool history_truncated = false;
  int checks = 0;
  bool stagnation_floor = false;
  bool residual_floor = false; // MGCG: the recursive residual reached the arithmetic floor
};
// One check from the latest relative change and the changes one and two checks earlier.
EstimateCheck estimate_step(int iteration, double change, std::optional<double> previous,
                            std::optional<double> two_back, double floor);

enum class OperatorStorage { Automatic, Explicit };
enum class CoefficientOwnership { Take };
struct Stencil { float e, f, g, h, m, n; };

// Immutable, owned coefficients. Construction from const geometry copies only
// the explicit fallback; production transfers and releases its setup arrays.
class PoissonOperator {
public:
  explicit PoissonOperator(const WINDSGeneralData &, OperatorStorage = OperatorStorage::Automatic);
  PoissonOperator(WINDSGeneralData &, CoefficientOwnership, OperatorStorage = OperatorStorage::Automatic);
  PoissonOperator(const PoissonOperator &) = delete;
  PoissonOperator &operator=(const PoissonOperator &) = delete;
  const qes::Domain domain;
  bool compact() const { return compact_; }
  std::size_t storage_bytes() const;
  std::size_t table_index(std::size_t c, int k) const { return std::size_t(k)*64 + masks_[c]; }
  const std::vector<Stencil> &tables() const { return tables_; }
  const std::vector<std::uint8_t> &masks() const { return masks_; }
  const std::vector<std::uint8_t> &rb_masks() const { return rb_masks_; }
  static inline std::size_t half_row_off(int k, int j, int col, int cx, int cy, int cz) {
    const std::size_t plane = std::size_t(cx) * cy;
    if (col == 0) {
      const std::size_t pk = std::size_t(k >> 1) * plane + ((k & 1) ? ((plane + 1) >> 1) : 0);
      const std::size_t pj = std::size_t(j >> 1) * cx + ((j & 1) ? std::size_t((cx + 1 - (k & 1)) >> 1) : 0);
      return pk + pj;
    }
    const std::size_t n_red = (plane * cz + 1) >> 1;
    const std::size_t pk = std::size_t(k >> 1) * plane + ((k & 1) ? (plane >> 1) : 0);
    const std::size_t pj = std::size_t(j >> 1) * cx + ((j & 1) ? std::size_t((cx + (k & 1)) >> 1) : 0);
    return n_red + pk + pj;
  }
  static inline std::size_t rb_index(int i, int j, int k, int cx, int cy, int cz) {
    const int color = (i + j + k) & 1;
    return half_row_off(k, j, color, cx, cy, cz) + std::size_t(i >> 1);
  }
  template<bool Compact> Stencil stencil(std::size_t c, int k) const {
    if constexpr (Compact) return tables_[table_index(c,k)];
    else return {explicit_[0][c],explicit_[1][c],explicit_[2][c],explicit_[3][c],explicit_[4][c],explicit_[5][c]};
  }
  Stencil stencil(std::size_t c, int k) const {
    return compact_ ? stencil<true>(c,k) : stencil<false>(c,k);
  }
  float coefficient(int axis, std::size_t c) const;
private:
  dtcc_qes::ResourceAccount resources_{dtcc_qes::ResourceKind::Operator};
  bool compact_ = false;
  std::vector<std::uint8_t> masks_;
  std::vector<std::uint8_t> rb_masks_;
  std::vector<Stencil> tables_;
  std::array<std::vector<float>,6> explicit_;
  void build(const WINDSGeneralData &, WINDSGeneralData *, OperatorStorage);
};

// The current post-parameterization flags belong to the condition, not the
// geometry operator. All borrowed inputs remain unchanged until finalization.
struct ConditionInputs {
  const qes::Domain &domain;
  const std::vector<float> &u0, &v0, &w0;
  const std::vector<int> &icellflag;
  explicit ConditionInputs(const WINDSGeneralData &);
};

struct FaceDestination {
  std::vector<float> &u, &v, &w;
  explicit FaceDestination(WINDSGeneralData &);
};

// Physical zero-based cell layers, [first, last). Empty intervals are allowed.
struct LayerRange { int first, last; };
struct CenteredDestination {
  std::vector<float> &velocity;
  std::vector<std::int32_t> &cell_flags;
};
struct Observation {
  LayerRange layers;
  int nx = 0, ny = 0;
  std::vector<float> velocity;
  std::vector<std::int32_t> cell_flags;
};

// Physical zero-based cells. Defaults retain the existing excluded lateral and
// highest-layer regions, with the last solved layer reported separately.
struct MassRegion {
  int i_first = 1, i_last = -1, j_first = 1, j_last = -1;
  int k_first = 0, k_last = -1;
};
struct MassDiagnostics {
  double interior_max = 0, interior_rms = 0, top_band_max = 0;
  std::size_t cells = 0, top_band_cells = 0;
  struct Flux {
    double net_cell_flux = 0, boundary_flux = 0, absolute_cell_flux = 0, throughflow = 0;
    std::size_t low_flow_cells = 0, resolved_cells = 0, unassessed_cells = 0;
    std::optional<double> relative_max, relative_rms;
  } interior_flux, top_band_flux;
};
struct FluxOptions {
  bool enabled = false;
  double reference_speed = 0;
  // Experimental, explicitly supplied; no calibrated default. Threshold is
  // fraction * Uref * half the sum of absolute effective face areas (m^3/s).
  std::optional<double> low_flow_fraction;
};
struct ResidualTrend {
  // Widened algebraic neighbors - RHS - diagonal*old_lambda at update time.
  // Partly updated iterate, native RHS units; never physical divergence s^-1.
  int iteration = 0;
  double maximum = 0, volume_weighted_rms = 0;
  std::size_t fluid_cells = 0;
};
// Completed-iterate residual r=b-A*lambda, A=D-sum(neighbour coefficients),
// b=-R, D=e+f+g+h+m+n. No diagonal/row rescaling; double diagnostic arithmetic
// on the stored Real iterate/RHS and immutable float coefficients. Native RHS
// units, not corrected-face divergence. Initial lambda is zero, so ||r0||=||b||.
struct ResidualNormalization {
  // Explicit positive absolute floors in native RHS units, independently for
  // the maximum and volume-weighted RMS. No physical length is inferred.
  double maximum_floor = 1e-30, rms_floor = 1e-30;
};
struct EquationResidual {
  int iteration = 0;
  std::size_t fluid_cells = 0, excluded_solid_cells = 0;
  double volume = 0;
  double maximum = 0, volume_weighted_rms = 0;
  double rhs_maximum = 0, rhs_volume_weighted_rms = 0;
  ResidualNormalization floors;
  // Empty assessment has no normalized result. Calm, nonempty r=b=0 gives 0.
  std::optional<double> relative_maximum, relative_volume_weighted_rms;
};
struct CellDiagnostics {
  // i,j are zero-based physical cells; k is physical (ground layer k=0).
  int i = 0, j = 0, k = 0, flag = 0;
  bool assessed = false, top_band = false;
  double multiplier = 0, rhs = 0, equation_residual = 0;
  Stencil coefficients{};
  // east, west, north, south, above, below. Ghost/prescribed values retained.
  std::array<double,6> neighbour_multipliers{}, initial_faces{}, faces{};
};
struct SolveDiagnostics {
  int iterations = 0;
  double max_lagrange_multiplier_change = 0, tolerance = 0;
  bool converged = false;
};
struct WorkReport {
  int completed_sweeps;
  SolveDiagnostics diagnostics;
  Termination termination;
};
template<class Real> struct StudyState {
  std::vector<Real> multipliers, rhs;
};

template<class Real> class SolverState {
public:
  explicit SolverState(const PoissonOperator &, double tolerance = 1e-5,
                       SweepOrder = default_order(), float relaxation = 1.78f);
  SolverState(const SolverState &) = delete;
  SolverState &operator=(const SolverState &) = delete;

  // Optional observer belongs to the caller and must outlive the condition.
  // Stores occur only after complete sweeps; numerical stopping is unaffected.
  // An enabled estimate owns one multiplier snapshot and never changes the iterate.
  void begin(ConditionInputs, int total_sweeps, StopRule = StopRule::LegacyTolerance,
             std::atomic<int> *completed_sweeps = nullptr, EstimateOptions = {});
  WorkReport advance(int work_sweeps, bool collect_residual_trend = false);
  Observation observe(LayerRange) const;
  void observe_faces(FaceDestination) const; // Pure materialization; retains resumable phase.
  void observe(LayerRange, CenteredDestination) const;
  MassDiagnostics diagnose(MassRegion = {}, FluxOptions = {}) const;
  // Same physical region and fluid eligibility as diagnose(), including the
  // separately reported mass top band. Pure, O(1) extra storage, no sweep work.
  EquationResidual equation_residual(MassRegion = {}, ResidualNormalization = {}) const;
  CellDiagnostics diagnose_cell(int i, int j, int k) const;
  const PoissonOperator &prepared_operator() const { return operator_; }
  std::uint64_t condition_epoch() const { require_iterate(); return condition_epoch_; }
  std::optional<ResidualTrend> residual_trend() const { require_iterate(); return last_trend_; }
  void finalize(std::optional<FaceDestination>, std::optional<CenteredDestination> = std::nullopt,
                MassDiagnostics *final_mass = nullptr, LayerRange centered_layers = {0, -1});
  SolveDiagnostics diagnostics() const;
  Phase phase() const { return phase_; }
  SweepOrder order() const { return order_; }
  Termination termination() const;
  std::size_t workspace_bytes() const;
  StudyState<Real> copy_state_for_study() const;
  std::optional<EstimateReport> estimate_report() const;

private:
  dtcc_qes::ResourceAccount resources_{dtcc_qes::ResourceKind::Workspace};
  // Preserve the legacy kernel names and arithmetic types inside the kernels.
  struct KernelFields {
    const std::vector<float> &u0, &v0, &w0;
    const std::vector<int> &icellflag;
  };
  const PoissonOperator &operator_;
  const qes::Domain &domain;
  const double tolerance_;
  const SweepOrder order_;
  const Real omega;
  const int alpha1 = 1, alpha2 = 1;
  std::vector<Real> R, lambda;
  std::vector<Real> factors_;
  std::optional<KernelFields> fields_;
  Phase phase_ = Phase::Empty;
  StopRule stop_rule_ = StopRule::LegacyTolerance;
  int iterations_ = 0, total_sweeps_ = 0;
  Real last_change_ = 0;
  std::uint64_t condition_epoch_ = 0;
  bool collect_residual_ = false;
  std::optional<ResidualTrend> last_trend_;
  std::atomic<int> *completed_sweeps_ = nullptr;
  EstimateOptions estimate_;
  std::vector<Real> snapshot_;
  std::vector<EstimateCheck> history_;
  bool history_truncated_ = false;
  int checks_ = 0, passes_ = 0, floor_passes_ = 0;
  double recent_[2] = {0, 0}, minimum_spacing_ = 0;
  PrecisionStagnation stagnation_;
  bool stagnation_floor_ = false;
  Termination estimate_stop_ = Termination::None;
  void check_estimate();
  struct TrendTotals {
    double maximum = 0, weighted_square = 0, volume = 0;
    std::size_t cells = 0;
    void merge(const TrendTotals &b);
  };
  inline std::size_t cell_index(int i, int j, int k) const {
    if (order_ == SweepOrder::RedBlack)
      return PoissonOperator::rb_index(i, j, k, domain.nx() - 1, domain.ny() - 1, domain.nz() - 1);
    return std::size_t(domain.cell(i, j, k));
  }
  void add_residual(TrendTotals &out,std::size_t c,int k,const Stencil &a,Real previous) const {
    if (fields_->icellflag[c] == 0 || fields_->icellflag[c] == 2) return;
    const double neighbours = double(a.e)*double(lambda[domain.cellAdd(c,1,0,0)])
      + double(a.f)*double(lambda[domain.cellAdd(c,-1,0,0)])
      + double(a.g)*double(lambda[domain.cellAdd(c,0,1,0)])
      + double(a.h)*double(lambda[domain.cellAdd(c,0,-1,0)])
      + double(a.m)*double(lambda[domain.cellAdd(c,0,0,1)])
      + double(a.n)*double(lambda[domain.cellAdd(c,0,0,-1)]);
    const double diagonal = double(a.e)+a.f+a.g+a.h+a.m+a.n;
    const double residual = (neighbours-double(R[c]))-diagonal*double(previous);
    const double volume = double(domain.dx())*domain.dy()*domain.dz_array[k];
    out.maximum = std::max(out.maximum,std::abs(residual));
    out.weighted_square += volume*residual*residual; out.volume += volume; ++out.cells;
  }
  void add_residual_values(TrendTotals &out,std::size_t orig_c,int k,const Stencil &a,
                           Real le,Real lw,Real ln,Real ls,Real lu,Real ld,Real rhs_val,Real previous) const {
    if (fields_->icellflag[orig_c] == 0 || fields_->icellflag[orig_c] == 2) return;
    const double neighbours = double(a.e)*double(le) + double(a.f)*double(lw)
      + double(a.g)*double(ln) + double(a.h)*double(ls)
      + double(a.m)*double(lu) + double(a.n)*double(ld);
    const double diagonal = double(a.e)+a.f+a.g+a.h+a.m+a.n;
    const double residual = (neighbours-double(rhs_val))-diagonal*double(previous);
    const double volume = double(domain.dx())*domain.dy()*domain.dz_array[k];
    out.maximum = std::max(out.maximum,std::abs(residual));
    out.weighted_square += volume*residual*residual; out.volume += volume; ++out.cells;
  }
  void finish_residual(const TrendTotals &, int iteration);
  double row_residual(int i, int j, int k) const;
  void require_iterate() const;
  void build_rhs();
  Real sweep_lexicographic();
  Real sweep_red_black();
  int sweep_red_black_batch(int batch, bool check_legacy_stop, bool collect_trend_on_last, Real &out_last_change);
  float corrected_face(int component, int i, int j, int k) const;
  float face_value(int component, int i, int j, int k) const;
  bool solid(int i, int j, int k) const;
  template<bool Compact> Real factor(std::size_t c, int k, const Stencil &a) const {
    if constexpr (Compact) return factors_[operator_.table_index(c,k)];
    else return omega/(Real(a.e)+a.f+a.g+a.h+a.m+a.n);
  }
  template<bool Compact> void rhs32();
  template<bool Compact, bool Trend> Real lex32();
  template<bool Compact, bool Trend> int rb32_batch(int batch, bool check_legacy_stop, Real &out_last_change);
  template<bool Compact> void rhs64();
  template<bool Compact, bool Trend> Real ordered64();
  template<bool Compact, bool Trend> int rb64_batch(int batch, bool check_legacy_stop, Real &out_last_change);
  template<bool Compact, bool RedBlack>
  void finalize_impl(std::optional<FaceDestination> out, std::optional<CenteredDestination> centered,
                     MassDiagnostics *final_mass, LayerRange layers);
};

template<> void SolverState<float>::build_rhs();
template<> float SolverState<float>::sweep_lexicographic();
template<> float SolverState<float>::sweep_red_black();
template<> int SolverState<float>::sweep_red_black_batch(int, bool, bool, float &);
template<> float SolverState<float>::corrected_face(int, int, int, int) const;
template<> void SolverState<double>::build_rhs();
template<> double SolverState<double>::sweep_lexicographic();
template<> double SolverState<double>::sweep_red_black();
template<> int SolverState<double>::sweep_red_black_batch(int, bool, bool, double &);
template<> float SolverState<double>::corrected_face(int, int, int, int) const;
extern template class SolverState<float>;
extern template class SolverState<double>;

// Embedding/test convenience: orchestration of the same phases, never another
// kernel. Production WindRunner calls the phases itself.
template<class Real> SolveDiagnostics solve_wind(SolverState<Real> &state,
    WINDSGeneralData &wind, int sweeps, StopRule rule = StopRule::LegacyTolerance) {
  state.begin(ConditionInputs(wind), sweeps, rule);
  state.advance(sweeps);
  state.finalize(FaceDestination(wind));
  return state.diagnostics();
}
}
