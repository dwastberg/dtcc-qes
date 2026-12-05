// MGCG outcome contract and compact/explicit storage agreement.
#include "solver/multigrid.h"
#include "model_inputs.h"
#include "winds/WINDSGeneralData.h"
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace dtcc_qes;
using namespace dtcc_qes::solver;
static void require_check(bool ok, int line) {
  if (!ok) throw std::runtime_error("MGCG check failed at line " + std::to_string(line));
}
#define check(ok) require_check((ok), __LINE__)
template<class F> static void rejects(F f) {
  bool caught = false;
  try { f(); } catch (const std::exception &) { caught = true; }
  check(caught);
}

// Log inflow over a 34 x 30 x 16 grid (even widths), a solid block and, when
// perturbed, a smooth inflow disturbance that gives a nonzero divergence.
static std::unique_ptr<WINDSGeneralData> make_case(bool perturbed) {
  GridConfig g; g.nx = 34; g.ny = 30; g.nz = 16; g.cell_size = 2;
  ModelSettings m; m.sensor_x = m.sensor_y = 2;
  BuildingArrays buildings; buildings.offsets = {0};
  ModelInputs input(g, m, buildings); input.set_condition({5, 225, 10});
  auto w = std::make_unique<WINDSGeneralData>(make_domain(input), input.buildings,
                                              input.parameterizations, input.inflow.site_z0);
  w->applyWindProfile(input.inflow);
  const auto &d = w->domain;
  for (int k = 1; k < 6; ++k) for (int j = 10; j < 16; ++j) for (int i = 12; i < 18; ++i)
    w->icellflag[d.cell(i, j, k)] = 0;
  if (perturbed)
    for (int k = 1; k < d.nz() - 2; ++k) for (int j = 1; j < d.ny() - 1; ++j) for (int i = 1; i < d.nx() - 1; ++i)
      w->u0[d.face(i, j, k)] += float(0.3 * std::sin(0.4 * i + 0.7 * j) * std::cos(0.3 * k));
  return w;
}

template<class Real>
static MGCGReport run(WINDSGeneralData &w, const PoissonOperator &op, MGCGConfig cfg) {
  MGCGSolver<Real> s(op, w.icellflag);
  return s.solve(ConditionInputs(w), cfg, FaceDestination(w));
}

static MGCGConfig config(StopRule rule, int iterations, double tolerance = 1e-5) {
  MGCGConfig c; c.stop_rule = rule; c.max_iterations = iterations; c.tolerance = tolerance;
  c.reference_speed = 5; c.velocity_tolerance = 1e-3;
  return c;
}

static void scalar_guard() {
  for (double bad : {std::nan(""), std::numeric_limits<double>::infinity(),
                     -std::numeric_limits<double>::infinity(), 0.0, -1.0})
    rejects([&] { require_positive_cg_scalar("p.Ap", bad, 3); });
  require_positive_cg_scalar("p.Ap", 1e-300, 3);
}

template<class Real> static void outcomes() {
  auto calm = make_case(false);
  const PoissonOperator calm_op(*calm);
  for (auto rule : {StopRule::LegacyTolerance, StopRule::FixedSweeps, StopRule::VelocityEstimate}) {
    const auto r = run<Real>(*calm, calm_op, config(rule, 7));
    check(r.termination == Termination::Exact);
    check(r.diagnostics.iterations == 0 && r.diagnostics.converged);
    check(r.diagnostics.max_lagrange_multiplier_change == 0);
  }
  auto w = make_case(true);
  const PoissonOperator op(*w);
  const auto fixed = run<Real>(*w, op, config(StopRule::FixedSweeps, 3));
  check(fixed.termination == Termination::FixedBudget && fixed.diagnostics.iterations == 3);
  check(fixed.diagnostics.converged == (fixed.diagnostics.max_lagrange_multiplier_change <= 1e-5));
  check(fixed.estimate && !fixed.estimate->history.empty() && fixed.estimate->history.back().change > 0);
  const auto velocity = run<Real>(*w, op, config(StopRule::VelocityEstimate, 200));
  check(velocity.termination == Termination::VelocityEstimate && velocity.diagnostics.converged);
  check(velocity.estimate->history.back().estimate <= 1e-3);
  check(velocity.estimate->history.back().floor > 0);
  // A tolerance below the arithmetic floor stops at the floor, unconverged.
  const auto floor = run<Real>(*w, op, config(StopRule::LegacyTolerance, 200, 1e-30));
  check(floor.termination == Termination::PrecisionFloor);
  check(!floor.diagnostics.converged && floor.diagnostics.iterations < 200);
  check(floor.estimate && floor.estimate->residual_floor);
  check(floor.relative_residual <= mgcg_floor_residual * double(std::numeric_limits<Real>::epsilon()));
  const auto legacy = run<Real>(*w, op, config(StopRule::LegacyTolerance, 200, 1e-3));
  check(legacy.termination == Termination::LegacyTolerance && legacy.diagnostics.converged);
  check(legacy.diagnostics.max_lagrange_multiplier_change <= 1e-3);
}

// The explicit (non-compact) fine path must solve the same system.
static void storage_paths() {
  auto w = make_case(true);
  const PoissonOperator compact(*w), explicit_op(*w, OperatorStorage::Explicit);
  check(compact.compact() && !explicit_op.compact());
  const auto cfg = config(StopRule::LegacyTolerance, 200, 1e-11);
  run<double>(*w, compact, cfg);
  const auto u = w->u, v = w->v, ww = w->w;
  const auto r = run<double>(*w, explicit_op, cfg);
  check(r.diagnostics.converged);
  double worst = 0;
  for (std::size_t f = 0; f < u.size(); ++f)
    worst = std::max({worst, std::abs(double(u[f]) - w->u[f]), std::abs(double(v[f]) - w->v[f]),
                      std::abs(double(ww[f]) - w->w[f])});
  check(worst <= 1e-5);
}

int main() {
#ifdef _OPENMP
  omp_set_dynamic(0); omp_set_num_threads(4);
#endif
  scalar_guard();
  outcomes<float>();
  outcomes<double>();
  storage_paths();
}
