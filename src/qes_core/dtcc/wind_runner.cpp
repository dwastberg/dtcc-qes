// SPDX-License-Identifier: GPL-3.0-only
#include "wind_runner.h"
#include "api/canyon_contract.h"
#include "model_inputs.h"
#include "solver/solver.h"
#include "solver/multigrid.h"
#include "solver_control.h"
#include "util/QESException.h"
#include "turbulence.h"
#include "winds/TURBGeneralData.h"
#include "winds/WINDSGeneralData.h"
#include "winds/SpreadingWake.h"
#include "read_only_trace.h"
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace dtcc_qes {
namespace {
// Wake code 3 face fields at physical cell centres, in velocity's (z,y,x) order.
WakeFields wake_fields(const WINDSGeneralData &data, solver::LayerRange layers)
{
  const auto &d = data.domain;
  const int nx = d.nx() - 1, ny = d.ny() - 1, nz = d.nz() - 2;
  const int first = layers.last < 0 ? 0 : layers.first;
  const int last = layers.last < 0 ? nz : layers.last;
  if (first < 0 || last < first || last > nz)
    throw qes::InputError("Wake layers are outside the physical grid");
  WakeFields out;
  out.deficit.resize(std::size_t(nx) * ny * std::size_t(last - first));
  out.tke.resize(out.deficit.size());
  const float scale = float(0.5 * SpreadingWakeModel::turbulence);
#pragma omp parallel for schedule(static) collapse(2)
  for (int k = first + 1; k <= last; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const auto c = (std::size_t(k - 1 - first) * ny + j) * nx + i;
        const long f = d.face(i, j, k);
        out.deficit[c] = 0.25f * (data.wakeDeficitU[f] + data.wakeDeficitU[d.face(i + 1, j, k)]
                                  + data.wakeDeficitV[f] + data.wakeDeficitV[d.face(i, j + 1, k)]);
        out.tke[c] = scale * (data.wakeRoofSpeed2U[f] + data.wakeRoofSpeed2U[d.face(i + 1, j, k)]);
      }
  return out;
}

// Wake code 2 with the tall-building zone: no deficit field (the far wake is in the mean flow); the zone's
// turbulence is added after the solve, as for wake code 3.
WakeFields zone_only_wake_fields(const WINDSGeneralData &data, solver::LayerRange layers)
{
  const auto &d = data.domain;
  const int nz = d.nz() - 2;
  const int first = layers.last < 0 ? 0 : layers.first;
  const int last = layers.last < 0 ? nz : layers.last;
  if (first < 0 || last < first || last > nz)
    throw qes::InputError("Wake layers are outside the physical grid");
  WakeFields out;
  out.deficit.assign(std::size_t(d.nx() - 1) * (d.ny() - 1) * std::size_t(last - first), 0.f);
  out.tke.assign(out.deficit.size(), 0.f);
  return out;
}

// Tall-building option: the turbulent share of the zone, k = W (1 - g^2) / (2 g^2) |U|^2 with the solved mean
// flow U, the zone weight W and the mean-flow share g. Added to the wake turbulence, so that the scalar
// speed sqrt(|U|^2 + 2k) carries the full target while the mean flow carries the share g.
void add_tall_building_turbulence(const WINDSGeneralData &data, const std::vector<float> &velocity,
                                  WakeFields &wake, solver::LayerRange layers)
{
  const double g = TallBuildingModel::mean_share, share = (1.0 - g * g) / (2.0 * g * g);
  const auto &d = data.domain;
  const int nx = d.nx() - 1, ny = d.ny() - 1, nz = d.nz() - 2;
  const int first = layers.last < 0 ? 0 : layers.first;
  const int last = layers.last < 0 ? nz : layers.last;
  if (first < 0 || last < first || last > nz)
    throw qes::InputError("Wake layers are outside the physical grid");
  const std::size_t expected = std::size_t(nx) * ny * std::size_t(last - first);
  if (velocity.size() < 3 * expected || wake.tke.size() < expected)
    throw std::logic_error("Tall-building wake postprocessing buffer size mismatch");
#pragma omp parallel for schedule(static) collapse(2)
  for (int k = first + 1; k <= last; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i) {
        const double w = 0.5 * (data.tallBuildingWeight[d.face(i, j, k)] + data.tallBuildingWeight[d.face(i + 1, j, k)]);
        if (w <= 0) continue;
        const auto c = (std::size_t(k - 1 - first) * ny + j) * nx + i;
        const float *v = &velocity[3 * c];
        wake.tke[c] += float(w * share * (double(v[0]) * v[0] + double(v[1]) * v[1] + double(v[2]) * v[2]));
      }
}

// The zone weight of each cell on the given layers, 0.5 (W_i + W_i+1) from the u faces.
std::vector<double> tall_building_cell_weights(const WINDSGeneralData &data, solver::LayerRange layers)
{
  const auto &d = data.domain;
  const int nx = d.nx() - 1, ny = d.ny() - 1, nz = d.nz() - 2;
  const int first = layers.last < 0 ? 0 : layers.first;
  const int last = layers.last < 0 ? nz : layers.last;
  if (first < 0 || last < first || last > nz)
    throw qes::InputError("Wake layers are outside the physical grid");
  std::vector<double> weights(std::size_t(nx) * ny * std::size_t(last - first));
#pragma omp parallel for schedule(static) collapse(2)
  for (int k = first + 1; k <= last; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
        weights[(std::size_t(k - 1 - first) * ny + j) * nx + i] =
            0.5 * (data.tallBuildingWeight[d.face(i, j, k)] + data.tallBuildingWeight[d.face(i + 1, j, k)]);
  return weights;
}

// As add_tall_building_turbulence, from tall_building_cell_weights of the same layers.
void add_tall_building_turbulence(const std::vector<double> &weights, const std::vector<float> &velocity,
                                  WakeFields &wake)
{
  const double g = TallBuildingModel::mean_share, share = (1.0 - g * g) / (2.0 * g * g);
  if (velocity.size() < 3 * weights.size() || wake.tke.size() < weights.size())
    throw std::logic_error("Tall-building wake postprocessing buffer size mismatch");
  const std::size_t count = weights.size();
#pragma omp parallel for schedule(static)
  for (std::size_t c = 0; c < count; ++c) {
    const double w = weights[c];
    if (w <= 0) continue;
    const float *v = &velocity[3 * c];
    wake.tke[c] += float(w * share * (double(v[0]) * v[0] + double(v[1]) * v[1] + double(v[2]) * v[2]));
  }
}

double progress_now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
const char *termination_name(solver::Termination termination) {
  switch (termination) {
    case solver::Termination::VelocityEstimate: return "velocity_estimate";
    case solver::Termination::PrecisionFloor: return "precision_floor";
    case solver::Termination::FixedBudget: return "fixed_work";
    case solver::Termination::IterationLimit: return "iteration_limit";
    case solver::Termination::LegacyTolerance: return "legacy_tolerance";
    case solver::Termination::Exact: return "exact_solution";
    case solver::Termination::None: break;
  }
  return "incomplete"; // A bounded deadline; the control record holds the reason.
}
StopEstimateData stop_estimate_data(const solver::EstimateReport &report, const std::string &rule,
                                    solver::Termination termination) {
  StopEstimateData out;
  out.rule = rule; out.termination = termination_name(termination);
  out.tolerance = report.options.tolerance; out.reference_speed = report.options.reference_speed;
  out.safety_factor = solver::estimate_safety_factor;
  out.contraction_limit = solver::estimate_contraction_limit;
  out.floor_factor = solver::estimate_floor_factor;
  out.stagnation_checks = solver::estimate_stagnation_checks;
  out.stagnation_floor_factor = solver::estimate_stagnation_floor_factor;
  if (termination == solver::Termination::PrecisionFloor)
    out.floor_trigger = report.residual_floor ? "residual"
      : report.stagnation_floor ? "stagnation" : "consecutive_checks";
  out.first_counted_check = solver::estimate_first_counted_check;
  out.interval = report.options.interval; out.checks = report.checks;
  out.history_truncated = report.history_truncated;
  for (const auto &check : report.history) {
    out.iterations.push_back(check.iteration); out.change.push_back(check.change);
    out.contraction.push_back(check.contraction); out.estimate.push_back(check.estimate);
    out.floor.push_back(check.floor);
  }
  return out;
}
}
class WindRunner::ProgressScope {
public:
  explicit ProgressScope(WindRunner &runner, const char *operation) : runner_(runner) {
    runner_.start_progress(operation);
  }
  ~ProgressScope() { if (!success_) runner_.progress_phase("failed",true); }
  void finish() { runner_.progress_phase("completed",true); success_=true; }
private:
  WindRunner &runner_;
  bool success_=false;
};
void WindRunner::start_progress(const char *operation) {
  const std::lock_guard<std::mutex> lock(progress_mutex_);
  ++progress_.operation_id; ++progress_.revision;
  progress_.operation=operation; progress_.phase="mutex_wait";
  progress_.last_completed_stage=""; progress_.last_checkpoint=0;
  completed_sweeps_.store(0,std::memory_order_relaxed);
  completed_checkpoint_.store(0,std::memory_order_relaxed);
  progress_.started_at=progress_.phase_started_at=progress_now();
  progress_.finished=false;
}
void WindRunner::progress_phase(const char *phase, bool finished) {
  const std::lock_guard<std::mutex> lock(progress_mutex_);
  progress_.phase=phase; progress_.finished=finished;
  progress_.phase_started_at=progress_now(); ++progress_.revision;
}
void WindRunner::stage_progress(const char *stage) {
  const std::lock_guard<std::mutex> lock(progress_mutex_);
  progress_.last_completed_stage=stage; ++progress_.revision;
}
RunnerProgress WindRunner::progress() const {
  const std::lock_guard<std::mutex> lock(progress_mutex_);
  auto value=progress_;
  value.completed_sweeps=completed_sweeps_.load(std::memory_order_relaxed);
  value.last_checkpoint=completed_checkpoint_.load(std::memory_order_relaxed);
  value.observed_at=progress_now();
  return value;
}
void WindRunner::output_transfer(std::uint64_t operation_id, bool finished, bool failed) {
  const std::lock_guard<std::mutex> lock(progress_mutex_);
  if (operation_id!=progress_.operation_id) return;
  progress_.phase=failed?"failed":finished?"completed":"output_transfer";
  progress_.finished=finished || failed;
  progress_.phase_started_at=progress_now(); ++progress_.revision;
}
struct WindRunner::Impl {
  struct WorkerTag {};
  ResourceAccount resources{ResourceKind::WindGrid};
  GridConfig grid;
  ModelInputs inputs;
  ModelSettings model;
  // Reverse destruction frees solvers, then turbulence (which points at the
  // wind data), then the wind data and its buildings.
  std::unique_ptr<WINDSGeneralData> data;
  std::unique_ptr<TURBGeneralData> turbulence;
  std::shared_ptr<const solver::PoissonOperator> poisson;
  std::unique_ptr<solver::SolverState<float>> solver;
  std::unique_ptr<solver::SolverState<double>> precision_solver;
  std::unique_ptr<solver::MGCGSolver<float>> mgcg_solver;
  std::unique_ptr<solver::MGCGSolver<double>> mgcg_precision_solver;
  double tolerance = 0;
  float relaxation = 1.78f;
  double preparation_seconds = 0;
  int mixing_length_method = -1;

  Impl(const GridConfig &g, const ModelSettings &m, const BuildingArrays &b,
       const TurbulenceSettings &t)
    : grid(g), inputs(g, m, b, t),model(m),
      data(std::make_unique<WINDSGeneralData>(make_domain(inputs), inputs.buildings,
        inputs.parameterizations, inputs.inflow.site_z0, false))
  {
    poisson = std::make_shared<solver::PoissonOperator>(*data,solver::CoefficientOwnership::Take);
    if (inputs.turbulence_enabled) {
      check_turbulence_margin(inputs, *data, grid);
      turbulence = std::make_unique<TURBGeneralData>(inputs.turbulence, data.get(), false);
      // TURBGeneralData copied mixingLengths (double) into Lm (float); release the double cache.
      // Explicit WindRunner::mixing_length() calls recompute on demand via fast EDT.
      std::vector<double>().swap(data->mixingLengths);
      mixing_length_method = -1;
    }
    refresh_memory();
  }
  Impl(const Impl &src, WorkerTag)
    : grid(src.grid), inputs(src.inputs), model(src.model),
      data(WINDSGeneralData::cloneForWorker(*src.data)),
      turbulence(src.turbulence ? TURBGeneralData::cloneForWorker(*src.turbulence, data.get()) : nullptr),
      poisson(src.poisson),
      mixing_length_method(-1)
  {
    refresh_memory();
  }
  void refresh_memory() {
    const auto &d=*data;
    std::size_t bytes=0;
    for (const auto *a : {&d.e,&d.f,&d.g,&d.h,&d.m,&d.n,
                         &d.terrain,
                         &d.effective_height,&d.u0,&d.v0,&d.w0,&d.u,&d.v,&d.w})
      bytes+=a->capacity()*sizeof(float);
    for (const auto *a : {&d.building_id,&d.icellflag,&d.terrain_face_id})
      bytes+=a->capacity()*sizeof(int);
    if (!d.isWorker()) {
      bytes+=(d.ibuilding_flag.capacity()+d.icellflag_initial.capacity())*sizeof(int);
    }
    bytes+=d.mixingLengths.capacity()*sizeof(double);
    resources.set_bytes(bytes);
  }
};

WindRunner::WindRunner() = default;
WindRunner::~WindRunner()
{
  impl_.reset();
}

std::unique_ptr<WindRunner> WindRunner::clone_worker()
{
  const std::lock_guard<std::mutex> operation(operation_mutex_);
  if (!impl_) throw std::runtime_error("Prepare the runner before cloning a worker");
  auto worker = std::make_unique<WindRunner>();
  worker->impl_ = std::make_unique<Impl>(*impl_, Impl::WorkerTag{});
  return worker;
}

void WindRunner::prepare(const GridConfig &grid, const ModelSettings &model,
                         const BuildingArrays &buildings, Messages &messages)
{
  prepare(grid, model, buildings, TurbulenceSettings{}, messages);
}

void WindRunner::prepare(const GridConfig &grid, const ModelSettings &model,
                         const BuildingArrays &buildings, const TurbulenceSettings &turbulence,
                         Messages &messages)
{
  const std::lock_guard<std::mutex> operation(operation_mutex_);
  ProgressScope progress_scope(*this,"prepare");
  const BufferedLogSink sink(messages);
  const auto started = std::chrono::steady_clock::now();
  progress_phase("preparation");
  auto prepared = std::make_unique<Impl>(grid, model, buildings, turbulence);
  prepared->preparation_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
  impl_.swap(prepared);
  prepared.reset();
  progress_scope.finish();
}

MixingLengthData WindRunner::mixing_length(int method, Messages &messages)
{
  const std::lock_guard<std::mutex> operation(operation_mutex_);
  ProgressScope progress_scope(*this,"mixing_length");
  const BufferedLogSink sink(messages);
  if (!impl_) throw std::runtime_error("Prepare the runner before exporting mixing length");
  if (method != 0 && method != 1)
    throw qes::InputError("Mixing-length method must be 0 (height) or 1 (wall_distance)");
  auto &state = *impl_;
  auto &data = *state.data;
  const auto &d = data.domain;
  MixingLengthData out;
  out.reused = state.mixing_length_method == method && !data.mixingLengths.empty();
  if (!out.reused) {
    progress_phase("mixing_length_computation");
    const auto started = std::chrono::steady_clock::now();
    // Use the prepared solid mask, never per-condition wake/cavity flags.
    // QES-Turb retains its own Lm copy, so switching this geometry cache cannot
    // change an already prepared turbulence model.
    state.mixing_length_method = -1;
    try {
      if (method == 0) LocalMixingDefault::defineMixingLength(&data, data.icellflag_initial);
      else LocalMixingSerial::defineMixingLength(&data, data.icellflag_initial);
    } catch (...) {
      state.refresh_memory();
      throw;
    }
    state.mixing_length_method = method;
    state.refresh_memory();
    out.computation_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
  }
  progress_phase("mixing_length_export");
  out.nx = state.grid.nx; out.ny = state.grid.ny; out.nz = state.grid.nz;
  out.x = d.x; out.y = d.y;
  out.z.assign(d.z.begin()+1, d.z.end());
  out.z_faces.assign(d.z_face.begin()+1, d.z_face.end());
  const auto count = std::size_t(out.nx) * out.ny * out.nz;
  out.values.resize(count);
  out.fluid.resize(count);
  const float nan_f = std::numeric_limits<float>::quiet_NaN();
  const int *init_flags = data.icellflag_initial.data();
  const double *ml_src = data.mixingLengths.data();
  float *val_dst = out.values.data();
  std::uint8_t *fl_dst = out.fluid.data();
  int invalid = 0;
#pragma omp parallel for collapse(2) schedule(static) reduction(| : invalid)
  for (int k = 1; k <= out.nz; ++k) {
    for (int j = 0; j < out.ny; ++j) {
      const std::size_t dst_row = (std::size_t(k - 1) * out.ny + j) * out.nx;
      const std::size_t src_row = std::size_t(d.cell(0, j, k));
      for (int i = 0; i < out.nx; ++i) {
        const std::size_t target = dst_row + std::size_t(i);
        const int flag = init_flags[src_row + std::size_t(i)];
        if (flag == 0 || flag == 2) {
          val_dst[target] = nan_f;
          fl_dst[target] = 0;
          continue;
        }
        const float value = float(mixing_length_von_karman * ml_src[src_row + std::size_t(i)]);
        if (!std::isfinite(value) || value < 0) {
          invalid = 1;
          continue;
        }
        val_dst[target] = value;
        fl_dst[target] = 1;
      }
    }
  }
  if (invalid)
    throw std::runtime_error("Invalid geometry mixing length in a physical fluid cell");
  progress_scope.finish();
  return out;
}

WindData WindRunner::solve(const WindCondition &condition, const SolverOptions &options, Messages &messages,
                          const SolverControl *control,const std::function<double()> &native_test_clock,
                          const CanyonOptions *experiment,const ReadOnlyTraceOptions *trace,
                          const PlaneOptions *plane)
{
  const auto steady_now = [] {return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();};
  const double native_started=steady_now();
  ControlTimings legacy_timings;
  std::optional<SolverController> controller;
  if (control) controller.emplace(*control,native_test_clock);
  const std::lock_guard<std::mutex> operation(operation_mutex_);
  ProgressScope progress_scope(*this,"solve");
  const BufferedLogSink sink(messages);
  progress_phase("validation");
  if (!impl_) throw std::runtime_error("Prepare the runner before solving");
  auto &state = *impl_;
  auto &data = *state.data;
  const int extract_layer = plane ? plane->extract_layer : -1;
  const bool also_local_turb = plane && plane->also_local_turbulence;
  if (extract_layer >= 0 && extract_layer >= state.grid.nz)
    throw qes::InputError("extract_layer is outside the physical grid");
  if (also_local_turb && (extract_layer < 0 || !state.turbulence))
    throw qes::InputError("also_local_turbulence requires extract_layer >= 0 and enabled turbulence");
  struct OmpThreadScope {
    int prev = 0;
    explicit OmpThreadScope(int n) {
#ifdef _OPENMP
      if (n > 0) {
        prev = omp_get_max_threads();
        omp_set_num_threads(n);
      }
#else
      (void)n;
#endif
    }
    ~OmpThreadScope() {
#ifdef _OPENMP
      if (prev > 0) omp_set_num_threads(prev);
#endif
    }
  } omp_thread_scope{plane ? plane->num_threads : 0};
  if(trace && (experiment || !control || control->mode!="bounded" || !state.turbulence))
    throw qes::InputError("Read-only trace requires bounded legacy-physics turbulence and no research settings");
  if(control && control->monitor.turbulence && !state.turbulence)
    throw qes::InputError("Turbulence monitoring requires enabled turbulence and bounded solver control");
  if(experiment && control) throw qes::InputError("Research settings cannot inherit a solver qualification");
  if(experiment) validate_canyon_contract(*experiment,state.model,state.inputs.turbulence_enabled,
                                        state.inputs.turbulence.methodLocalMixing);
  WindData result;
  std::unique_ptr<ReadOnlyTraceRecorder> trace_recorder;
  if(trace) {
    result.trace.emplace();
    trace_recorder=std::make_unique<ReadOnlyTraceRecorder>(*trace,data,*result.trace);
  }
  result.operation_id=progress().operation_id;
  if(experiment) {
    for(const auto& c:experiment->cells)
      if(c[0]<0 || c[0]>=state.grid.nx || c[1]<0 || c[1]>=state.grid.ny || c[2]<0 || c[2]>=state.grid.nz)
        throw qes::InputError("Research sample cell is outside the physical domain");
    result.experiment.emplace();
    result.experiment->canyon_model=experiment->canyon_model;
    result.experiment->sample_count=experiment->cells.size();
#ifdef _OPENMP
#pragma omp parallel
    {
#pragma omp single
      result.experiment->actual_threads=omp_get_num_threads();
    }
#endif
  }
  const auto capture = [&](const char *stage, bool projected = false) {
    if (!experiment || experiment->cells.empty()) return;
    auto &out = *result.experiment;
    out.stages.emplace_back(stage);
    const auto &d = data.domain;
    const auto &u = projected ? data.u : data.u0;
    const auto &v = projected ? data.v : data.v0;
    const auto &w = projected ? data.w : data.w0;
    for (const auto &cell : experiment->cells) {
      const int i=cell[0], j=cell[1], k=cell[2]+1;
      out.stage_velocity.push_back(0.5f*(u[d.face(i,j,k)]+u[d.face(i+1,j,k)]));
      out.stage_velocity.push_back(0.5f*(v[d.face(i,j,k)]+v[d.face(i,j+1,k)]));
      out.stage_velocity.push_back(0.5f*(w[d.face(i,j,k)]+w[d.face(i,j,k+1)]));
      out.stage_flags.push_back(data.icellflag[d.cell(i,j,k)]);
    }
  };
  auto &timings=controller?controller->record.timings:legacy_timings;
  const auto now=[&] {return controller?controller->now():steady_now();};
  if(!controller) {
    timings.preparation_seconds=state.preparation_seconds;
    timings.mutex_wait_seconds=steady_now()-native_started;
  }

  if (controller) {
    controller->record.timings.preparation_seconds = state.preparation_seconds;
    controller->record.effective_monitor.reference_speed = condition.speed;
    controller->record.timings.mutex_wait_seconds = controller->elapsed();
    controller->check("mutex_wait");
  }
  const double tolerance = solver_tolerance(options);
  const int short_side_cells = std::min(data.domain.nx(), data.domain.ny())-1;
  const float resolved_relaxation = solver_relaxation(options, short_side_cells);
  validate_stop_rule(options, condition.speed);
  if (controller && (options.relaxation != 0 || options.grid_relaxation))
    controller->record.method = sor_method_id(resolved_relaxation);
  if (options.grid_relaxation) result.relaxation = double(resolved_relaxation);
  solver::EstimateOptions estimate;
  if (options.stop_rule != "multiplier_change" && condition.speed > 0) {
    estimate.enabled = true; estimate.reference_speed = condition.speed;
    estimate.tolerance = options.velocity_tolerance;
  }
  struct SolveScope {
    Impl &state;
    bool success = false;
    ~SolveScope() {
      state.data->research_canyon_model=CanyonModel::Legacy;
      state.data->research_aligned_canyon=false;
      state.data->canyon_trace_roof=false;state.data->canyon_roof_trace.clear();
      state.data->canyon_decision_observer={};state.data->canyon_decision_buildings.clear();
      state.data->canyon_incident_u.clear();state.data->canyon_incident_v.clear();
      state.data->canyon_fallback_reasons.clear();
      state.data->resetCanyonCounters();
      state.data->canyonCirculationEdges.clear();
      std::vector<float>().swap(state.data->wakeDeficitU);
      std::vector<float>().swap(state.data->wakeDeficitV);
      std::vector<float>().swap(state.data->wakeRoofSpeed2U);
      std::vector<unsigned char>().swap(state.data->wakeCavity);
      std::vector<float>().swap(state.data->tallBuildingWeight);
      state.refresh_memory();

      if (!success) {
        state.solver.reset();
        state.precision_solver.reset();
        state.mgcg_solver.reset();
        state.mgcg_precision_solver.reset();
      }
    }
  } scope{state};
  if(trace_recorder && !trace->canyon_buildings.empty()) {
    data.canyon_decision_buildings.insert(trace->canyon_buildings.begin(),trace->canyon_buildings.end());
    data.canyon_decision_observer=[&](const char *code,int actor,const std::array<double,16> &values) {
      trace_recorder->canyon(code,actor,values);
    };
  }
  data.research_canyon_model=experiment ? experiment->canyon_model : CanyonModel::Legacy;
  data.research_aligned_canyon=data.research_canyon_model!=CanyonModel::Legacy;
  data.canyon_trace_roof=experiment && experiment->canyon_trace_roof;
  data.resetCanyonCounters();
#ifdef DTCC_QES_CANYON_TEST_HOOKS
  if(experiment && experiment->test_canyon_failure)
    throw std::runtime_error("canyon validation: deliberate failure after state attachment");
#endif

  double phase_started = now();
  if (controller) {
#ifdef _OPENMP
#pragma omp parallel
    {
#pragma omp single
      controller->record.actual_threads = omp_get_num_threads();
    }
#endif
    controller->check("before_initialization");
  }
  progress_phase("initialization");
  state.inputs.set_condition(condition);
  data.resetICellFlag();
  data.applyWindProfile(state.inputs.inflow);
  if(data.research_canyon_model==CanyonModel::JoinedV1) {
    const auto& d=data.domain;
    data.canyon_incident_u.resize(d.nz());data.canyon_incident_v.resize(d.nz());
    for(int k=0;k<d.nz();++k) {
      data.canyon_incident_u[k]=data.u0[d.face(0,0,k)];
      data.canyon_incident_v[k]=data.v0[d.face(0,0,k)];
    }
  }
  capture("inflow");
  if(trace_recorder)trace_recorder->frame("inflow");
  stage_progress("inflow");
  progress_phase("parameterization");
  data.canyonCirculationEdges.clear();
  data.applyParametrizations([&](const char *name) {
    capture(name);stage_progress(name);
    if(trace_recorder)trace_recorder->frame(name);
  },trace_recorder?std::function<void(const char *,int)>{[&](const char *name,int building) {
    trace_recorder->frame(name,building);
  }}:std::function<void(const char *,int)>{});
  // After every building model, so that no later stage overwrites one face of a closed loop.
  if (data.parameterizations.canyonVortex == 1) {
    result.canyon_circulation = canyon_circulation::apply(data, *state.poisson);
    capture("canyon_circulation");
    if (trace_recorder) trace_recorder->frame("canyon_circulation");
  }
  const solver::LayerRange centered_layers = extract_layer >= 0
    ? solver::LayerRange{extract_layer, extract_layer + 1}
    : solver::LayerRange{0, data.domain.nz() - 2};
  if (!data.wakeDeficitU.empty()) result.wake = wake_fields(data, centered_layers);
  else if (!data.tallBuildingWeight.empty()) result.wake = zone_only_wake_fields(data, centered_layers);
  // After the solve the tall-building weights are read on the output layers only. A plane
  // solve keeps just those and frees the face array before the solver allocates.
  const bool tall_zone = result.wake && !data.tallBuildingWeight.empty();
  std::vector<double> tall_weights;
  const bool tall_precomputed = tall_zone && extract_layer >= 0;
  if (tall_precomputed) {
    tall_weights = tall_building_cell_weights(data, centered_layers);
    std::vector<float>().swap(data.tallBuildingWeight);
  }
  const auto add_tall_turbulence = [&] {
    if (!tall_zone) return;
    if (tall_precomputed) add_tall_building_turbulence(tall_weights, result.velocity, *result.wake);
    else add_tall_building_turbulence(data, result.velocity, *result.wake, centered_layers);
  };
  std::vector<float>().swap(data.wakeDeficitU);
  std::vector<float>().swap(data.wakeDeficitV);
  std::vector<float>().swap(data.wakeRoofSpeed2U);
  std::vector<unsigned char>().swap(data.wakeCavity);
  if(experiment) {
    auto& out=*result.experiment;
    out.canyon_model=data.research_canyon_model;
    out.canyon_roof_trace=std::move(data.canyon_roof_trace);
    out.canyon_voxel_roof_changes=data.canyon_voxel_roof_changes;
    if(experiment->canyon_capture) out.canyon_initial_w=data.w0;
    out.canyon_core_u=data.canyon_core_u;
    out.canyon_core_v=data.canyon_core_v;
    out.canyon_core_w=data.canyon_core_w;
    out.canyon_roof_skipped=data.canyon_roof_skipped;
    out.canyon_changed_faces=data.canyon_changed_faces;
    out.canyon_roof_changes=data.canyon_roof_changes;
    out.canyon_audit_zones=data.canyon_audit_zones;
    out.canyon_W_changes=data.canyon_W_changes;
    out.canyon_qualified=data.canyon_qualified;
    out.canyon_fallback=data.canyon_fallback;
    out.canyon_writes=data.canyon_writes;
    for(const auto& reason:data.canyon_fallback_reasons) {
      out.canyon_fallback_reasons.push_back(reason.first);
      out.canyon_fallback_counts.push_back(reason.second);
    }
  }
  state.refresh_memory();

  timings.initialization_seconds = now()-phase_started;
  if (controller) {
    controller->check("after_initialization");
  }
  const bool need_faces = bool(state.turbulence) || (experiment != nullptr) || bool(trace_recorder);
  const auto face_dest = need_faces
      ? std::optional<solver::FaceDestination>(solver::FaceDestination(data))
      : std::nullopt;
  solver::SolveDiagnostics diagnostics;
  {
    const auto run = [&](auto &workspace) {
      progress_phase("rhs");
      phase_started = now();
      if (controller) controller->check("before_rhs");
      const auto rule = options.stop_rule == "velocity" ? solver::StopRule::VelocityEstimate
        : options.stop_rule == "fixed" ? solver::StopRule::FixedSweeps : solver::StopRule::LegacyTolerance;
      workspace.begin(solver::ConditionInputs(data),options.max_iterations,rule,&completed_sweeps_,estimate);

      timings.rhs_seconds = now()-phase_started;
      progress_phase("projection");
      if (controller) {
        controller->check("after_rhs");
        if(control->monitor.turbulence)controller->checkpoint_observer=[&](MonitorCheckpoint &checkpoint) {
          workspace.observe_faces(solver::FaceDestination(data));
          state.turbulence->run();
          const auto &monitor=controller->record.effective_monitor;
          for(auto &receptor:checkpoint.receptors) {
            auto location=receptor.location;
            if(monitor.frame==MonitorFrame::World){location.x-=monitor.origin[0];location.y-=monitor.origin[1];}
            receptor.turbulence=turbulence_sample(*state.turbulence,data,location);
          }
        };
        controller->run(workspace,&completed_checkpoint_);
        controller->checkpoint_observer={};
      } else {
        const double started=now();
        workspace.advance(options.max_iterations);
        timings.sweeps_seconds=now()-started;
      }
      solver::MassDiagnostics mass;
      phase_started = now();
      progress_phase("finalization");
      workspace.finalize(face_dest,
                         solver::CenteredDestination{result.velocity,result.cell_flags},&mass,centered_layers);
      add_tall_turbulence();
      std::vector<float>().swap(data.tallBuildingWeight);
      if (const auto report = workspace.estimate_report())
        result.stop_estimate = stop_estimate_data(*report,options.stop_rule,workspace.termination());
      stage_progress("projection");
      state.refresh_memory();
      timings.finalization_seconds = now()-phase_started;

      result.divergence = {mass.interior_max,mass.interior_rms,mass.top_band_max,mass.cells,mass.top_band_cells};
      capture("projection",true);
      if(trace_recorder)trace_recorder->frame("projection",-1,true);
      if (experiment && experiment->diagnose_flux) {
        progress_phase("flux_diagnostics");
        const auto flux=workspace.diagnose({},solver::FluxOptions{true,condition.speed,{}});
        const auto &d=data.domain;
        double solid_max=0;
        const auto solid=[&](int i,int j,int k) {
          if(i<0 || i>=d.nx()-1 || j<0 || j>=d.ny()-1 || k<1 || k>=d.nz()-1)return false;
          const auto f=data.icellflag[d.cell(i,j,k)];return f==0 || f==2;
        };
        for(int k=1;k<d.nz();++k)for(int j=0;j<d.ny();++j)for(int i=0;i<d.nx();++i) {
          const auto f=d.face(i,j,k);
          if(solid(i,j,k)||solid(i-1,j,k))solid_max=std::max(solid_max,std::abs(double(data.u[f])));
          if(solid(i,j,k)||solid(i,j-1,k))solid_max=std::max(solid_max,std::abs(double(data.v[f])));
          if(solid(i,j,k)||solid(i,j,k-1))solid_max=std::max(solid_max,std::abs(double(data.w[f])));
        }
        result.experiment->mass={flux.interior_max,flux.interior_rms,flux.top_band_max,
          flux.interior_flux.boundary_flux,flux.top_band_flux.boundary_flux,solid_max};
      }
      return workspace.diagnostics();
    };
    const double allocation_started = now();
    if (options.method == "mgcg") {
      if (controller)
        throw qes::InputError("MGCG solver is not supported with bounded/adaptive SolverControl");
      state.solver.reset();
      state.precision_solver.reset();
      const auto run_mgcg = [&](auto &active, auto &other) -> solver::SolveDiagnostics {
        using MGCG = typename std::remove_reference_t<decltype(active)>::element_type;
        other.reset();
        if (!active) {
          progress_phase("workspace_allocation");
          active = std::make_unique<MGCG>(*state.poisson, data.icellflag_initial);
        }
        timings.workspace_seconds = now() - allocation_started;
        progress_phase("projection");
        solver::MGCGConfig cfg;
        cfg.tolerance = tolerance;
        cfg.max_iterations = options.max_iterations;
        cfg.stop_rule = options.stop_rule == "velocity" ? solver::StopRule::VelocityEstimate
          : options.stop_rule == "fixed" ? solver::StopRule::FixedSweeps : solver::StopRule::LegacyTolerance;
        cfg.reference_speed = condition.speed;
        cfg.velocity_tolerance = options.velocity_tolerance;
        // Plane solves (comfort workers) keep only the MGCG hierarchy between conditions.
        cfg.release_iterates = extract_layer >= 0;
        solver::MassDiagnostics mass;
        const auto rep = active->solve(
            solver::ConditionInputs(data), cfg,
            face_dest,
            solver::CenteredDestination{result.velocity, result.cell_flags},
            &mass, &completed_sweeps_, centered_layers);
        timings.rhs_seconds = rep.rhs_seconds;
        timings.sweeps_seconds = rep.sweeps_seconds;
        timings.finalization_seconds = rep.finalization_seconds;
        add_tall_turbulence();
        std::vector<float>().swap(data.tallBuildingWeight);
        if (rep.estimate)
          result.stop_estimate = stop_estimate_data(*rep.estimate, options.stop_rule, rep.termination);
        stage_progress("projection");
        state.refresh_memory();
        result.divergence = {mass.interior_max, mass.interior_rms, mass.top_band_max, mass.cells, mass.top_band_cells};
        capture("projection", true);
        if (trace_recorder) trace_recorder->frame("projection", -1, true);
        return rep.diagnostics;
      };
      diagnostics = options.precision == "float64"
          ? run_mgcg(state.mgcg_precision_solver, state.mgcg_solver)
          : run_mgcg(state.mgcg_solver, state.mgcg_precision_solver);
    } else {
      state.mgcg_solver.reset();
      state.mgcg_precision_solver.reset();
      const float relaxation=solver_relaxation(options,short_side_cells);
      // Keep one workspace of the requested precision; reuse it while its settings match.
      const auto solve_with=[&](auto &active, auto &other) {
        using Workspace=typename std::remove_reference_t<decltype(active)>::element_type;
        other.reset();
        if (!active || state.tolerance != tolerance || state.relaxation!=relaxation) {
          progress_phase("workspace_release");
          active.reset();
          progress_phase("workspace_allocation");
          active = std::make_unique<Workspace>(*state.poisson,tolerance,solver::default_order(),relaxation);
        }
        timings.workspace_seconds = now()-allocation_started;
        return run(*active);
      };
      diagnostics = options.precision == "float64" ? solve_with(state.precision_solver, state.solver)
                                                   : solve_with(state.solver, state.precision_solver);
      state.tolerance = tolerance;
      state.relaxation = relaxation;
    }
  }

  if(!controller)timings.solve_seconds=steady_now()-native_started;
  phase_started = now();
  progress_phase("postprocessing");
  if (state.turbulence) {
    if (trace_recorder) {
      struct ObserverScope {
        TURBGeneralData &turb;
        ~ObserverScope(){turb.stress_observer={};turb.production_observer={};turb.orientation_observer={};}
      } observer_scope{*state.turbulence};
      state.turbulence->stress_observer=[&](int stage,int cell,const std::array<float,6> &values) {
        trace_recorder->stress(stage,cell,values);
      };
      state.turbulence->production_observer=[&](int cell,float viscosity,float uncapped) {
        trace_recorder->production(cell,viscosity,uncapped);
      };
      state.turbulence->orientation_observer=[&](int cell,double c,double s) {
        trace_recorder->orientation(cell,c,s);
      };
      state.turbulence->run();
      trace_recorder->properties(*state.turbulence);
      result.turbulence = turbulence_fields(*state.turbulence, state.grid);
    } else if (extract_layer >= 0) {
      auto [primary, local] = run_turbulence_layer(*state.turbulence, state.grid, extract_layer, also_local_turb);
      result.turbulence = std::move(primary);
      result.local_turbulence = std::move(local);
      // The volume faces served only this layer; the next condition writes them again.
      std::vector<float>().swap(data.u);
      std::vector<float>().swap(data.v);
      std::vector<float>().swap(data.w);
    } else {
      result.turbulence = run_turbulence(*state.turbulence, state.grid);
    }
  }
  state.refresh_memory();
  result.nx = state.grid.nx;
  result.ny = state.grid.ny;
  result.nz = state.grid.nz;
  result.extracted_layer = extract_layer;
  result.x = data.domain.x;
  result.y = data.domain.y;
  result.z.assign(data.domain.z.begin() + 1, data.domain.z.end());
  result.z_faces.assign(data.domain.z_face.begin() + 1, data.domain.z_face.end());
  result.building_count = state.inputs.buildings.size();
  result.iterations = diagnostics.iterations;
  result.max_lagrange_multiplier_change = diagnostics.max_lagrange_multiplier_change;
  result.tolerance = diagnostics.tolerance;
  // The velocity rule converges on its estimate (or at the rounding floor); the
  // native diagnostics keep the multiplier-change meaning for control records.
  result.converged = options.stop_rule == "velocity"
    ? result.stop_estimate && (result.stop_estimate->termination == "velocity_estimate"
                               || result.stop_estimate->termination == "precision_floor"
                               || result.stop_estimate->termination == "exact_solution")
    : diagnostics.converged;
  result.precision = options.precision;
  timings.postprocessing_seconds = now()-phase_started;
  if (controller) {
    controller->finish_output();
    result.timings=controller->record.timings;
    result.control = std::move(controller->record);
  } else {
    timings.native_total_seconds=steady_now()-native_started;
    result.timings=timings;
  }
  scope.success = true;
  progress_scope.finish();
  return result;
}
}
