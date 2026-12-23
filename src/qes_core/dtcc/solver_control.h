// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include "api/control_types.h"
#include "monitor.h"
#include <algorithm>
#include <functional>
#include <memory>

namespace dtcc_qes {
// Native-only test clock. Python callbacks are never accepted or invoked.
using MonotonicClock = std::function<double()>;
class SolverController {
public:
  explicit SolverController(const SolverControl &,MonotonicClock = {});
  ControlRecord record;
  // Native-only model observer; never called through Python.
  std::function<void(MonitorCheckpoint &)> checkpoint_observer;
  double now() const;
  double elapsed() const {return now()-started_;}
  bool check(const char *phase,int completed = 0);
  void finish_output();
  template<class Real> void run(solver::SolverState<Real> &state, std::atomic<int> *completed_checkpoint = nullptr) {
    if (!check("before_monitor_compile")) return;
    auto started = now();
    monitor_ = std::make_unique<Monitor>(state,record.effective_monitor);
    record.monitor_bytes = monitor_->allocated_bytes();
    for (const auto &r : monitor_->regions())
      record.regions.push_back({r.name,{r.bounds.i_first,r.bounds.i_last,r.bounds.j_first,r.bounds.j_last,
        r.bounds.k_first,r.bounds.k_last},r.excluded_lateral_cells,r.excluded_highest_cells});
    record.timings.monitoring_seconds += now()-started;
    check("after_monitor_compile");
    capture(state,completed_checkpoint);
    check("after_initial_checkpoint");
    while (state.termination() == solver::Termination::None) {
      const int before = state.diagnostics().iterations;
      if (!check("before_sweep",before)) break;
      const int interval = record.requested.residual_interval;
      int batch = 1;
      if (!synthetic_clock_) {
        const int rem_cp = record.requested.checkpoint_interval - (before % record.requested.checkpoint_interval);
        int max_batch = 25;
        if (before == 0 && record.requested.max_solve_seconds < 2.0) {
          max_batch = 1;
        } else if (before > 0 && record.timings.sweeps_seconds > 0.0) {
          const double sweep_s = record.timings.sweeps_seconds / double(before);
          const double remaining_s = std::max(0.0, record.requested.max_solve_seconds - (last_time_ - started_));
          max_batch = std::clamp(int(remaining_s / (4.0 * sweep_s)), 1, 25);
        }
        batch = std::min(rem_cp, max_batch);
        if (interval > 0) {
          const int rem_res = interval - (before % interval);
          if (rem_res == 1) batch = 1;
          else batch = std::min(batch, rem_res - 1);
        }
      }
      started = now();
      state.advance(batch, interval > 0 && (before + batch) % interval == 0);
      record.timings.sweeps_seconds += now()-started;
      const auto diagnostics = state.diagnostics();
      record.iterations = diagnostics.iterations;
      record.legacy_tolerance_satisfied = diagnostics.converged;
      if (!check("after_sweep",record.iterations)) break;
      if (record.iterations%record.requested.checkpoint_interval == 0 || state.termination() != solver::Termination::None) {
        if (!check("before_checkpoint",record.iterations)) break;
        capture(state,completed_checkpoint);
        if (!check("after_checkpoint",record.iterations)) break;
      }
    }
    if (record.termination_reason.empty()) {
      const auto termination = state.termination();
      record.termination_reason = termination == solver::Termination::VelocityEstimate ? "velocity_estimate"
        : termination == solver::Termination::PrecisionFloor ? "precision_floor"
        : termination == solver::Termination::Exact ? "exact_solution"
        : termination == solver::Termination::FixedBudget ? "fixed_work"
        : state.diagnostics().converged ? "legacy_tolerance" : "iteration_limit";
      record.phase = "completed";
      check("before_finalization",record.iterations);
    }
    save_history();
  }
private:
  MonotonicClock clock_;
  bool synthetic_clock_ = false;
  double started_ = 0, last_time_ = 0;
  std::unique_ptr<Monitor> monitor_;
  void save_history();
  template<class Real> void capture(const solver::SolverState<Real> &state, std::atomic<int> *completed_checkpoint) {
    const double started = now();
    const auto &checkpoint=monitor_->capture(state,started-started_);
    if (checkpoint_observer) monitor_->augment_latest(checkpoint_observer);
    record.timings.monitoring_seconds += now()-started;
    ++record.checkpoint_count;
    if (completed_checkpoint) completed_checkpoint->store(checkpoint.iteration,std::memory_order_relaxed);
  }
};
}
