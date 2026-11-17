#include "building_fixtures.h"
#include "wind_runner.h"
#include "util/QESLog.h"
#include "fixture.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <thread>

using namespace dtcc_qes;

static void require(bool condition, const char *message)
{
  if (!condition) throw std::runtime_error(message);
}

template<typename Error, typename Operation>
static void rejects(Operation operation)
{
  try { operation(); }
  catch (const Error &) { return; }
  throw std::runtime_error("Expected runner exception was not thrown");
}

static BuildingArrays building()
{
  return test_fixture::polygon(fixture::vertices, fixture::height, fixture::base_height);
}

static void condition_state(GridConfig grid, ModelSettings model, const BuildingArrays &geometry)
{
  model.rooftop_flag = 2;
  Messages messages;
  WindRunner reused;
  reused.prepare(grid, model, geometry, messages);
  SolverOptions options;
  options.max_iterations = 12;
  for (const auto *precision : {"float32", "float64", "float32"}) {
    options.precision = precision;
    for (double direction : {270., 45., 33., 300., 225., 45.}) {
      WindCondition condition{5., direction, 10.};
      WindRunner fresh;
      fresh.prepare(grid, model, geometry, messages);
      const auto expected = fresh.solve(condition, options, messages);
      const auto actual = reused.solve(condition, options, messages);
      require(actual.velocity == expected.velocity && actual.cell_flags == expected.cell_flags
              && actual.iterations == expected.iterations && actual.converged == expected.converged
              && actual.max_lagrange_multiplier_change == expected.max_lagrange_multiplier_change
              && actual.divergence.interior_max == expected.divergence.interior_max
              && actual.divergence.interior_rms == expected.divergence.interior_rms
              && actual.divergence.top_band_max == expected.divergence.top_band_max,
              "Reused condition or precision switch differs from a fresh runner");
    }
  }
  // A finite extreme inflow injects overflow into the real float32 iteration.
  // Independent models are disabled so this failure is in the solver itself.
  model.rooftop_flag = model.upwind_cavity_flag = model.street_canyon_flag = 0;
  model.sidewall_flag = model.wake_flag = 0;
  reused.prepare(grid, model, geometry, messages);
  options.precision = "float32";
  options.max_iterations = 500;
  WindCondition extreme{1e38, 270., 10.};
  rejects<qes::RuntimeError>([&] { reused.solve(extreme, options, messages); });
  for (const auto *precision : {"float32", "float64"}) {
    options.precision = precision;
    options.max_iterations = 12;
    WindCondition normal{5., 45., 10.};
    WindRunner fresh;
    fresh.prepare(grid, model, geometry, messages);
    const auto expected = fresh.solve(normal, options, messages);
    const auto actual = reused.solve(normal, options, messages);
    require(actual.velocity == expected.velocity && actual.cell_flags == expected.cell_flags
            && actual.max_lagrange_multiplier_change == expected.max_lagrange_multiplier_change,
            "Numerical failure or precision switch poisoned the next solve");
  }
}

#include "canyon_runner_checks.h"

static void geometry_mixing_length(GridConfig grid, ModelSettings model)
{
  MixingLengthData retained;
  Messages messages;
  {
    WindRunner runner;
    rejects<std::runtime_error>([&] { runner.mixing_length(0, messages); });
    runner.prepare(grid, model, test_fixture::empty_buildings(), messages);
    rejects<std::invalid_argument>([&] { runner.mixing_length(2, messages); });
    for (int method : {0, 1, 0}) {
      retained = runner.mixing_length(method, messages);
      require(!retained.reused, "Changed method reused stale distances");
      const auto again = runner.mixing_length(method, messages);
      require(again.reused && again.computation_seconds == 0 && again.values == retained.values,
              "Geometry cache missed or changed values");
      require(retained.values.size() == std::size_t(grid.nx)*grid.ny*grid.nz,
              "Geometry export omitted physical cells or included ghosts");
      require(retained.z_faces.size() == std::size_t(grid.nz)+1 && retained.z_faces.front() == 0,
              "Geometry export has invalid vertical faces");
      for (int k = 0; k < grid.nz; ++k)
        for (int j = 0; j < grid.ny; ++j)
          for (int i = 0; i < grid.nx; ++i) {
            const auto c = (std::size_t(k)*grid.ny+j)*grid.nx+i;
            require(retained.fluid[c] && retained.values[c] == 0.4f*retained.z[k],
                    "Empty-domain geometry length disagrees with height oracle");
          }
    }
    auto invalid = grid;
    invalid.nx = 0;
    rejects<std::invalid_argument>([&] { runner.prepare(invalid, model, building(), messages); });
    require(runner.mixing_length(0, messages).reused, "Failed preparation discarded geometry cache");
    runner.prepare(grid, model, building(), messages);
    require(!runner.mixing_length(0, messages).reused, "New preparation retained old geometry cache");
  }
  require(retained.values.back() > 0, "Geometry output did not survive runner destruction");
}

int main()
{
  canyon_runner_checks();
  GridConfig grid;
  grid.nx = fixture::nx; grid.ny = fixture::ny; grid.nz = fixture::nz;
  grid.cell_size = fixture::cell_size;
  ModelSettings model;
  model.sensor_x = fixture::sensor_x; model.sensor_y = fixture::sensor_y;
  model.roughness_length = fixture::roughness;
  WindCondition condition;
  condition.speed = fixture::speed; condition.direction = fixture::direction;
  condition.reference_height = fixture::reference_height;
  SolverOptions options;
  options.tolerance = fixture::tolerance; options.max_iterations = fixture::max_iterations;
  const auto geometry = building();
  geometry_mixing_length(grid, model);
  condition_state(grid, model, geometry);
  WindData retained;
  for (int repeat = 0; repeat < 12; ++repeat) {
    WindRunner runner;
    Messages messages;
    rejects<std::runtime_error>([&] { runner.solve(condition, options, messages); });
    runner.prepare(grid, model, geometry, messages);
    require(!messages.empty(), "QES diagnostics were not buffered");
    retained = runner.solve(condition, options, messages);
    require(retained.converged, "Runner building solve did not converge");
    require(retained.velocity.size() == std::size_t(grid.nx) * grid.ny * grid.nz * 3,
            "Runner returned ghost cells");
    auto bad = geometry;
    bad.offsets = {0, -1};
    rejects<std::invalid_argument>([&] { runner.prepare(grid, model, bad, messages); });
    bad.offsets = {0, 1, 5};
    bad.heights = {8, 8}; bad.base_heights = {0, 0}; bad.ids = {0, 1};
    rejects<std::invalid_argument>([&] { runner.prepare(grid, model, bad, messages); });
    bad = geometry; bad.vertices.pop_back();
    rejects<std::invalid_argument>([&] { runner.prepare(grid, model, bad, messages); });
    auto wind = condition; wind.reference_height = 1e-100;
    rejects<std::invalid_argument>([&] { runner.solve(wind, options, messages); });
    wind = condition; wind.reference_height = 1e-20;
    rejects<std::invalid_argument>([&] { runner.solve(wind, options, messages); });
    auto solver = options; solver.tolerance = 1e-12;
    rejects<std::invalid_argument>([&] { runner.solve(condition, solver, messages); });
    solver = options; solver.max_iterations = 1;
    require(!runner.solve(condition, solver, messages).converged, "Missing non-convergence status");
    require(runner.solve(condition, options, messages).velocity == retained.velocity,
            "Failed preparation or repeated solve changed prepared state");
    runner.prepare(grid, model, test_fixture::empty_buildings(), messages);
    require(runner.solve(condition, options, messages).building_count == 0, "Repreparation retained buildings");
  }
  for (const auto value : retained.velocity)
    require(std::isfinite(value), "Returned data did not survive runner destruction");

  // Shared and separate runners both use the same process-wide mutex.
  WindRunner shared;
  Messages prepare_messages;
  shared.prepare(grid, model, geometry, prepare_messages);
  std::exception_ptr failures[4];
  std::thread workers[4];
  for (int i = 0; i < 4; ++i)
    workers[i] = std::thread([&, i] {
      try {
        Messages messages;
        WindRunner local;
        auto &runner = i % 2 ? local : shared;
        if (i % 2) runner.prepare(grid, model, geometry, messages);
        require(runner.solve(condition, options, messages).velocity == retained.velocity,
                "Concurrent run changed numerical output");
      } catch (...) { failures[i] = std::current_exception(); }
    });
  for (auto &worker : workers) worker.join();
  for (const auto &failure : failures) if (failure) std::rethrow_exception(failure);

  Messages messages;
  {
    const std::lock_guard<std::mutex> lock(native_mutex());
    const BufferedLogSink sink(messages);
    qes::log::info() << "native info";
    qes::log::debug() << "native debug";
    qes::log::warning() << "native warning";
    qes::log::error() << "native error";
  }
  qes::log::warning() << "must be discarded after sink restoration";
  require(messages.size() == 3, "Buffered sink duplicated errors or failed to restore");
  require(messages[0].level == LogMessage::Level::debug
          && messages[2].level == LogMessage::Level::warning, "Buffered message levels differ");
}
