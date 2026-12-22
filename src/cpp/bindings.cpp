// SPDX-License-Identifier: GPL-3.0-only
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/unique_ptr.h>
#include <nanobind/stl/vector.h>
#include "build_info.h"
#include "wind_runner.h"
#include "preflight.h"
#include "turbulence_reference.h"
#include "control_bindings.h"
#include "wake_model.h"
#include "postprocess.h"
#include <chrono>
#include <cstring>
#include <exception>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace nb = nanobind;
using namespace nb::literals;
using namespace dtcc_qes;

namespace {
using Vertices = nb::ndarray<nb::numpy, const double, nb::shape<-1, 2>, nb::c_contig, nb::device::cpu>;
using Floats = nb::ndarray<nb::numpy, const double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using Integers = nb::ndarray<nb::numpy, const std::int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

nb::dict resource_record() {
  const auto usage=resource_usage();
  nb::dict out;
  const char *names[]={"wind_grid","poisson_operator","solver_workspace"};
  for (std::size_t i=0;i<usage.categories.size();++i) {
    const auto &c=usage.categories[i]; nb::dict value;
    value["objects"]=c.objects; value["bytes"]=c.bytes;
    value["peak_objects"]=c.peak_objects; value["peak_bytes"]=c.peak_bytes;
    out[names[i]]=value;
  }
  out["scope"]="process live ownership; selected wind-grid vector capacities, Poisson storage and solver buffers; excludes geometry, coordinate arrays, separate turbulence storage, returned arrays and construction temporaries";
  return out;
}
nb::dict progress_record(const WindRunner &runner) {
  const auto p=runner.progress(); nb::dict out;
  out["operation_id"]=p.operation_id; out["revision"]=p.revision;
  out["operation"]=p.operation; out["phase"]=p.phase;
  out["last_completed_stage"]=p.last_completed_stage;
  out["completed_sweeps"]=p.completed_sweeps; out["last_checkpoint"]=p.last_checkpoint;
  out["elapsed_seconds"]=p.started_at?p.observed_at-p.started_at:0.;
  out["phase_seconds"]=p.phase_started_at?p.observed_at-p.phase_started_at:0.;
  out["finished"]=p.finished; out["resources"]=resource_record();
  return out;
}

template<typename Array>
auto copy_input(const Array &array)
{
  using T = std::remove_const_t<typename Array::Scalar>;
  std::vector<T> values(array.size());
  if (!values.empty()) std::memcpy(values.data(), array.data(), values.size() * sizeof(T));
  return values;
}

template<typename Operation>
auto native_call(Operation operation)
{
  using Result = decltype(operation(std::declval<Messages &>()));
  Result result;
  Messages messages;
  std::exception_ptr failure;
  {
    // Release before waiting on the native mutex, and unlock that mutex before
    // reacquiring the GIL. The native handler only touches C++ memory.
    nb::gil_scoped_release release;
    try { result = operation(messages); }
    catch (...) { failure = std::current_exception(); }
  }
  try {
    nb::list buffered;
    for (const auto &message : messages)
      buffered.append(nb::make_tuple(message.level == LogMessage::Level::warning ? 30 : 10, message.text.c_str()));
    if (!buffered.empty())
      nb::module_::import_("dtcc_qes._logging").attr("_forward_native_messages")(buffered);
  } catch (nb::python_error &error) {
    if (!failure) throw;
    // A user logging handler must not obscure a native input/solver exception.
    error.restore();
    PyErr_Clear();
  }
  if (failure) std::rethrow_exception(failure);
  return result;
}

template<typename T>
nb::object owned_array(std::vector<T> &&values, const nb::tuple &shape, const char *dtype)
{
  if (values.empty())
    return nb::module_::import_("numpy").attr("empty")(shape, "dtype"_a = dtype);
  auto *owner = new std::vector<T>(std::move(values));
  nb::capsule deleter(owner, [](void *p) noexcept { delete static_cast<std::vector<T> *>(p); });
  std::vector<std::size_t> dims;
  dims.reserve(shape.size());
  for (nb::handle item : shape) dims.push_back(nb::cast<std::size_t>(item));
  nb::ndarray<nb::numpy, T, nb::c_contig, nb::device::cpu> array(
      owner->data(), dims.size(), dims.data(), deleter);
  return array.cast();
}

nb::dict turbulence_dict(TurbulenceData &&t, int out_nz, int ny, int nx)
{
  const auto shape = nb::make_tuple(out_nz, ny, nx);
  nb::dict fields;
  fields["stress"] = owned_array(std::move(t.stress), nb::make_tuple(out_nz, ny, nx, 6), "float32");
  fields["tke"] = owned_array(std::move(t.tke), shape, "float32");
  fields["co_eps"] = owned_array(std::move(t.co_eps), shape, "float32");
  fields["mixing_length"] = owned_array(std::move(t.mixing_length), shape, "float32");
  fields["state"] = owned_array(std::move(t.state), shape, "uint8");
  fields["stress_valid"] = owned_array(std::move(t.stress_valid), shape, "uint8");
  fields["friction_velocity"] = t.friction_velocity;
  fields["reference_speed"] = t.reference_speed;
  fields["reference_height"] = t.reference_height;
  const auto &sampling = t.reference_sampling;
  nb::dict support;
  support["lower_index"] = sampling.lower; support["upper_index"] = sampling.upper;
  support["lower_height"] = sampling.lower_height; support["upper_height"] = sampling.upper_height;
  support["lower_weight"] = 1-sampling.upper_weight; support["upper_weight"] = sampling.upper_weight;
  support["valid_columns"] = sampling.valid_columns; support["excluded_columns"] = sampling.excluded_columns;
  support["mean_speed_float64"] = sampling.mean_speed;
  fields["reference_sampling"] = support;
  fields["roughness_length"] = t.roughness_length;
  fields["displacement_height"] = t.displacement_height;
  fields["upper_bound"] = t.upper_bound;
  fields["computed_cells"] = t.computed_cells;
  fields["capped_cells"] = t.capped_cells;
  fields["spectral_limited_cells"] = t.spectral_limited_cells;
  fields["energy_capped_cells"] = t.energy_capped_cells;
  fields["invalid_stress_cells"] = t.invalid_stress_cells;
  fields["rotation_fallback_columns"] = t.rotation_fallback_columns;
  fields["ambient_floor_cells"] = t.ambient_floor_cells;
  fields["mixing_length_bound"] = t.mixing_length_bound;
  return fields;
}

nb::dict python_result(WindData &&data)
{
  const auto transfer_started = std::chrono::steady_clock::now();
  const int out_nz = data.extracted_layer >= 0 ? 1 : data.nz;
  nb::dict result;
  result["x"] = owned_array(std::move(data.x), nb::make_tuple(data.nx), "float32");
  result["y"] = owned_array(std::move(data.y), nb::make_tuple(data.ny), "float32");
  result["z"] = owned_array(std::move(data.z), nb::make_tuple(data.nz), "float32");
  result["z_faces"] = owned_array(std::move(data.z_faces), nb::make_tuple(data.nz + 1), "float32");
  result["velocity"] = owned_array(std::move(data.velocity), nb::make_tuple(out_nz, data.ny, data.nx, 3), "float32");
  result["cell_flags"] = owned_array(std::move(data.cell_flags), nb::make_tuple(out_nz, data.ny, data.nx), "int32");
  if (data.extracted_layer >= 0) result["extracted_layer"] = data.extracted_layer;
  nb::dict diagnostics;
  diagnostics["iterations"] = data.iterations;
  diagnostics["max_lagrange_multiplier_change"] = data.max_lagrange_multiplier_change;
  diagnostics["tolerance"] = data.tolerance;
  diagnostics["converged"] = data.converged;
  diagnostics["precision"] = data.precision;
  const auto &div = data.divergence;
  diagnostics["max_divergence"] = div.cells ? nb::cast(div.interior_max) : nb::none();
  diagnostics["rms_divergence"] = div.cells ? nb::cast(div.interior_rms) : nb::none();
  diagnostics["top_band_max_divergence"] = div.top_band_cells ? nb::cast(div.top_band_max) : nb::none();
  diagnostics["divergence_cell_count"] = div.cells;
  diagnostics["top_band_cell_count"] = div.top_band_cells;
  result["diagnostics"] = diagnostics;
  result["building_count"] = data.building_count;
  if (data.relaxation) result["relaxation"] = *data.relaxation;
  if (data.stop_estimate) {
    const auto &s = *data.stop_estimate;
    // JSON-safe: values not yet available (NaN/inf) become None.
    const auto values = [](const std::vector<double> &x) {
      nb::list out;
      for (double v : x) out.append(std::isfinite(v) ? nb::cast(v) : nb::none());
      return out;
    };
    nb::dict out;
    out["rule"] = s.rule; out["termination"] = s.termination;
    out["tolerance"] = s.tolerance; out["reference_speed"] = s.reference_speed;
    out["safety_factor"] = s.safety_factor; out["contraction_limit"] = s.contraction_limit;
    out["floor_factor"] = s.floor_factor; out["first_counted_check"] = s.first_counted_check;
    out["interval"] = s.interval; out["checks"] = s.checks; out["history_truncated"] = s.history_truncated;
    out["stagnation_checks"] = s.stagnation_checks;
    out["stagnation_floor_factor"] = s.stagnation_floor_factor;
    out["floor_trigger"] = s.floor_trigger.empty() ? nb::none() : nb::cast(s.floor_trigger);
    out["iterations"] = nb::cast(s.iterations);
    out["change"] = values(s.change); out["contraction"] = values(s.contraction);
    out["estimate"] = values(s.estimate); out["floor"] = values(s.floor);
    result["stop_estimate"] = out;
  }
  if (data.experiment) {
    auto &e = *data.experiment;
    const std::size_t canyon_w_size = e.canyon_initial_w.size();
    const std::size_t roof_trace_rows = e.canyon_roof_trace.size() / 13;
    const std::size_t stage_count = e.stages.size();
    nb::dict out;
    out["canyon_model"]=canyon_model_name(e.canyon_model);
    out["canyon_schema"]=canyon_schema;
    out["canyon_roof_protection_revision"]=canyon_roof_protection_revision;
    out["canyon_voxel_roof_changes"]=e.canyon_voxel_roof_changes;
    out["canyon_spec_sha256"]=e.canyon_model==CanyonModel::JoinedV1 ? canyon_join_spec_sha256 : "";
    out["canyon_qualification"]="unqualified research; explicit legacy solver control";
    nb::dict fallback;
    for(std::size_t i=0;i<e.canyon_fallback_reasons.size();++i)
      fallback[nb::str(e.canyon_fallback_reasons[i].c_str())]=e.canyon_fallback_counts[i];
    out["canyon_fallback_reasons"]=fallback;
    out["canyon_initial_w"]=owned_array(std::move(e.canyon_initial_w),nb::make_tuple(canyon_w_size),"float32");
    out["canyon_roof_trace_columns"]=std::vector<std::string>{"kind","component","native_face","building_index","local_x","local_y","z","physical_roof","voxel_roof","before","after","grid_x","grid_y"};
    out["canyon_roof_trace"]=owned_array(std::move(e.canyon_roof_trace),nb::make_tuple(roof_trace_rows,13),"float64");
    out["canyon_core_u"]=e.canyon_core_u;
    out["canyon_core_v"]=e.canyon_core_v;
    out["canyon_core_w"]=e.canyon_core_w;
    out["canyon_roof_skipped"]=e.canyon_roof_skipped;
    out["canyon_changed_faces"]=e.canyon_changed_faces;
    out["canyon_roof_changes"]=e.canyon_roof_changes;
    out["canyon_audit_zones"]=e.canyon_audit_zones;
    out["canyon_W_changes"]=e.canyon_W_changes;
    out["canyon_qualified"]=e.canyon_qualified;
    out["canyon_fallback"]=e.canyon_fallback;
    out["canyon_writes"]=e.canyon_writes;
    out["stages"] = e.stages;
    out["actual_threads"] = e.actual_threads;
    out["mass"] = e.mass;
    out["stage_velocity"]=owned_array(std::move(e.stage_velocity),nb::make_tuple(stage_count,e.sample_count,3),"float32");
    out["stage_flags"]=owned_array(std::move(e.stage_flags),nb::make_tuple(stage_count,e.sample_count),"int32");
    result["experiment"]=out;
  }
  if(data.trace) {
    auto &t=*data.trace;nb::dict trace;
    const std::size_t cell_count = t.cells.size();
    const std::size_t tensor_cell_count = t.tensor_cells.size();
    const std::size_t building_rows = t.buildings.size() / 11;
    const std::size_t canyon_event_count = t.canyon_events.size();
    trace["schema"]="read-only-construction-trace-v2";
    trace["cells"]=t.cells;trace["tensor_cells"]=t.tensor_cells;
    trace["cell_coordinates"]=owned_array(std::move(t.cell_coordinates),nb::make_tuple(cell_count,3),"float32");
    trace["tensor_coordinates"]=owned_array(std::move(t.tensor_coordinates),nb::make_tuple(tensor_cell_count,3),"float32");
    trace["tensor_stages"]=std::vector<std::string>{"pre_anisotropy","post_anisotropy","post_bound"};
    trace["tensors"]=owned_array(std::move(t.tensors),nb::make_tuple(3,tensor_cell_count,6),"float32");
    trace["tensor_found"]=owned_array(std::move(t.found),nb::make_tuple(3,tensor_cell_count),"uint8");
    trace["property_columns"]=std::vector<std::string>{"dudx","dudy","dudz","dvdx","dvdy","dvdz","dwdx","dwdy","dwdz",
      "mixing_length","viscosity","internal_k","uncapped_k","bound"};
    trace["properties"]=owned_array(std::move(t.properties),nb::make_tuple(tensor_cell_count,14),"float32");
    trace["uncapped_constitutive_reconstruction"]=owned_array(std::move(t.uncapped_constitutive),nb::make_tuple(tensor_cell_count,6),"float32");
    trace["tensor_flags"]=t.tensor_flags;trace["wall_flags"]=t.wall_flags;
    trace["neighbour_flags"]=owned_array(std::move(t.neighbour_flags),nb::make_tuple(tensor_cell_count,6),"int32");
    trace["building_columns"]=std::vector<std::string>{"native_index","source_integer_id","centroid_x","centroid_y","centroid_i","centroid_j",
      "xmin","ymin","xmax","ymax","height"};
    trace["buildings"]=owned_array(std::move(t.buildings),nb::make_tuple(building_rows,11),"float64");
    trace["orientation_columns"]=std::vector<std::string>{"cosine","sine","sigUConst","sigVConst","sigWConst"};
    trace["orientations"]=owned_array(std::move(t.orientations),nb::make_tuple(tensor_cell_count,5),"float64");
    trace["canyon_events"]=t.canyon_events;trace["canyon_actors"]=t.canyon_actors;
    trace["canyon_values"]=owned_array(std::move(t.canyon_values),nb::make_tuple(canyon_event_count,16),"float64");
    nb::list frames;
    for(auto &frame:t.frames) {
      nb::dict row;row["stage"]=frame.stage;row["building"]=frame.building;
      row["faces"]=owned_array(std::move(frame.faces),nb::make_tuple(cell_count,6),"float32");
      row["flags"]=frame.flags;frames.append(row);
    }
    trace["frames"]=frames;result["trace"]=trace;
  }
  if (data.canyon_circulation) {
    const auto &c = *data.canyon_circulation;
    nb::dict circulation;
    circulation["loops"] = c.loops; circulation["limited"] = c.limited; circulation["cells"] = c.cells;
    circulation["horizontal_faces"] = c.horizontal_faces; circulation["vertical_faces"] = c.vertical_faces;
    circulation["vertical_above_2"] = c.vertical_above_2;
    circulation["max_divergence"] = c.max_divergence; circulation["rms_divergence"] = c.rms_divergence;
    circulation["peak_horizontal"] = c.peak_horizontal; circulation["rms_horizontal"] = c.rms_horizontal;
    circulation["peak_vertical"] = c.peak_vertical; circulation["p99_vertical"] = c.p99_vertical;
    circulation["p999_vertical"] = c.p999_vertical;
    circulation["filter_seconds"] = c.filter_seconds; circulation["limit_seconds"] = c.limit_seconds;
    circulation["accumulate_seconds"] = c.accumulate_seconds;
    result["canyon_circulation"] = circulation;
  }
  if (data.wake) {
    // Wake code 3, or wake code 2 with tall_buildings=1; absent otherwise.
    const auto shape = nb::make_tuple(out_nz, data.ny, data.nx);
    result["wake_deficit"] = owned_array(std::move(data.wake->deficit), shape, "float32");
    result["wake_tke"] = owned_array(std::move(data.wake->tke), shape, "float32");
  }
  result["turbulence"] = nb::none();
  if (data.turbulence) {
    result["turbulence"] = turbulence_dict(std::move(*data.turbulence), out_nz, data.ny, data.nx);
  }
  if (data.local_turbulence) {
    result["local_turbulence"] = turbulence_dict(std::move(*data.local_turbulence), out_nz, data.ny, data.nx);
  }
  if (data.control) {
    auto control = control_binding::encode(*data.control);
    auto timings = nb::cast<nb::dict>(control["timings"]);
    timings["output_transfer_seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now()-transfer_started).count();
    result["control"] = control;
    result["timings"] = timings;
  } else {
    auto timings=control_binding::encode(data.timings);
    timings["output_transfer_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-transfer_started).count();
    result["timings"]=timings;
  }
  nb::module_::import_("dtcc_qes._logging").attr("_log_solve")(result);
  return result;
}
nb::dict transfer_result(WindRunner &runner, WindData &&data) {
  const auto op_id = data.operation_id;
  runner.output_transfer(op_id,false);
  try {
    auto value=python_result(std::move(data));
    runner.output_transfer(op_id,true);
    return value;
  } catch (...) { runner.output_transfer(op_id,false,true); throw; }
}
// Raise dtcc_qes.solver_control.<name>(record) for a native control failure.
[[noreturn]] void raise_control_error(const char *name, const ControlRecord &record) {
  auto cls=nb::module_::import_("dtcc_qes.solver_control").attr(name);
  auto error=cls(control_binding::encode(record));
  PyErr_SetObject(cls.ptr(),error.ptr());throw nb::python_error();
}
}

NB_MODULE(_qes, m)
{
#ifdef DTCC_QES_DISTRIBUTABLE_BUILD
  nanobind::set_leak_warnings(false);
#endif
  m.doc() = "Private, serialized in-memory QES wind runner";
  m.attr("qes_version") = dtcc_qes::qes_version();
  m.attr("qes_revision") = dtcc_qes::qes_revision();
  m.attr("io_enabled") = false;
  m.attr("openmp_enabled") = dtcc_qes::openmp_enabled();
  m.attr("cpu_backend") = dtcc_qes::cpu_backend();
  {
    using W = dtcc_qes::SpreadingWakeModel;
    nb::dict wake;
    wake["spread"] = W::spread; wake["edge_offset"] = W::bubble; wake["edge_length"] = W::bubble_length;
    wake["turbulence"] = W::turbulence; wake["reach_cut"] = W::reach_cut; wake["taper_start"] = W::taper_start;
    wake["skip"] = W::skip; wake["layer_cut"] = W::layer_cut;
    m.attr("spreading_wake_constants") = wake;
  }
  m.attr("cpu_sweep_order") = dtcc_qes::cpu_sweep_order();
  m.attr("fp_contract") = dtcc_qes::fp_contract();
  m.attr("solver_policy_revision") = dtcc_qes::solver_policy_revision();
  m.attr("solver_policy_build_supported") = dtcc_qes::solver_policy_build_supported();
  m.attr("compiler_id") = DTCC_QES_COMPILER_ID;
  m.attr("compiler_version") = DTCC_QES_COMPILER_VERSION;
  m.attr("build_type") = DTCC_QES_BUILD_TYPE;
  m.attr("legacy_method_id") = legacy_method_id;
  m.attr("pedestrian_method_id") = pedestrian_method_id;
  m.def("_sor_method_id", &sor_method_id, "relaxation"_a);
  m.def("_grid_relaxation", &grid_relaxation, "short_side_cells"_a);
  m.def("_core_grid_shape", &dtcc_qes::core_grid_shape);
  m.def("_resource_usage", &resource_record);
  m.def("_reset_resource_peaks", &reset_resource_peaks);

  nb::class_<GridConfig>(m, "GridConfig")
    .def(nb::init<>())
    .def_rw("nx", &GridConfig::nx).def_rw("ny", &GridConfig::ny).def_rw("nz", &GridConfig::nz)
    .def_rw("cell_size", &GridConfig::cell_size).def_rw("max_cells", &GridConfig::max_cells);
  nb::class_<ModelSettings>(m, "ModelSettings")
    .def(nb::init<>())
    .def_rw("roughness_length", &ModelSettings::roughness_length)
    .def_rw("sensor_x", &ModelSettings::sensor_x).def_rw("sensor_y", &ModelSettings::sensor_y)
    .def_rw("wall_roughness", &ModelSettings::wall_roughness)
    .def_rw("rooftop_flag", &ModelSettings::rooftop_flag)
    .def_rw("upwind_cavity_flag", &ModelSettings::upwind_cavity_flag)
    .def_rw("street_canyon_flag", &ModelSettings::street_canyon_flag)
    .def_rw("street_intersection_flag", &ModelSettings::street_intersection_flag)
    .def_rw("wake_flag", &ModelSettings::wake_flag)
    .def_rw("high_rise_flag", &ModelSettings::high_rise_flag)
    .def_rw("sidewall_flag", &ModelSettings::sidewall_flag)
    .def_rw("tall_buildings_flag", &ModelSettings::tall_buildings_flag)
    .def_rw("wake_blend", &ModelSettings::wake_blend)
    .def_rw("edge_diffusion", &ModelSettings::edge_diffusion)
    .def_rw("edge_diffusion_floor", &ModelSettings::edge_diffusion_floor)
    .def_rw("edge_diffusion_keep_far_wake", &ModelSettings::edge_diffusion_keep_far_wake)
    .def_rw("canyon_end_fade", &ModelSettings::canyon_end_fade)
    .def_rw("canyon_vortex", &ModelSettings::canyon_vortex)
    .def_rw("along_street_projection", &ModelSettings::along_street_projection)
    .def_rw("canyon_search", &ModelSettings::canyon_search)
    .def_rw("along_street_profile", &ModelSettings::along_street_profile)
    .def_rw("lee_cavity", &ModelSettings::lee_cavity)
    .def_rw("district_background", &ModelSettings::district_background)
    .def_rw("angle_fade", &ModelSettings::angle_fade)
    .def_rw("exposed_faces", &ModelSettings::exposed_faces);
  nb::enum_<ProfileKind>(m, "ProfileKind")
    .value("log", ProfileKind::Log).value("layer_table", ProfileKind::LayerTable);
  nb::class_<WindCondition>(m, "WindCondition")
    .def(nb::init<>()).def_rw("speed", &WindCondition::speed)
    .def_rw("direction", &WindCondition::direction).def_rw("reference_height", &WindCondition::reference_height)
    .def_rw("profile_kind", &WindCondition::profile_kind)
    .def_rw("layer_u", &WindCondition::layer_u).def_rw("layer_v", &WindCondition::layer_v);
  nb::class_<SolverOptions>(m, "SolverOptions")
    .def(nb::init<>()).def_rw("tolerance", &SolverOptions::tolerance)
    .def_rw("max_iterations", &SolverOptions::max_iterations)
    .def_rw("precision", &SolverOptions::precision)
    .def_rw("relaxation", &SolverOptions::relaxation)
    .def_rw("grid_relaxation", &SolverOptions::grid_relaxation)
    .def_rw("stop_rule", &SolverOptions::stop_rule)
    .def_rw("velocity_tolerance", &SolverOptions::velocity_tolerance)
    .def_rw("method", &SolverOptions::method);
  nb::class_<TurbulenceSettings>(m, "TurbulenceSettings")
    .def(nb::init<>()).def_rw("enabled", &TurbulenceSettings::enabled)
    .def_rw("fixed_horizontal_span", &TurbulenceSettings::fixed_horizontal_span)
    .def_rw("mixing_length_method", &TurbulenceSettings::mixing_length_method)
    .def_rw("mixing_length_bound", &TurbulenceSettings::mixing_length_bound)
    .def_rw("inflow_tke_heights", &TurbulenceSettings::inflow_tke_heights)
    .def_rw("inflow_tke_values", &TurbulenceSettings::inflow_tke_values);
  m.def("_turbulence_reference", [](std::vector<float> heights,float roughness) {
    const auto value=turbulence_reference(std::move(heights),roughness);
    nb::dict out;out["mean_height"]=value.mean_height;out["maximum_height"]=value.maximum_height;
    out["reference_height"]=value.reference_height;out["roughness_length"]=value.roughness_length;
    out["displacement_height"]=value.displacement_height;return out;
  });
  m.def("_turbulence_extension", [](std::vector<float> faces,double reference,float thickness,
                                    int nx,int ny,std::int64_t max_cells) {
    const auto value=turbulence_extension(faces,reference,thickness,nx,ny,max_cells);
    nb::dict out;out["faces"]=value.faces;out["added_layers"]=value.added_layers;
    out["limit"]=value.limit;out["has_margin"]=turbulence_margin(faces,reference);
    out["reference_index"]=std::lower_bound(faces.begin(),faces.end(),reference)-faces.begin()+1;
    out["maximum_index"]=faces.size()-3;return out;
  });
  // Snapshot Python inputs while holding the GIL. Native work never borrows
  // mutable NumPy buffers or configuration objects from another Python thread.
  const auto snapshot_grid=[](const GridConfig &grid,Floats dz_layers) {
    GridConfig value=grid;if(dz_layers.is_valid())value.dz_layers=copy_input(dz_layers);return value;
  };
  const auto snapshot_buildings=[](Vertices vertices,Integers offsets,Floats heights,Floats base_heights,
                                   Integers ids,Integers ring_offsets) {
    return BuildingArrays{copy_input(vertices),copy_input(offsets),copy_input(ids),copy_input(heights),
      copy_input(base_heights),ring_offsets.is_valid()?copy_input(ring_offsets):std::vector<std::int64_t>{}};
  };
  m.def("_pedestrian_input_exclusions", &pedestrian_input_exclusions,
        "kind"_a,"options"_a,"turbulence"_a,"threads"_a=nb::none());
  m.def("_pedestrian_preflight", [snapshot_grid,snapshot_buildings](const GridConfig &grid,const ModelSettings &model,
      const WindCondition &condition,const SolverOptions &options,nb::dict control,
      Vertices vertices,Integers offsets,Floats heights,Floats base_heights,Integers ids,
      Floats dz_layers,const TurbulenceSettings *turbulence,Integers ring_offsets,std::optional<int> threads) {
    const GridConfig g=snapshot_grid(grid,dz_layers);
    const ModelSettings m=model;const WindCondition c=condition;const SolverOptions o=options;
    const auto t=turbulence?*turbulence:TurbulenceSettings{};
    const BuildingArrays b=snapshot_buildings(vertices,offsets,heights,base_heights,ids,ring_offsets);
    const auto spec=control_binding::parse(control);
    const auto value=native_call([&](Messages &) {return pedestrian_preflight(g,m,b,t,c,o,spec.monitor,threads);});
    nb::dict out;out["exclusions"]=value.exclusions;out["pending_runtime_checks"]=value.pending_runtime_checks;return out;
  },"grid"_a,"model"_a,"condition"_a,"options"_a,"control"_a,
     nb::arg("vertices").noconvert(),nb::arg("offsets").noconvert(),nb::arg("heights").noconvert(),
     nb::arg("base_heights").noconvert(),nb::arg("ids").noconvert(),nb::kw_only(),
     nb::arg("dz_layers").noconvert().none()=nb::none(),nb::arg("turbulence").none()=nb::none(),
     nb::arg("ring_offsets").noconvert().none()=nb::none(),"threads"_a=nb::none());
  nb::class_<WindRunner>(m, "WindRunner")
    .def(nb::init<>())
    .def_prop_ro("_progress", &progress_record)
    .def("prepare", [snapshot_grid,snapshot_buildings](WindRunner &runner, const GridConfig &grid, const ModelSettings &model,
                       Vertices vertices, Integers offsets, Floats heights, Floats base_heights, Integers ids,
                       Floats dz_layers, const TurbulenceSettings *turbulence, Integers ring_offsets) {
      const GridConfig grid_value = snapshot_grid(grid, dz_layers);
      const ModelSettings model_value = model;
      const TurbulenceSettings turbulence_value = turbulence ? *turbulence : TurbulenceSettings{};
      const BuildingArrays buildings = snapshot_buildings(vertices, offsets, heights, base_heights, ids, ring_offsets);
      native_call([&](Messages &messages) {
        runner.prepare(grid_value, model_value, buildings, turbulence_value, messages);
        return 0;
      });
    }, "grid"_a, "model"_a, nb::arg("vertices").noconvert(), nb::arg("offsets").noconvert(),
       nb::arg("heights").noconvert(), nb::arg("base_heights").noconvert(), nb::arg("ids").noconvert(),
       nb::kw_only(), nb::arg("dz_layers").noconvert().none() = nb::none(),
       nb::arg("turbulence").none() = nb::none(),
       nb::arg("ring_offsets").noconvert().none() = nb::none())
    .def("mixing_length", [](WindRunner &runner, int method) {
      auto data = native_call([&](Messages &messages) { return runner.mixing_length(method, messages); });
      nb::dict out;
      const auto shape = nb::make_tuple(data.nz, data.ny, data.nx);
      out["values"] = owned_array(std::move(data.values), shape, "float32");
      out["fluid"] = owned_array(std::move(data.fluid), shape, "uint8");
      out["x"] = owned_array(std::move(data.x), nb::make_tuple(data.nx), "float32");
      out["y"] = owned_array(std::move(data.y), nb::make_tuple(data.ny), "float32");
      out["z"] = owned_array(std::move(data.z), nb::make_tuple(data.nz), "float32");
      out["z_faces"] = owned_array(std::move(data.z_faces), nb::make_tuple(data.nz+1), "float32");
      out["reused"] = data.reused;
      out["computation_seconds"] = data.computation_seconds;
      out["von_karman"] = mixing_length_von_karman;
      out["model_identity"] = mixing_length_identity;
      return out;
    }, "method"_a)
    .def("_solve_trace", [](WindRunner &runner,const WindCondition &condition,const SolverOptions &options,
                            nb::dict control,std::vector<std::array<int,3>> cells,
                            std::vector<std::array<int,3>> tensor_cells,std::size_t maximum_frames,
                            std::vector<int> canyon_buildings,std::size_t maximum_decisions,bool building_frames) {
      const WindCondition wind=condition;const SolverOptions solver=options;
      const auto settings=control_binding::parse(control);
      const ReadOnlyTraceOptions trace{std::move(cells),std::move(tensor_cells),maximum_frames,std::move(canyon_buildings),maximum_decisions,building_frames};
      return transfer_result(runner,native_call([&](Messages &messages) {
        return runner.solve(wind,solver,messages,&settings,{},nullptr,&trace);
      }));
    },"condition"_a,"options"_a=SolverOptions{},nb::kw_only(),"control"_a,
      "cells"_a=std::vector<std::array<int,3>>{},"tensor_cells"_a=std::vector<std::array<int,3>>{},"maximum_frames"_a=1024,
      "canyon_buildings"_a=std::vector<int>{},"maximum_decisions"_a=50000,"building_frames"_a=true)
    .def("_solve_experiment", [](WindRunner &runner, const WindCondition &condition, const SolverOptions &options,
                                bool diagnose_flux, std::vector<std::array<int,3>> cells,
                                const std::string &canyon_model, bool canyon_capture,
                                bool canyon_baseline_turbulence, bool canyon_trace_roof) {
      CanyonOptions canyon;
      canyon.canyon_model = canyon_model_parse(canyon_model);
      canyon.canyon_capture = canyon_capture;
      canyon.canyon_trace_roof = canyon_trace_roof;
      canyon.canyon_baseline_turbulence = canyon_baseline_turbulence;
      canyon.diagnose_flux = diagnose_flux;
      canyon.cells = std::move(cells);
      const WindCondition wind = condition;
      const SolverOptions solver = options;
      return transfer_result(runner, native_call([&](Messages &messages) {
        return runner.solve(wind, solver, messages, nullptr, {}, &canyon);
      }));
    }, "condition"_a, "options"_a=SolverOptions{}, nb::kw_only(), "diagnose_flux"_a=false,
       "cells"_a=std::vector<std::array<int,3>>{}, "canyon_model"_a="legacy", "canyon_capture"_a=false,
       "canyon_baseline_turbulence"_a=false, "canyon_trace_roof"_a=false)
#ifdef DTCC_QES_CANYON_TEST_HOOKS
    .def("_test_canyon_failure", [](WindRunner& runner,const WindCondition& condition,const SolverOptions& options) {
      CanyonOptions e;e.canyon_model=CanyonModel::JoinedV1;e.test_canyon_failure=true;
      native_call([&](Messages& messages) { return runner.solve(condition,options,messages,nullptr,{},&e); });
    },"condition"_a,"options"_a)
#endif
    .def("_clone_worker", [](WindRunner &runner) {
      nb::gil_scoped_release release;
      return runner.clone_worker();
    })
    .def("solve", [](WindRunner &runner, const WindCondition &condition, const SolverOptions &options,
                     nb::object control, nb::object test_steps,
                     int extract_layer, bool also_local_turbulence, int num_threads) {
      const WindCondition wind = condition;
      const SolverOptions solver = options;
      const auto settings = control.is_none() ? std::optional<SolverControl>{} : control_binding::parse(nb::cast<nb::dict>(control));
      std::function<double()> clock;
      if(!test_steps.is_none()) {
        if(!settings)throw std::invalid_argument("Test clock requires solver controls");
        auto steps=std::make_shared<std::vector<double>>(nb::cast<std::vector<double>>(test_steps));
        if(steps->empty() || !std::is_sorted(steps->begin(),steps->end()) ||
            std::any_of(steps->begin(),steps->end(),[](double v){return !std::isfinite(v);}))
          throw std::invalid_argument("Test clock steps must be nonempty, finite and monotonic");
        auto index=std::make_shared<std::size_t>(0);
        clock=[steps,index] {return (*steps)[std::min((*index)++,steps->size()-1)];};
      }
      const bool use_plane = extract_layer >= 0 || also_local_turbulence || num_threads > 0;
      const PlaneOptions plane{extract_layer, also_local_turbulence, num_threads};
      try {
        return transfer_result(runner,native_call([&](Messages &messages) {
          return runner.solve(wind, solver, messages, settings ? &*settings : nullptr, clock,
                              nullptr, nullptr, use_plane ? &plane : nullptr);
        }));
      } catch (const BudgetExhausted &failure) {
        raise_control_error("BudgetExhaustedError",failure.record);
      } catch (const NumericalFailure &failure) {
        raise_control_error("NumericalFailureError",failure.record);
      }
    }, "condition"_a, "options"_a = SolverOptions{}, nb::kw_only(),
       "control"_a = nb::none(), "_test_clock_steps"_a = nb::none(),
       "extract_layer"_a = -1, "also_local_turbulence"_a = false, "num_threads"_a = 0);

  m.def("_openmp_max_threads", &openmp_max_threads);

  using F32In = nb::ndarray<nb::numpy, const float, nb::c_contig, nb::device::cpu>;
  using F64In = nb::ndarray<nb::numpy, const double, nb::c_contig, nb::device::cpu>;
  using I32In = nb::ndarray<nb::numpy, const std::int32_t, nb::c_contig, nb::device::cpu>;
  using U8In = nb::ndarray<nb::numpy, const std::uint8_t, nb::c_contig, nb::device::cpu>;
  using F32Out = nb::ndarray<nb::numpy, float, nb::c_contig, nb::device::cpu>;
  using F64Out = nb::ndarray<nb::numpy, double, nb::c_contig, nb::device::cpu>;
  using I32Out = nb::ndarray<nb::numpy, std::int32_t, nb::c_contig, nb::device::cpu>;
  using U8Out = nb::ndarray<nb::numpy, std::uint8_t, nb::c_contig, nb::device::cpu>;

  m.def("_stress_validity_batch_f32", [](F32In stress, U8Out valid, F64Out tolerance) {
    const std::size_t n = valid.size();
    if (stress.size() != n * 6 || tolerance.size() != n)
      throw std::invalid_argument("stress_validity_batch_f32 buffer size mismatch");
    stress_validity_batch_f32(stress.data(), n, valid.data(), tolerance.data());
  }, nb::arg("stress").noconvert(), nb::arg("valid").noconvert(), nb::arg("tolerance").noconvert(),
     nb::call_guard<nb::gil_scoped_release>());
  m.def("_stress_validity_batch_f64", [](F64In stress, U8Out valid, F64Out tolerance) {
    const std::size_t n = valid.size();
    if (stress.size() != n * 6 || tolerance.size() != n)
      throw std::invalid_argument("stress_validity_batch_f64 buffer size mismatch");
    stress_validity_batch_f64(stress.data(), n, valid.data(), tolerance.data());
  }, nb::arg("stress").noconvert(), nb::arg("valid").noconvert(), nb::arg("tolerance").noconvert(),
     nb::call_guard<nb::gil_scoped_release>());

  m.def("_speed_batch_f32", [](F32In velocity, F64Out out) {
    const std::size_t n = out.size();
    if (velocity.size() != n * 3) throw std::invalid_argument("speed_batch_f32 buffer size mismatch");
    speed_batch_f32(velocity.data(), n, out.data());
  }, nb::arg("velocity").noconvert(), nb::arg("out").noconvert(), nb::call_guard<nb::gil_scoped_release>());
  m.def("_speed_batch_f64", [](F64In velocity, F64Out out) {
    const std::size_t n = out.size();
    if (velocity.size() != n * 3) throw std::invalid_argument("speed_batch_f64 buffer size mismatch");
    speed_batch_f64(velocity.data(), n, out.data());
  }, nb::arg("velocity").noconvert(), nb::arg("out").noconvert(), nb::call_guard<nb::gil_scoped_release>());

  m.def("_physical_k_batch_f32", [](F32In stress, U8In covered, U8In valid, F64Out out) {
    const std::size_t n = out.size();
    if (stress.size() != n * 6 || covered.size() != n || valid.size() != n)
      throw std::invalid_argument("physical_k_batch_f32 buffer size mismatch");
    physical_k_batch_f32(stress.data(), covered.data(), valid.data(), n, out.data());
  }, nb::arg("stress").noconvert(), nb::arg("covered").noconvert(), nb::arg("valid").noconvert(),
     nb::arg("out").noconvert(), nb::call_guard<nb::gil_scoped_release>());
  m.def("_physical_k_batch_f64", [](F64In stress, U8In covered, U8In valid, F64Out out) {
    const std::size_t n = out.size();
    if (stress.size() != n * 6 || covered.size() != n || valid.size() != n)
      throw std::invalid_argument("physical_k_batch_f64 buffer size mismatch");
    physical_k_batch_f64(stress.data(), covered.data(), valid.data(), n, out.data());
  }, nb::arg("stress").noconvert(), nb::arg("covered").noconvert(), nb::arg("valid").noconvert(),
     nb::arg("out").noconvert(), nb::call_guard<nb::gil_scoped_release>());

  m.def("_streamwise_std_batch_f32_f32", [](F32In stress, F32In velocity, U8In covered, U8In valid, F64In tolerance, F64Out std_out, F64Out ti_out) {
    const std::size_t n = std_out.size();
    if (stress.size() != n * 6 || velocity.size() != n * 3 || covered.size() != n || valid.size() != n || tolerance.size() != n)
      throw std::invalid_argument("streamwise_std_batch buffer size mismatch");
    double *ti_ptr = nullptr;
    if (ti_out.size() != 0) {
      if (ti_out.size() != n) throw std::invalid_argument("streamwise_std_batch ti_out size mismatch");
      ti_ptr = ti_out.data();
    }
    streamwise_std_batch_f32_f32(stress.data(), velocity.data(), covered.data(), valid.data(), tolerance.data(), n, std_out.data(), ti_ptr);
  }, nb::arg("stress").noconvert(), nb::arg("velocity").noconvert(), nb::arg("covered").noconvert(),
     nb::arg("valid").noconvert(), nb::arg("tolerance").noconvert(), nb::arg("std_out").noconvert(),
     nb::arg("ti_out").noconvert(), nb::call_guard<nb::gil_scoped_release>());
  m.def("_streamwise_std_batch_f64_f64", [](F64In stress, F64In velocity, U8In covered, U8In valid, F64In tolerance, F64Out std_out, F64Out ti_out) {
    const std::size_t n = std_out.size();
    if (stress.size() != n * 6 || velocity.size() != n * 3 || covered.size() != n || valid.size() != n || tolerance.size() != n)
      throw std::invalid_argument("streamwise_std_batch buffer size mismatch");
    double *ti_ptr = nullptr;
    if (ti_out.size() != 0) {
      if (ti_out.size() != n) throw std::invalid_argument("streamwise_std_batch ti_out size mismatch");
      ti_ptr = ti_out.data();
    }
    streamwise_std_batch_f64_f64(stress.data(), velocity.data(), covered.data(), valid.data(), tolerance.data(), n, std_out.data(), ti_ptr);
  }, nb::arg("stress").noconvert(), nb::arg("velocity").noconvert(), nb::arg("covered").noconvert(),
     nb::arg("valid").noconvert(), nb::arg("tolerance").noconvert(), nb::arg("std_out").noconvert(),
     nb::arg("ti_out").noconvert(), nb::call_guard<nb::gil_scoped_release>());
  m.def("_streamwise_std_batch_f32_f64", [](F32In stress, F64In velocity, U8In covered, U8In valid, F64In tolerance, F64Out std_out, F64Out ti_out) {
    const std::size_t n = std_out.size();
    if (stress.size() != n * 6 || velocity.size() != n * 3 || covered.size() != n || valid.size() != n || tolerance.size() != n)
      throw std::invalid_argument("streamwise_std_batch buffer size mismatch");
    double *ti_ptr = nullptr;
    if (ti_out.size() != 0) {
      if (ti_out.size() != n) throw std::invalid_argument("streamwise_std_batch ti_out size mismatch");
      ti_ptr = ti_out.data();
    }
    streamwise_std_batch_f32_f64(stress.data(), velocity.data(), covered.data(), valid.data(), tolerance.data(), n, std_out.data(), ti_ptr);
  }, nb::arg("stress").noconvert(), nb::arg("velocity").noconvert(), nb::arg("covered").noconvert(),
     nb::arg("valid").noconvert(), nb::arg("tolerance").noconvert(), nb::arg("std_out").noconvert(),
     nb::arg("ti_out").noconvert(), nb::call_guard<nb::gil_scoped_release>());
  m.def("_streamwise_std_batch_f64_f32", [](F64In stress, F32In velocity, U8In covered, U8In valid, F64In tolerance, F64Out std_out, F64Out ti_out) {
    const std::size_t n = std_out.size();
    if (stress.size() != n * 6 || velocity.size() != n * 3 || covered.size() != n || valid.size() != n || tolerance.size() != n)
      throw std::invalid_argument("streamwise_std_batch buffer size mismatch");
    double *ti_ptr = nullptr;
    if (ti_out.size() != 0) {
      if (ti_out.size() != n) throw std::invalid_argument("streamwise_std_batch ti_out size mismatch");
      ti_ptr = ti_out.data();
    }
    streamwise_std_batch_f64_f32(stress.data(), velocity.data(), covered.data(), valid.data(), tolerance.data(), n, std_out.data(), ti_ptr);
  }, nb::arg("stress").noconvert(), nb::arg("velocity").noconvert(), nb::arg("covered").noconvert(),
     nb::arg("valid").noconvert(), nb::arg("tolerance").noconvert(), nb::arg("std_out").noconvert(),
     nb::arg("ti_out").noconvert(), nb::call_guard<nb::gil_scoped_release>());

  m.def("_transpose_zyx_to_yxz_f32", [](F32In src, F32Out dst, std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) {
    if (src.size() != nz * ny * nx * c || dst.size() != nz * ny * nx * c)
      throw std::invalid_argument("transpose_zyx_to_yxz_f32 buffer size mismatch");
    transpose_zyx_to_yxz_f32(src.data(), dst.data(), nz, ny, nx, c);
  }, nb::arg("src").noconvert(), nb::arg("dst").noconvert(), "nz"_a, "ny"_a, "nx"_a, "c"_a,
     nb::call_guard<nb::gil_scoped_release>());
  m.def("_transpose_zyx_to_yxz_f64", [](F64In src, F64Out dst, std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) {
    if (src.size() != nz * ny * nx * c || dst.size() != nz * ny * nx * c)
      throw std::invalid_argument("transpose_zyx_to_yxz_f64 buffer size mismatch");
    transpose_zyx_to_yxz_f64(src.data(), dst.data(), nz, ny, nx, c);
  }, nb::arg("src").noconvert(), nb::arg("dst").noconvert(), "nz"_a, "ny"_a, "nx"_a, "c"_a,
     nb::call_guard<nb::gil_scoped_release>());
  m.def("_transpose_zyx_to_yxz_i32", [](I32In src, I32Out dst, std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) {
    if (src.size() != nz * ny * nx * c || dst.size() != nz * ny * nx * c)
      throw std::invalid_argument("transpose_zyx_to_yxz_i32 buffer size mismatch");
    transpose_zyx_to_yxz_i32(src.data(), dst.data(), nz, ny, nx, c);
  }, nb::arg("src").noconvert(), nb::arg("dst").noconvert(), "nz"_a, "ny"_a, "nx"_a, "c"_a,
     nb::call_guard<nb::gil_scoped_release>());
  m.def("_transpose_zyx_to_yxz_u8", [](U8In src, U8Out dst, std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) {
    if (src.size() != nz * ny * nx * c || dst.size() != nz * ny * nx * c)
      throw std::invalid_argument("transpose_zyx_to_yxz_u8 buffer size mismatch");
    transpose_zyx_to_yxz_u8(src.data(), dst.data(), nz, ny, nx, c);
  }, nb::arg("src").noconvert(), nb::arg("dst").noconvert(), "nz"_a, "ny"_a, "nx"_a, "c"_a,
     nb::call_guard<nb::gil_scoped_release>());

  m.def("_transpose_zyx_to_yxz_masked_nan_f32", [](F32In src, U8In mask, F32Out dst, std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) {
    const std::size_t cells = nz * ny * nx;
    if (src.size() != cells * c || dst.size() != cells * c || mask.size() != cells)
      throw std::invalid_argument("transpose_zyx_to_yxz_masked_nan_f32 buffer size mismatch");
    transpose_zyx_to_yxz_masked_nan_f32(src.data(), mask.data(), dst.data(), nz, ny, nx, c);
  }, nb::arg("src").noconvert(), nb::arg("mask").noconvert(), nb::arg("dst").noconvert(),
     "nz"_a, "ny"_a, "nx"_a, "c"_a, nb::call_guard<nb::gil_scoped_release>());
  m.def("_transpose_zyx_to_yxz_masked_nan_f64", [](F64In src, U8In mask, F64Out dst, std::size_t nz, std::size_t ny, std::size_t nx, std::size_t c) {
    const std::size_t cells = nz * ny * nx;
    if (src.size() != cells * c || dst.size() != cells * c || mask.size() != cells)
      throw std::invalid_argument("transpose_zyx_to_yxz_masked_nan_f64 buffer size mismatch");
    transpose_zyx_to_yxz_masked_nan_f64(src.data(), mask.data(), dst.data(), nz, ny, nx, c);
  }, nb::arg("src").noconvert(), nb::arg("mask").noconvert(), nb::arg("dst").noconvert(),
     "nz"_a, "ny"_a, "nx"_a, "c"_a, nb::call_guard<nb::gil_scoped_release>());

  using Bool2D = nb::ndarray<nb::numpy, const bool, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
  m.def("_label_fluid_2d", [](Bool2D fluid) {
    const std::size_t ny = fluid.shape(0);
    const std::size_t nx = fluid.shape(1);
    const std::size_t total = ny * nx;
    if (total > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
      throw std::invalid_argument("fluid mask exceeds int32 label capacity");
    nb::object labels_obj = nb::module_::import_("numpy").attr("zeros")(nb::make_tuple(ny, nx), "dtype"_a = "int32");
    auto labels_arr = nb::cast<nb::ndarray<nb::numpy, std::int32_t, nb::ndim<2>, nb::c_contig, nb::device::cpu>>(labels_obj);
    std::int32_t *labels = labels_arr.data();
    const bool *fluid_data = fluid.data();
    std::int32_t component = 0;
    {
      nb::gil_scoped_release release;
      if (total > 0) {
        std::vector<std::uint32_t> queue(total);
        for (std::size_t seed = 0; seed < total; ++seed) {
          if (!fluid_data[seed] || labels[seed] != 0) continue;
          ++component;
          std::size_t head = 0, tail = 0;
          queue[tail++] = static_cast<std::uint32_t>(seed);
          labels[seed] = component;
          while (head < tail) {
            const std::size_t idx = queue[head++];
            const std::size_t j = idx / nx;
            const std::size_t i = idx - j * nx;
            if (i > 0) {
              const std::size_t nb = idx - 1;
              if (fluid_data[nb] && labels[nb] == 0) {
                labels[nb] = component;
                queue[tail++] = static_cast<std::uint32_t>(nb);
              }
            }
            if (i + 1 < nx) {
              const std::size_t nb = idx + 1;
              if (fluid_data[nb] && labels[nb] == 0) {
                labels[nb] = component;
                queue[tail++] = static_cast<std::uint32_t>(nb);
              }
            }
            if (j > 0) {
              const std::size_t nb = idx - nx;
              if (fluid_data[nb] && labels[nb] == 0) {
                labels[nb] = component;
                queue[tail++] = static_cast<std::uint32_t>(nb);
              }
            }
            if (j + 1 < ny) {
              const std::size_t nb = idx + nx;
              if (fluid_data[nb] && labels[nb] == 0) {
                labels[nb] = component;
                queue[tail++] = static_cast<std::uint32_t>(nb);
              }
            }
          }
        }
      }
    }
    return nb::make_tuple(labels_obj, static_cast<int>(component));
  }, "fluid"_a);
}
