"""Result assembly: owned fields plus the provenance metadata of one solve."""

from copy import deepcopy
from functools import lru_cache
from importlib.metadata import distribution
import json

from . import __version__, _qes, _research
from .parameterizations import Parameterizations
from .profiles import INFLOW_TKE_PER_USTAR2, VON_KARMAN, friction_velocity, profile_from_dict
from .result import TurbulenceFields, WakeFields, WindResult
from .turbulence import _turbulence_metadata


@lru_cache(maxsize=1)
def _dtcc_version_cached():
    installed = distribution("dtcc-core")
    direct_url = installed.read_text("direct_url.json")
    details = json.loads(direct_url) if direct_url else {}
    return installed.version, details.get("vcs_info", {}).get("commit_id")


def _dtcc_version():
    version, revision = _dtcc_version_cached()
    return dict(version=version, revision=revision)


def _result_from_native(native, diagnostics, geometry, prepared, solver, *,
                        vertical_grid, turbulence_spec, height_policy, experimental):
    """Assemble owned fields and provenance after execution/failure handling."""
    profile_record = prepared.domain["profile"]
    record = native.get("control")
    model_names = ("wall_roughness", "rooftop_flag", "upwind_cavity_flag", "street_canyon_flag",
                   "street_intersection_flag", "wake_flag", "high_rise_flag", "sidewall_flag", "angle_fade", "wake_blend",
                   "edge_diffusion", "edge_diffusion_floor", "edge_diffusion_keep_far_wake",
                   "canyon_end_fade", "canyon_vortex", "along_street_projection", "canyon_search",
                   "along_street_profile", "lee_cavity", "district_background",
                   "tall_buildings_flag")
    metadata = dict(
        divergence_diagnostic=dict(unit="s^-1", norm="volume-weighted RMS and maximum",
            lateral_boundary_cells="excluded", last_solved_band="reported separately",
            highest_physical_layer="unassessed"),
        domain=prepared.domain, terrain=prepared.terrain,
        height_policy=height_policy, ignored_city_objects=geometry.ignored_objects,
        model=dict(backend=_qes.cpu_backend, log_law_flag=0, mesh_type_flag=0, halo_x=0, halo_y=0,
                   vertical_stretching=0 if vertical_grid is None else 1,
                   boundary_layer=profile_record["boundary_layer"], sensor=(prepared.model.sensor_x, prepared.model.sensor_y),
                   timestamp="2020-01-01T00:00:00", **{name: getattr(prepared.model, name) for name in model_names},
                   parameterizations=Parameterizations._from_model(prepared.model).to_dict()),
        versions=dict(dtcc_qes=__version__, qes=dict(version=_qes.qes_version, revision=_qes.qes_revision),
                      dtcc_core=_dtcc_version(), native_build=dict(compiler_id=_qes.compiler_id,
                          compiler_version=_qes.compiler_version, build_type=_qes.build_type,
                          openmp_enabled=_qes.openmp_enabled, fp_contract=_qes.fp_contract,
                          solver_policy_build_supported=_qes.solver_policy_build_supported)),
        buildings=[dict(native_id=i, source_id=source_id, height=height, height_source=source,
                        original_base_range=base_range, redundant_vertices_removed=removed)
                   for i, (source_id, height, source, base_range, removed) in enumerate(zip(
                       geometry.source_ids, geometry.heights, geometry.height_sources,
                       geometry.base_ranges, geometry.removed_vertices))],
        simplifications=["LOD0 footprints extruded to constant heights", "flat ground",
                         "stair-step cells" if vertical_grid is None else
                         f"stair-step cells with {'automatic' if vertical_grid.mode == 'auto' else 'explicit'} vertical layers"],
        transform_policy="absolute translations applied once; identity inherits enclosing frame",
        coordinates="local metres; add origin to recover the input global frame",
        dtcc_cell_order="y, x, z fastest (VolumeGrid.coordinates meshgrid xy)",
    )
    if prepared.footprints is not None:
        final = prepared.footprints
        metadata["footprints"] = final.metadata
        metadata["solids"] = final.metadata["solids"]
        metadata["buildings"] = [dict(row)
            for row in final.metadata["buildings"]]
        metadata["model"].update(exposed_faces=prepared.model.exposed_faces,
            building_geometry="canonical-prisms-v1", exposure_rule="initial-mask-normal-dda-v1")
    if prepared.near_contacts:
        metadata["near_contacts"] = list(prepared.near_contacts)
    metadata["profile"] = profile_record
    if experimental:
        _research.annotate(metadata, native)
    turbulence_fields = None
    metadata["solver"] = dict(spec=solver.to_dict(), record=record,
        environment=dict(precision=solver.precision, backend=_qes.cpu_backend,
            sweep_order=_qes.cpu_sweep_order, native_build=dict(metadata["versions"]["native_build"]),
            source_revision=_qes.qes_revision,
            shape=[len(native["z"]), int(native["y"].shape[0]), int(native["x"].shape[0])]))
    if "stop_estimate" in native:
        metadata["solver"]["stop_estimate"] = native["stop_estimate"]
    if "relaxation" in native:
        metadata["solver"]["relaxation"] = native["relaxation"]
    if _calm_stop(solver, prepared.domain["profile"]):
        metadata["solver"]["calm_stop"] = "multiplier_change"
    if "canyon_circulation" in native:
        metadata["canyon_circulation"] = dict(native["canyon_circulation"])
    metadata["timings"] = _timing_report(record,native.get("timings"))
    if turbulence_spec is not None:
        fields = native["turbulence"]
        turbulence_fields = TurbulenceFields(stress=fields["stress"],tke=fields["tke"],co_eps=fields["co_eps"],
            mixing_length=fields["mixing_length"],computed=fields["state"] > 0,capped=fields["state"] == 2,
            stress_valid=fields["stress_valid"].astype(bool),friction_velocity=fields["friction_velocity"],
            reference_speed=fields["reference_speed"],reference_height=fields["reference_height"],
            roughness_length=fields["roughness_length"],displacement_height=fields["displacement_height"])
        metadata["turbulence"] = _turbulence_metadata(turbulence_spec,fields,prepared.domain["turbulence"],
                                                    native["velocity"],bool(geometry.heights))
        if profile_record["kind"] != "log":
            metadata["turbulence"]["caveats"] = list(profile_record["caveats"])
    wake_fields = None
    if "wake_deficit" in native:
        wake_fields = WakeFields(deficit=native["wake_deficit"], tke=native["wake_tke"])
        metadata["wake"] = _wake_metadata(profile_record, native, code=prepared.model.wake_flag)
    return WindResult(native["velocity"], native["x"], native["y"], native["z"], native["cell_flags"],
                      prepared.origin, geometry.crs, prepared.resolution, diagnostics, metadata,
                      z_faces=native["z_faces"],turbulence=turbulence_fields, wake=wake_fields)


def _wake_metadata(profile_record, native, code=3):
    """Constants of the wake fields and the default inflow TKE (docs/spreading-wake.md, docs/tall-buildings.md).

    Wake code 3: the spreading wake's deficit and turbulence. Wake code 2 with the tall-building zone: no
    deficit field (the code-2 far wake is in the mean flow) and the zone's turbulence only.
    """
    profile = profile_from_dict(profile_record["requested"])
    top = float(native["z_faces"][-1])
    try:
        fit = friction_velocity(profile, top, bottom=1.0)
    except ValueError:
        # A measured profile without a lower tail is only defined from its
        # first table height; every cell centre is inside it.
        fit = friction_velocity(profile, top, bottom=float(native["z"][0]))
    ustar = fit["friction_velocity"]
    if code == 3:
        model, constants = "spreading-v1", dict(_qes.spreading_wake_constants)
        fields = dict(deficit="max over buildings of G, the four horizontal faces averaged",
                      tke="turbulence * max over buildings of U_H^2 G (m^2/s^2), the two u faces averaged")
    else:
        model, constants = "code2-tall-building-zone", {}
        fields = dict(deficit="0: the code-2 far wake is in the mean flow",
                      tke="tall-building zone W (1 - g^2) / (2 g^2) |U|^2 (m^2/s^2), g the mean-flow share")
    return dict(model=model, constants=constants, fields=fields,
                scalar_speed="sqrt(|u|^2 + 2 k), k = k_inflow (1 - D)^2 + k_w",
                inflow_tke=dict(value=INFLOW_TKE_PER_USTAR2 * ustar ** 2, per_ustar2=INFLOW_TKE_PER_USTAR2,
                                friction_velocity=ustar, source=fit["source"], von_karman=VON_KARMAN,
                                fit_window=None if fit["window"] is None else list(fit["window"]),
                                roughness_length=fit["roughness_length"]))


def _timing_report(record,native_timings=None):
    """Report nested scopes without inventing unavailable native measurements.

    Public-call time belongs to wind.run, including validation, preparation,
    output construction and cleanup. City preparation includes profile/grid
    resolution. Native totals include native phase children: do not sum them.
    Paths bypassing wind.run leave its public-call measurement unavailable.
    """
    return dict(public_call_seconds=None, city_preparation_seconds=None,
        native=deepcopy(record["timings"] if record is not None else native_timings),
        scopes=dict(public_call="wind.run: validation, city preparation, native execution, output and cleanup",
            city_preparation="geometry, domain planning and profile preparation; nested in public_call",
            native="native totals contain phase timers; do not add parent totals and children"))


def _calm_stop(solver, profile_record):
    """A calm condition has no velocity scale; its zero field ends on the multiplier rule."""
    return solver.stop == "velocity" and not profile_record["reference"]["speed"] > 0
