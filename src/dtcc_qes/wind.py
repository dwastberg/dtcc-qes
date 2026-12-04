"""Run canonical LOD0 DTCC buildings through the in-memory QES CPU solver."""

from contextlib import contextmanager
import time
import json
from dataclasses import replace
import math
from threading import Lock
from typing import Literal, NamedTuple
import numpy as np

from dtcc_core.model import Bounds

from . import _qes, _research
from ._assembly import _calm_stop, _result_from_native
from ._assembly import _dtcc_version, _timing_report, _wake_metadata  # noqa: F401  (private API of tools and tests)
from ._city import extract_city, near_contacts, number, prepare_domain
from ._grid import cell_centres, spacing_coefficient, uniform_centres
from ._logging import logger
from .result import (SamplingSupport, ConvergenceError, SolveDiagnostics, TurbulenceFields, WakeFields, MixingLengthField,
                     WindPointSample, WindResult, WindSample)
from .turbulence import Turbulence, _resolve_turbulence
from .vertical_grid import GridPreview, VerticalGrid
from .footprints import Footprints
from .parameterizations import Parameterizations
from ._validation import integer
from .solver_control import (Solver, MonitorSpec, Receptor, MassRegion, BudgetExhaustedError,
                             NumericalFailureError, UnacceptedResultError)
from .profiles import (LogProfile, MeasuredProfile, PowerLawProfile, UniformProfile,
                       PROFILE_TYPES, profile_from_dict, evaluate, _profile_record, _pedestrian_sampling)

__all__ = ["run", "prepare", "PreparedWindModel", "preview_grid", "WindResult", "WindSample", "WindPointSample", "SamplingSupport", "GridPreview",
           "SolveDiagnostics", "ConvergenceError", "VerticalGrid", "Turbulence", "TurbulenceFields", "WakeFields", "MixingLengthField",
           "Solver", "MonitorSpec", "Receptor", "MassRegion", "BudgetExhaustedError",
           "NumericalFailureError", "UnacceptedResultError",
           "LogProfile", "MeasuredProfile", "PowerLawProfile", "UniformProfile", "profile_from_dict", "evaluate", "Footprints",
           "Parameterizations", "check_geometry"]


def run(city, profile: LogProfile | MeasuredProfile | PowerLawProfile | UniformProfile | None = None, *,
        speed: float | None = None, direction: float | None = None,
        resolution: float = 2.0,
        bounds: Bounds | tuple[float, float, float, float, float, float | None] | None = None,
        horizontal_padding: float = 20.0, vertical_clearance: float = 20.0,
        max_cells: int = 20_000_000, solver: Solver = Solver(),
        terrain: Literal["flat"] | float | None = None,
        height_policy: Literal["measured", "allow_estimated"] = "measured", vertical_grid: VerticalGrid | None = None,
        turbulence: Turbulence | None = None, footprints: Footprints | None = None,
        parameterizations: Parameterizations = Parameterizations()) -> WindResult:
    """Solve one wind condition for a city without modifying the city.

    Inflow
        Pass a profile (``LogProfile``, ``MeasuredProfile``, ``PowerLawProfile``
        or ``UniformProfile``), or ``speed=`` (m/s) and ``direction=``
        (degrees clockwise from north, the direction the wind comes FROM), which
        build a ``LogProfile`` with a 10 m reference and 0.1 m roughness. The two
        forms are mutually exclusive. The profile initializes the whole
        background field before the building models and the mass-consistent
        correction. Profiles other than ``LogProfile`` are experimental.

    Geometry
        The city uses one planar frame in metres. DTCC transforms must be
        translation-only (absolute, applied once; identity inherits the enclosing
        frame; conflicts raise). With ``footprints=None`` only single, hole-free,
        non-touching LOD0 Surfaces are accepted; ``footprints=Footprints(...)``
        cleans touching, overlapping, multipart and holed footprints into
        height-preserving solids and records the mapping in metadata. Heights
        must be measured unless ``height_policy='allow_estimated'``. Ground is
        flat: without city terrain, consistent footprint bases define it;
        otherwise pass ``terrain='flat'`` or a numeric elevation. Other city
        objects are ignored and listed in metadata.

    Grid
        ``resolution`` (m) sets the cell size. ``bounds`` are DTCC Bounds or
        ``(xmin, ymin, zmin, xmax, ymax, zmax)`` in global coordinates; with
        ``zmax=None`` the top is planned automatically, as are omitted bounds
        (padding at least three cells). ``vertical_grid=VerticalGrid.from_faces``
        or ``VerticalGrid.auto()`` sets the vertical layers; nonuniform results
        cannot be exported to DTCC's uniform VolumeGrid.

    Models
        ``solver=Solver(...)`` sets tolerance, iterations, precision, stop rule,
        budget/monitoring and failure handling; see ``Solver``. A failed solve
        returns the computed fields with a warning, or raises when
        ``raise_on_failure`` is true; a zero-sweep deadline always raises
        ``BudgetExhaustedError``.
        ``turbulence=Turbulence(...)`` adds QES-Turb stresses, TKE and mixing
        lengths (algebraic screening, not validated for pedestrian gusts).
        ``parameterizations=Parameterizations(...)`` selects the empirical
        building models; non-default values are outside ``pedestrian-v1``.

    Metadata
        Settings, provenance and nested timings are recorded in
        ``result.metadata``. Timings nest: ``public_call_seconds`` includes city
        preparation, native execution and output; native totals include their
        phase timers, so do not add parents and children.
    """
    public_started = time.perf_counter()
    request = _prepare_request(city, profile, speed, direction, solver, turbulence, resolution, bounds,
                               horizontal_padding, vertical_clearance, max_cells, terrain, height_policy,
                               vertical_grid, footprints, parameterizations)
    result = _solve_prepared(request.geometry, request.prepared, request.profile, solver,
        vertical_grid=vertical_grid, turbulence_spec=request.turbulence, height_policy=height_policy,
        _known_exclusions=request.exclusions)
    result.metadata["timings"]["city_preparation_seconds"] = request.city_seconds
    result.metadata["timings"]["public_call_seconds"] = time.perf_counter() - public_started
    return result


def prepare(city, profile: LogProfile | MeasuredProfile | PowerLawProfile | UniformProfile | None = None, *,
            speed: float | None = None, direction: float | None = None,
            resolution: float = 2.0,
            bounds: Bounds | tuple[float, float, float, float, float, float | None] | None = None,
            horizontal_padding: float = 20.0, vertical_clearance: float = 20.0,
            max_cells: int = 20_000_000, solver: Solver = Solver(),
            terrain: Literal["flat"] | float | None = None,
            height_policy: Literal["measured", "allow_estimated"] = "measured", vertical_grid: VerticalGrid | None = None,
            turbulence: Turbulence | None = None, footprints: Footprints | None = None,
            parameterizations: Parameterizations = Parameterizations()) -> "PreparedWindModel":
    """Snapshot a city and prepare its geometry and native model once.

    Arguments have the same meaning as :func:`run`. Supply a profile (or both
    speed and direction) to establish the reference height and roughness used
    for preparation. No wind condition is solved here. ``solver`` supplies the
    default for subsequent ``model.run(profile)`` calls.

    Profiles passed to the model may change speed, direction and shape, but
    must retain the preparation reference height and roughness. All geometry,
    grid, footprint, parameterization and turbulence settings are fixed.
    Prepare another model when those settings or the source city change.
    Later source-city edits cannot affect this snapshot.

    Use ``with prepare(...) as model:`` or call ``model.close()`` to release
    its native storage promptly. Each run returns independent owned fields;
    retain sampled planes instead of full volumes for long direction series.
    """
    started = time.perf_counter()
    request = _prepare_request(city, profile, speed, direction, solver, turbulence, resolution, bounds,
                               horizontal_padding, vertical_clearance, max_cells, terrain, height_policy,
                               vertical_grid, footprints, parameterizations)
    return _prepared_model(request.geometry, request.prepared, request.profile, solver, vertical_grid,
                           request.turbulence, height_policy, started, request.city_seconds, request.exclusions)


class _Request(NamedTuple):
    turbulence: Turbulence | None
    profile: LogProfile | MeasuredProfile | PowerLawProfile | UniformProfile
    exclusions: list
    geometry: object
    prepared: object
    city_seconds: float


def _prepare_request(city, profile, speed, direction, solver, turbulence, resolution, bounds,
                     horizontal_padding, vertical_clearance, max_cells, terrain, height_policy,
                     vertical_grid, footprints, parameterizations):
    """Validate the arguments shared by run and prepare, then prepare the city."""
    turbulence_spec = _resolve_turbulence(turbulence)
    if not isinstance(solver, Solver):
        raise TypeError("solver must be Solver")
    profile_spec = _resolve_condition(speed, direction, profile)
    exclusions = _check_and_warn(solver, profile_spec, turbulence_spec)
    grid = _validate_grid(resolution, bounds, horizontal_padding, vertical_clearance, max_cells,
                          vertical_grid=vertical_grid)
    city_started = time.perf_counter()
    geometry, prepared = _prepare_city(city, profile_spec, grid, terrain, height_policy,
        turbulence=turbulence_spec is not None, footprints=footprints, parameterizations=parameterizations)
    return _Request(turbulence_spec, profile_spec, exclusions, geometry, prepared,
                    time.perf_counter() - city_started)


def _check_and_warn(solver, profile, turbulence):
    """Input exclusions for an adaptive solver, warned about once here."""
    exclusions = _check_solver_inputs(solver, profile, turbulence)
    if exclusions:
        _warn_solver_outcome(str(UnacceptedResultError(None, None, exclusions=exclusions)), turbulence)
    return exclusions


def _check_eligibility(prepared, geometry, solver, turbulence_spec, known_exclusions):
    """Raise or warn on preflight exclusions; return the exclusions known afterwards."""
    exclusions = _preflight_eligibility(prepared, geometry, solver, turbulence_spec)["exclusions"]
    if not exclusions:
        return known_exclusions
    if solver.raise_on_failure:
        raise UnacceptedResultError(None, None, exclusions=exclusions)
    if not known_exclusions:
        _warn_solver_outcome(str(UnacceptedResultError(None, None, exclusions=exclusions)), turbulence_spec)
    return exclusions


def _new_runner(prepared, turbulence_spec):
    runner = _qes.WindRunner()
    try:
        runner.prepare(prepared.grid, prepared.model, **prepared.arrays, dz_layers=prepared.dz_layers,
                       turbulence=_native_turbulence(turbulence_spec))
        return runner
    except BaseException:
        # A retained exception traceback must not retain a partially built runner.
        del runner
        raise


def _prepared_model(geometry, prepared, profile_spec, solver, vertical_grid,
                    turbulence_spec, height_policy, started, city_seconds, exclusions=()):
    """Allocate reusable native storage after city/footprint preparation."""
    _check_eligibility(prepared, geometry, solver, turbulence_spec, exclusions)
    native_started = time.perf_counter()
    runner = _new_runner(prepared, turbulence_spec)
    timings = dict(total_seconds=time.perf_counter() - started,
                   city_preparation_seconds=city_seconds,
                   native_preparation_seconds=time.perf_counter() - native_started)
    return PreparedWindModel(geometry, prepared, runner, profile_spec, solver,
                             vertical_grid, turbulence_spec, height_policy, timings)


def _serialize_static_metadata(geometry, prepared):
    """Pre-serialize static prepared metadata once for fast per-run materialization."""
    domain = dict(prepared.domain)
    domain.pop("profile", None)
    domain.pop("footprints", None)
    if "vertical_grid" in domain:
        vertical = dict(domain["vertical_grid"])
        vertical.pop("pedestrian_sampling", None)
        domain["vertical_grid"] = vertical
    payload = {
        "domain": domain,
        "terrain": prepared.terrain,
        "ignored_city_objects": geometry.ignored_objects,
        "footprints": None if prepared.footprints is None else prepared.footprints.metadata,
    }
    return json.dumps(payload, allow_nan=False)


class PreparedWindModel:
    """Reusable city snapshot created by :func:`prepare`.

    Each condition starts from zero and uses the same solve/result path as
    ``wind.run``. Results and their editable metadata outlive this model and
    cannot affect later runs. Concurrent or reentrant run/close calls on one
    model raise RuntimeError; use separate models for independent callers.
    Native execution still uses the existing process-wide lock and budget.
    ``mixing_length()`` exports geometry without solving a wind condition;
    it follows the same ownership and non-reentrant operation rules.
    """

    def __init__(self, geometry, prepared, runner, profile, solver, vertical_grid,
                 turbulence, height_policy, timings):
        self._geometry, self._prepared, self._runner = geometry, prepared, runner
        self._reference_height = profile.reference_height
        self._roughness_length = profile.roughness_length
        self._solver, self._vertical_grid = solver, vertical_grid
        self._turbulence, self._height_policy = turbulence, height_policy
        self._preparation_timings = timings
        self._static_metadata_json = _serialize_static_metadata(geometry, prepared)
        self._lock = Lock()

    def _materialize_static_metadata(self):
        static = json.loads(self._static_metadata_json)
        domain = static["domain"]
        if domain["requested_bounds"] is not None:
            domain["requested_bounds"] = tuple(domain["requested_bounds"])
        domain["local_bounds"] = tuple(domain["local_bounds"])
        domain["effective_bounds"] = tuple(domain["effective_bounds"])
        domain["shape"] = tuple(domain["shape"])
        fp = static["footprints"]
        if fp is not None:
            for row in fp["buildings"]:
                row["original_base_range"] = tuple(row["original_base_range"])
            for row in fp["fallbacks"]:
                row["source_ids"] = tuple(row["source_ids"])
        return static

    @property
    def preparation_timings(self):
        """One-time seconds, copied on access; total includes its subphases.

        Native preparation includes binding transfer and lock wait. Add only
        total_seconds to the sum of run public_call_seconds for a series;
        teardown, caller sampling and file output are outside those totals.
        """
        return dict(self._preparation_timings)

    @property
    def closed(self):
        return self._runner is None

    @contextmanager
    def _operation(self):
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("PreparedWindModel is already in use")
        try:
            yield
        finally:
            self._lock.release()

    def _require_open(self):
        if self.closed:
            raise RuntimeError("PreparedWindModel is closed; call wind.prepare to create another model")

    def close(self):
        """Release the prepared model; repeated calls are harmless."""
        with self._operation():
            self._runner = None
            self._geometry = self._prepared = None
            self._static_metadata_json = None

    def __enter__(self):
        with self._operation():
            self._require_open()
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()

    def mixing_length(self, method: Literal["height", "wall_distance"] = "wall_distance") -> MixingLengthField:
        """Export full-domain geometry mixing length without solving wind.

        Works with turbulence disabled, including domains too shallow for
        QES-Turb's reference-height requirements. ``height`` is 0.4 times
        terrain-relative height. ``wall_distance`` uses exposed voxel faces,
        then blends back to height between 3H and 3.6H, where H is the highest
        voxelized solid above the lowest terrain. Domain edges are not walls.

        Geometry distances are computed lazily and cached for the most recent
        method. Matching turbulence preparation already supplies this cache.
        Switching methods replaces it without changing the turbulence model.
        Each call returns independent owned arrays; retain and reuse a field
        across wind directions to avoid repeated export copies. Metadata
        reports cache reuse and call/computation time separately from prepare.
        """
        started = time.perf_counter()
        with self._operation():
            self._require_open()
            if not isinstance(method, str) or method not in ("height", "wall_distance"):
                raise ValueError("method must be 'height' or 'wall_distance'")
            native = self._runner.mixing_length(0 if method == "height" else 1)
            metadata = dict(
                model_identity=native["model_identity"],
                native_build_identity=_qes.solver_policy_revision,
                method=method, units="m", von_karman=native["von_karman"],
                support="all physical fluid cell centres; solids NaN; no ghosts",
                geometry="prepared stair-step solid mask; domain edges are open",
                coordinates="local metres; add origin to recover the input global frame",
                geometry_reused=native["reused"],
                timings=dict(computation_seconds=native["computation_seconds"]),
            )
            result = MixingLengthField(
                values=native["values"], fluid=native["fluid"].astype(bool),
                x=native["x"], y=native["y"], z=native["z"], z_faces=native["z_faces"],
                origin=self._prepared.origin, crs=self._geometry.crs,
                resolution=self._prepared.resolution, method=method, metadata=metadata)
            metadata["timings"]["total_seconds"] = time.perf_counter() - started
            return result

    def run(self, profile: LogProfile | MeasuredProfile | PowerLawProfile | UniformProfile | None = None, *,
            speed: float | None = None, direction: float | None = None,
            solver: Solver | None = None) -> WindResult:
        """Solve one profile, or both speed/direction, on the prepared model.

        ``solver=None`` uses the preparation default. A per-call override can
        change precision, stopping criteria and monitoring without redoing
        geometry. Failures leave the model available for retry.

        Result timings cover this call only: city/native preparation are zero.
        Use ``preparation_timings`` for the one-time setup cost. The untouched
        raw solver record retains the native runner's original setup timer.
        """
        started = time.perf_counter()
        with self._operation():
            self._require_open()
            solver = self._solver if solver is None else solver
            if not isinstance(solver, Solver):
                raise TypeError("solver must be Solver")
            profile_spec = _resolve_condition(speed, direction, profile)
            for name, value in (("reference_height", self._reference_height),
                                ("roughness_length", self._roughness_length)):
                if getattr(profile_spec, name) != value:
                    raise ValueError(f"{name} must match the prepared model; call wind.prepare for new settings")
            exclusions = _check_and_warn(solver, profile_spec, self._turbulence)
            condition_started = time.perf_counter()
            domain = dict(self._prepared.domain)
            domain["vertical_grid"] = dict(self._prepared.domain["vertical_grid"])
            prepared = replace(self._prepared, domain=domain)
            _prepare_profile(prepared, profile_spec)
            condition_seconds = time.perf_counter() - condition_started
            result = _solve_prepared(self._geometry, prepared, profile_spec, solver,
                vertical_grid=self._vertical_grid, turbulence_spec=self._turbulence,
                height_policy=self._height_policy, _known_exclusions=exclusions, _runner=self._runner)
            # Domain/profile metadata is per-condition; terrain, footprint and
            # source records also need ownership independent of the snapshot.
            static = self._materialize_static_metadata()
            fresh_domain = static["domain"]
            fresh_domain["profile"] = prepared.domain["profile"]
            if "pedestrian_sampling" in prepared.domain["vertical_grid"]:
                fresh_domain["vertical_grid"]["pedestrian_sampling"] = prepared.domain["vertical_grid"]["pedestrian_sampling"]
            metadata = result.metadata
            metadata["domain"] = fresh_domain
            metadata["terrain"] = static["terrain"]
            metadata["ignored_city_objects"] = static["ignored_city_objects"]
            if static["footprints"] is not None:
                fp = static["footprints"]
                fresh_domain["footprints"] = fp
                metadata["footprints"] = fp
                metadata["solids"] = fp["solids"]
                metadata["buildings"] = [dict(row) for row in fp["buildings"]]
            if "near_contacts" in fresh_domain:
                metadata["near_contacts"] = list(fresh_domain["near_contacts"])
            timings = metadata["timings"]
            timings["city_preparation_seconds"] = 0.0
            timings["condition_preparation_seconds"] = condition_seconds
            if timings["native"] is not None:
                timings["native"]["preparation_seconds"] = 0.0
            timings["scopes"].update(
                public_call="PreparedWindModel.run: validation, profile preparation, native execution and output",
                city_preparation="zero; geometry and native setup are counted in model.preparation_timings",
                condition_preparation="profile metadata and layer evaluation; nested in public_call",
                native="native totals contain phase timers; preparation is zero here; the raw solver record retains its original setup timer")
            timings["public_call_seconds"] = time.perf_counter() - started
            return result

    def _run_plane_on_runner(self, runner, profile, *, extract_layer, also_local_turbulence=False,
                             num_threads=0, solver=None):
        """Internal single-layer solve on a caller-owned runner (model._operation held by caller)."""
        started = time.perf_counter()
        solver = self._solver if solver is None else solver
        if not isinstance(solver, Solver):
            raise TypeError("solver must be Solver")
        profile_spec = _resolve_condition(None, None, profile)
        for name, value in (("reference_height", self._reference_height),
                            ("roughness_length", self._roughness_length)):
            if getattr(profile_spec, name) != value:
                raise ValueError(f"{name} must match the prepared model; call wind.prepare for new settings")
        warnings_out = []
        exclusions = _check_solver_inputs(solver, profile_spec, self._turbulence)
        if exclusions:
            warnings_out.append((str(UnacceptedResultError(None, None, exclusions=exclusions)), self._turbulence))
        condition_started = time.perf_counter()
        domain = dict(self._prepared.domain)
        domain["vertical_grid"] = dict(self._prepared.domain["vertical_grid"])
        prepared = replace(self._prepared, domain=domain)
        _prepare_profile(prepared, profile_spec)
        condition_seconds = time.perf_counter() - condition_started
        local_turb_out = []
        result = _solve_prepared(
            self._geometry, prepared, profile_spec, solver,
            vertical_grid=self._vertical_grid, turbulence_spec=self._turbulence,
            height_policy=self._height_policy, _known_exclusions=exclusions,
            _runner=runner,
            _plane=(extract_layer, also_local_turbulence, num_threads),
            _local_turbulence_out=local_turb_out,
            _warnings_out=warnings_out,
        )
        timings = result.metadata["timings"]
        timings["city_preparation_seconds"] = 0.0
        timings["condition_preparation_seconds"] = condition_seconds
        if timings["native"] is not None:
            timings["native"]["preparation_seconds"] = 0.0
        timings["scopes"].update(
            public_call="PreparedWindModel.run: validation, profile preparation, native execution and output",
            city_preparation="zero; geometry and native setup are counted in model.preparation_timings",
            condition_preparation="profile metadata and layer evaluation; nested in public_call",
            native="native totals contain phase timers; preparation is zero here; the raw solver record retains its original setup timer")
        timings["public_call_seconds"] = time.perf_counter() - started
        local_turb = local_turb_out[0] if local_turb_out else None
        return result, local_turb, warnings_out


def _solve_prepared(geometry, prepared, profile, solver, *, vertical_grid=None,
                    turbulence_spec=None, height_policy="measured",
                    _known_exclusions=(), _runner=None, _experiment=None,
                    _plane=None, _local_turbulence_out=None, _warnings_out=None):
    """Solve a validated prepared domain and assemble the common result metadata."""
    runner = None
    try:
        adaptive = solver.mode == "adaptive"
        if profile is None:
            raise ValueError("Solving requires a known inflow profile")
        profile_record = prepared.domain["profile"]
        native_condition = _native_condition(profile_record)
        if profile_record["max_turning_deg"] > 45:
            msg = (f"Background profile turns {profile_record['max_turning_deg']:.1f} degrees across physical layers (>45 degrees); "
                   "building wakes follow each roof-level direction, including where lower layers turn.")
            if _warnings_out is not None:
                _warnings_out.append((msg, None))
            else:
                logger().warning(msg)
        native_solver = _native_solver(solver)
        if _calm_stop(solver, profile_record):
            native_solver.stop_rule = "multiplier_change"
        _known_exclusions = _check_eligibility(prepared, geometry, solver, turbulence_spec, _known_exclusions)
        runner = _new_runner(prepared, turbulence_spec) if _runner is None else _runner
        if _experiment is None:
            control_options = {} if solver.mode == "legacy" else {"control":solver._native(prepared.origin, geometry.crs)}
            if _plane is not None:
                extract_layer, also_local, num_threads = _plane
                control_options.update(
                    extract_layer=int(extract_layer),
                    also_local_turbulence=bool(also_local),
                    num_threads=int(num_threads),
                )
            native = runner.solve(native_condition, native_solver, **control_options)
        else:
            native = _research.solve(runner, native_condition, native_solver, solver, _experiment)
    finally:
        # Arrays already own their storage. A retained Python exception's
        # traceback must not retain the much larger prepared native domain.
        del runner, _runner
    diagnostics = SolveDiagnostics(**native["diagnostics"])
    record = native.get("control")
    failure = None
    if adaptive and not record["accepted"]:
        failure = UnacceptedResultError(diagnostics, record)
    elif not adaptive and solver.stop != "fixed" and not diagnostics.converged:
        # Fixed work is the requested outcome; a bounded deadline still warns below.
        failure = ConvergenceError(diagnostics, record, native.get("stop_estimate"))
    if failure is not None:
        if solver.raise_on_failure:
            raise failure
        if not _known_exclusions:
            if _warnings_out is not None:
                _warnings_out.append((str(failure), turbulence_spec))
            else:
                _warn_solver_outcome(str(failure), turbulence_spec)
    elif record is not None and record["termination_reason"] == "time_limit" and not _known_exclusions:
        msg = f"Wind solve reached time_limit after {diagnostics.iterations} iterations"
        if _warnings_out is not None:
            _warnings_out.append((msg, turbulence_spec))
        else:
            _warn_solver_outcome(msg, turbulence_spec)
    if _local_turbulence_out is not None and "local_turbulence" in native:
        _local_turbulence_out.append(native["local_turbulence"])
    return _result_from_native(native, diagnostics, geometry, prepared, solver,
        vertical_grid=vertical_grid, turbulence_spec=turbulence_spec,
        height_policy=height_policy, experimental=_experiment is not None)


def preview_grid(city, profile: LogProfile | MeasuredProfile | PowerLawProfile | UniformProfile | None = None, *,
                 speed: float | None = None, direction: float | None = None,
                 resolution: float = 2.0,
                 bounds: Bounds | tuple[float, float, float, float, float, float | None] | None = None,
                 horizontal_padding: float = 20.0,
                 vertical_clearance: float = 20.0, max_cells: int = 20_000_000,
                 terrain: Literal["flat"] | float | None = None,
                 height_policy: Literal["measured", "allow_estimated"] = "measured",
                 vertical_grid: VerticalGrid | None = None, turbulence: Turbulence | None = None,
                 footprints: Footprints | None = None, solver: Solver | None = None,
                 parameterizations: Parameterizations = Parameterizations()) -> GridPreview:
    """Inspect a uniform, explicit or automatic grid without QES wind arrays.

    ``footprints=Footprints(...)`` uses the same cleaning and final solid mapping
    as ``run``; details are in ``domain["footprints"]``.

    Geometry, terrain, bounds, clearance and cell limits use the same preparation
    as ``run``. Reference height and roughness use the same profile validation;
    reference height also constrains automatic domain bounds. Omitting inflow
    uses planning defaults (10 m reference, 0.1 m roughness) and records unknown
    inflow. To plan other values, provide LogProfile(1, 0, reference_height=...,
    roughness_length=...). No solver settings are needed. Axes are local metres; add origin
    for global coordinates. This does not predict occupancy or solver accuracy.

    ``turbulence=Turbulence()`` includes the QES reference-height layer margin. Automatic
    domains append a constant tail while retaining a valid wind-only grid;
    explicit bounds/faces are checked. Growth and any required regeneration
    are recorded in ``domain['turbulence']``.

    ``parameterizations`` does not change the grid; with an adaptive solver,
    non-default settings appear in the eligibility exclusions.
    """
    if solver is not None and not isinstance(solver,Solver):
        raise TypeError("solver must be Solver or None")
    turbulence_spec = _resolve_turbulence(turbulence)
    profile_spec = _resolve_condition(speed, direction, profile, allow_unknown=True)
    if solver is not None and solver.mode == "adaptive":
        if profile_spec is None:
            raise ValueError("Adaptive eligibility requires an explicit profile or speed/direction; grid-only preview remains available without solver")
        if profile_spec.reference["speed"] == 0:
            raise ValueError("Adaptive pedestrian acceptance is unavailable for calm wind")
    grid = _validate_grid(resolution, bounds, horizontal_padding, vertical_clearance, max_cells,
                          vertical_grid=vertical_grid)
    geometry, prepared = _prepare_city(city, profile_spec, grid, terrain, height_policy,
                                        turbulence=turbulence_spec is not None,
                                        footprints=footprints, parameterizations=parameterizations)
    nz, ny, nx = prepared.domain["shape"]
    spacing = np.float32(prepared.resolution)
    faces = np.asarray(prepared.domain["vertical_grid"]["effective_faces"], dtype=np.float32)
    solver_dz = (np.full(nz, spacing, dtype=np.float32) if prepared.dz_layers is None
                 else prepared.dz_layers.astype(np.float32))
    return GridPreview(uniform_centres(nx, spacing), uniform_centres(ny, spacing), cell_centres(faces), faces, solver_dz,
                       prepared.origin, geometry.crs, prepared.resolution, prepared.domain, prepared.terrain,
                       None if solver is None else _preflight_eligibility(prepared,geometry,solver,turbulence_spec))


def _prepare_city(city, profile, grid, terrain, height_policy, *, turbulence=False, footprints=None,
                  parameterizations=Parameterizations()):
    """Shared geometry and domain preparation for solving and grid preview."""
    if not isinstance(turbulence, bool):
        raise ValueError("turbulence must be a bool")
    if not isinstance(parameterizations, Parameterizations):
        raise TypeError("parameterizations must be Parameterizations")
    if terrain is not None and not (isinstance(terrain, str) and terrain == "flat"):
        terrain = number(terrain, "terrain elevation")
    # Without inflow, plan with the LogProfile defaults.
    reference_height = profile.reference_height if profile is not None else LogProfile.reference_height
    roughness_length = profile.roughness_length if profile is not None else LogProfile.roughness_length
    if footprints is not None:
        if not isinstance(footprints, Footprints):
            raise TypeError("footprints must be Footprints or None")
        from ._footprints import prepare_footprint_domain
        geometry, prepared = prepare_footprint_domain(city, height_policy, footprints,
            reference_height=reference_height, roughness_length=roughness_length,
            **grid, terrain=terrain, turbulence=turbulence)
    else:
        geometry = extract_city(city, height_policy)
        prepared = prepare_domain(geometry, reference_height=reference_height,
                                  roughness_length=roughness_length, **grid, terrain=terrain,
                                  turbulence=turbulence)
    contacts = near_contacts(geometry, prepared.resolution) if footprints is None else ()
    if contacts:
        logger().warning(
            "%d building pairs are closer than one grid cell; use Footprints for contact-aware preparation", len(contacts))
        prepared = replace(prepared, near_contacts=contacts,
                           domain=dict(prepared.domain, near_contacts=list(contacts)))
    parameterizations._apply(prepared.model)
    _prepare_profile(prepared, profile)
    return geometry, prepared


def _prepare_profile(prepared, profile):
    """Build exactly one record after canonical solids and the grid stabilize."""
    heights = None
    if profile is None:
        prepared.domain.update(profile=None, inflow="unknown")
    else:
        heights = None if isinstance(profile, LogProfile) else _layer_heights(prepared)
        try:
            prepared.domain["profile"] = _profile_record(profile, heights)
        except ValueError as error:
            growth = prepared.domain.get("turbulence", {})
            if "above last measurement" in str(error) and growth.get("raised"):
                added = growth.get("added_layers", 0)
                base_covered = (profile.heights[-1] >= growth["default_top"]
                    if not growth.get("lower_layers_preserved", True) else
                    added > 0 and heights[-added-1] <= profile.heights[-1])
                if base_covered:
                    requirements = json.dumps(prepared.domain["top_requirements"], allow_nan=False, sort_keys=True)
                    raise ValueError(f"{error}; turbulence domain growth raised the top from "
                        f"{growth['default_top']:.9g} m to {growth['effective_top']:.9g} m; "
                        f"top_requirements={requirements}") from error
            raise
    vertical = prepared.domain["vertical_grid"]
    if vertical["mode"] == "auto":
        centres = _layer_heights(prepared) if heights is None else heights
        vertical["pedestrian_sampling"] = _pedestrian_sampling(profile, centres,
            vertical["requested_settings"]["pedestrian_height"], prepared.domain["profile"])



def _resolve_condition(speed, direction, profile, *, allow_unknown=False):
    if profile is not None:
        if type(profile) not in PROFILE_TYPES:
            raise TypeError("profile must be LogProfile, MeasuredProfile, PowerLawProfile or UniformProfile")
        if speed is not None or direction is not None:
            raise ValueError("profile is mutually exclusive with speed and direction")
    elif allow_unknown and speed is None and direction is None:
        return None
    elif speed is None or direction is None:
        raise TypeError("Provide a profile or both speed and direction")
    else:
        profile = LogProfile(speed, direction)
    if profile.reference["speed"] > float(np.finfo(np.float32).max):
        raise ValueError("Reference speed must remain finite in float32")
    return profile


def _layer_heights(prepared):
    faces = np.asarray(prepared.domain["vertical_grid"]["effective_faces"], dtype=np.float32)
    return cell_centres(faces).astype(np.float64)


def _native_condition(profile_record):
    native = _qes.WindCondition()
    reference = profile_record["reference"]
    # The controller normalizes by the declared float64 speed. Narrowing for
    # Log evaluation remains native; do not feed the narrowed metadata back in.
    native.speed = reference["speed"]
    native.reference_height = reference["height"]
    native.direction = (profile_record["requested"]["direction"] if profile_record["kind"] == "log"
                        else reference["direction"] or 0.)
    if profile_record["kind"] != "log":
        table = profile_record["layer_table"]
        native.profile_kind = _qes.ProfileKind.layer_table
        native.layer_u, native.layer_v = table["u"], table["v"]
    return native


def _validate_grid(resolution, bounds, horizontal_padding, vertical_clearance, max_cells, *, vertical_grid=None):
    if vertical_grid is not None and not isinstance(vertical_grid, VerticalGrid):
        raise ValueError("vertical_grid must be a VerticalGrid.from_faces(...) or VerticalGrid.auto(...) specification, or None")
    values = dict(resolution=resolution, horizontal_padding=horizontal_padding, vertical_clearance=vertical_clearance)
    for name in ("resolution", "horizontal_padding", "vertical_clearance"):
        value = number(values[name], name, positive=name == "resolution")
        if value < 0:
            raise ValueError(f"{name} must be nonnegative")
        values[name] = value
    resolution = values["resolution"]
    max_cells = integer(max_cells,"max_cells",maximum=np.iinfo(np.int64).max)
    # Match the native coefficient check without overflowing float casts.
    limit = float(np.finfo(np.float32).max)
    if not math.sqrt(1 / limit) <= resolution <= math.sqrt(limit):
        raise ValueError("resolution cannot form finite float32 solver coefficients")
    # Near these limits, narrowing can cross the boundary. Check the actual
    # native operations so preview cannot accept a grid rejected by prepare.
    squared, coefficient = spacing_coefficient(resolution)
    if not np.isfinite(squared) or squared <= 0 or not np.isfinite(coefficient):
        raise ValueError("resolution cannot form finite float32 solver coefficients")
    if bounds is not None:
        coordinates = bounds
        if isinstance(coordinates, Bounds):
            coordinates = (coordinates.xmin, coordinates.ymin, coordinates.zmin,
                           coordinates.xmax, coordinates.ymax, coordinates.zmax)
        try:
            coordinates = tuple(coordinates)
            if len(coordinates) != 6:
                raise ValueError("bounds must contain six coordinates")
            coordinates = tuple(None if i == 5 and value is None else number(value, "bounds")
                                for i, value in enumerate(coordinates))
        except TypeError as error:
            raise ValueError("bounds must contain six finite coordinates") from error
        if any(coordinates[i + 3] is not None and coordinates[i + 3] <= coordinates[i] for i in range(3)):
            raise ValueError("bounds must be (xmin, ymin, zmin, xmax, ymax, zmax) with positive extents")
        bounds = coordinates
    return dict(**values, bounds=bounds, max_cells=max_cells, vertical_grid=vertical_grid)


def _check_solver_inputs(solver, profile, turbulence):
    """Input-only scope checks; native code remains authoritative at runtime."""
    if solver.mode != "adaptive":
        return []
    if profile.reference["speed"] == 0:
        raise ValueError("Adaptive pedestrian acceptance is unavailable for calm wind")
    kind = _qes.ProfileKind.log if isinstance(profile,LogProfile) else _qes.ProfileKind.layer_table
    exclusions = _qes._pedestrian_input_exclusions(kind,_native_solver(solver),turbulence is not None)
    if exclusions and solver.raise_on_failure:
        raise UnacceptedResultError(None, None, exclusions=exclusions)
    return exclusions


def _warn_solver_outcome(message, turbulence):
    if turbulence is not None:
        message += "; requested turbulence is screening output based on this mean wind"
    logger().warning(message)


def _native_solver(solver):
    options=_qes.SolverOptions()
    options.tolerance,options.max_iterations=solver.tolerance,int(solver.max_iterations)
    options.precision=solver.precision
    if solver.relaxation == "grid":
        options.grid_relaxation=True
    elif solver.relaxation is not None:
        options.relaxation=solver.relaxation
    options.stop_rule,options.velocity_tolerance=str(solver.stop),solver.velocity_tolerance
    options.method=solver.method
    return options


def _native_turbulence(turbulence):
    if turbulence is None:
        return None
    settings = _qes.TurbulenceSettings()
    settings.enabled = True
    settings.fixed_horizontal_span = turbulence.horizontal_gradient == "fixed_8m"
    settings.mixing_length_method = turbulence.qes_method
    settings.mixing_length_bound = turbulence.mixing_length_bound or 0.0
    settings.inflow_tke_heights, settings.inflow_tke_values = turbulence._native_table()
    return settings


def _preflight_eligibility(prepared,geometry,solver,turbulence):
    view=dict(mode=solver.mode,policy=solver.policy,exclusions=[],pending_runtime_checks=[])
    if solver.mode!="adaptive":
        return view
    view.update(_qes._pedestrian_preflight(prepared.grid,prepared.model,
        _native_condition(prepared.domain["profile"]),_native_solver(solver),
        solver._native(prepared.origin,geometry.crs),**prepared.arrays,
        dz_layers=prepared.dz_layers,turbulence=_native_turbulence(turbulence)))
    return view


# Imported last: geometry imports this module lazily. No geometry work is done by run/preview_grid.
from .geometry import check_geometry  # noqa: E402
