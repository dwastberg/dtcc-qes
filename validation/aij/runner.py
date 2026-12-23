"""Run one RunSpec through dtcc-qes and record the probe values with provenance.

A record (``<key>.json``) holds the spec, provenance, grid, solver diagnostics,
timings and the probe values; the probe-height plane goes to ``<key>.npz``.
Monitor runs add the probe-speed history at every checkpoint. Cases A and B
also store the other measured section heights and the vertical centre plane
(y = 0) in the ``.npz``, and the centreline speeds near the ground in the record.
"""

import hashlib
import json
import os
import platform
import resource
import subprocess
import time
from dataclasses import asdict
from functools import lru_cache
from pathlib import Path

import numpy as np
import shapely

from . import (
    ROOT, CASE_A_XLS, CASE_B_XLS, CASE_C_XLS, CASE_D_DXF, CASE_D_XLS, CASE_E_DXF, CASE_E_XLS,
    case_ab, case_c, case_d, case_e, cityutil, grids, inflow, sampling, tables,
)
from .runspec import FINE_TOP, MAX_ASPECT, RunSpec

RECORD_SCHEMA = "aij-run-v2"
REPO = ROOT.parent
# Modules whose code changes a run's output; report and metrics code is deliberately excluded.
RUN_MODULES = ("case_ab", "case_c", "case_d", "case_e", "cityutil", "conventions", "dxf", "grids", "inflow", "prisms",
               "runner", "runspec", "sampling", "tables")
XLS = {"A": CASE_A_XLS, "B": CASE_B_XLS, "C": CASE_C_XLS, "D": CASE_D_XLS, "E": CASE_E_XLS}
# Cases A and B: heights [m] of the centreline (y = 0) speeds kept in the record, for the reattachment
# lengths (the lowest wake points of the vertical sections), and the spacing of those samples.
CENTRELINE_HEIGHTS = {"A": (2.0,), "B": (0.8, 2.0)}
CENTRELINE_STEP = 0.25
# Cases D and E: heights [m] of the extra k planes for the approach-turbulence profile check (P1b's height
# check, OPENFOAM_RESULTS_PLAN.md B1); the 2 m probe plane is the first level. Linear in z.
K_PROFILE_HEIGHTS = (5.0, 10.0, 20.0, 40.0)
K_PROFILE_CASES = ("D", "E")


def _sha256_files(paths) -> str:
    digest = hashlib.sha256()
    for path in sorted(paths, key=lambda p: Path(p).name):
        digest.update(str(Path(path).name).encode())
        digest.update(Path(path).read_bytes())
    return digest.hexdigest()


@lru_cache(maxsize=1)
def fingerprint() -> str:
    """Hash reference inputs, execution sources and the loaded extension."""
    import dtcc_qes
    from dtcc_qes import _qes
    package = Path(dtcc_qes.__file__).parent
    paths = [ROOT / "aij" / f"{name}.py" for name in RUN_MODULES]
    paths.extend([*XLS.values(), CASE_D_DXF, CASE_E_DXF])
    paths += sorted(package.glob("*.py"))
    # Editable Python sources and the imported native extension can live in
    # different directories. Hash the actual imported module exactly once.
    paths.append(Path(_qes.__file__))
    return _sha256_files(paths)


def native_identity() -> dict:
    from dtcc_qes import _qes
    path = Path(_qes.__file__).resolve()
    return dict(path=str(path), sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def git_state() -> dict:
    def git(*args):
        return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True).stdout.strip()
    return dict(revision=git("rev-parse", "HEAD"),
                dirty=bool(git("status", "--porcelain", "--", "src", "CMakeLists.txt", "pyproject.toml")))


@lru_cache(maxsize=8)
def city(case: str, state: str = "-", variant: str = "exact"):
    """The City of a case in the dtcc-qes input contract (``cityutil.qes_city``)."""
    if case == "C":
        return cityutil.qes_city(case_c.build_case_c(state).city)
    if case == "D":
        return cityutil.qes_city(case_d.build_case_d().city)
    if case in ("A", "B"):
        return cityutil.qes_city(case_ab.build_case_ab(case).city)
    if variant == "slabs_filled":
        return cityutil.qes_city(cityutil.fill_slabs(case_e.build_case_e(state).city))
    build = case_e.build_case_e if variant == "exact" else case_e.build_case_e_qes
    return cityutil.qes_city(build(state).city)


def city_digest(city_) -> str:
    """Hash of the footprints and heights dtcc-qes receives (ids, exact WKB, heights)."""
    digest = hashlib.sha256()
    for id_, polygon, height in sorted(cityutil.footprints(city_), key=lambda row: row[0]):
        digest.update(id_.encode())
        digest.update(shapely.to_wkb(polygon))
        digest.update(np.float64(height).tobytes())
    return digest.hexdigest()


def inputs(spec: RunSpec) -> dict:
    """Everything wind.run needs for ``spec``, plus the probes and the reference speed."""
    from dtcc_qes import wind
    city_ = city(spec.case, spec.state, spec.city)
    rows = cityutil.footprints(city_)
    polygons, heights = [p for _, p, _ in rows], np.array([h for _, _, h in rows])
    data, probes = _tables(spec.case)
    options = {}
    if spec.inflow in ("measured", "canopy", "canopy_exp", "district"):
        options.update(interpolation=spec.interpolation, roughness_length=spec.ground_roughness)
    if spec.inflow == "canopy":
        options.update(canopy_roughness=spec.canopy_roughness, blending_height=spec.blending_height)
    if spec.inflow == "district":
        options.update(canopy_roughness=spec.canopy_roughness, blending_height=spec.blending_height,
                       district_weight=spec.district_weight)
    if spec.inflow == "canopy_exp":
        options.update(canopy_attenuation=spec.canopy_attenuation, blending_height=spec.blending_height)
    profile = inflow.profile(data, spec.inflow, spec.direction, **options)
    # K is normalised by the approach flow; it differs from the run's inflow only for "canopy".
    normaliser = inflow.approach_profile(data, spec.inflow, spec.direction, **options)
    # Case E states share one vertical grid (that of "after"), so they differ only in the buildings.
    top_heights = [60.0] if spec.case == "E" else [40.0] if spec.case == "C" else heights
    top = grids.required_top(top_heights, spec.clearance, data.reference["height"])
    layer = spec.probe_layer
    faces = grids.vertical_faces(layer, top, FINE_TOP[spec.case], centre=grids.layer_centre(spec.case, layer),
                                 growth=grids.GROWTH if spec.vertical == "stretched" else None,
                                 max_dz=MAX_ASPECT * layer)
    solver = dict(tolerance=spec.tolerance, max_iterations=spec.max_iterations, precision=spec.precision)
    # The stop rule is always explicit: wind.Solver() defaults to the velocity rule since
    # SOLVER_STOP_RULE.md stage 2, and a RunSpec at its defaults means the multiplier rule.
    solver.update({name: getattr(spec, name) for name in ("relaxation", "stop", "velocity_tolerance", "method")})
    if spec.monitor:
        xy = probes.xyz[:, :2]
        region = (float(xy[:, 0].min() - 10), float(xy[:, 0].max() + 10),
                  float(xy[:, 1].min() - 10), float(xy[:, 1].max() + 10))
        receptors = tuple(wind.Receptor(f"p{i}", float(x), float(y), float(z), required=False)
                          for i, (x, y, z) in zip(probes.ids, probes.xyz))
        checkpoints = spec.max_iterations // spec.checkpoint_interval + 2
        solver.update(max_solve_seconds=86400.0, checkpoint_interval=spec.checkpoint_interval,
                      monitor=wind.MonitorSpec(region=region, heights=(), receptors=receptors, frame="world",
                                               history_limit=checkpoints, memory_limit_bytes=512 * 2 ** 20))
    return dict(
        city=city_, polygons=polygons, probes=probes, profile=profile,
        reference_speed=inflow.reference_speed(normaliser),
        run=dict(resolution=spec.resolution, bounds=grids.horizontal_bounds(spec.case, polygons, spec.padding,
                                                                            spec.downstream),
                 vertical_grid=wind.VerticalGrid.from_faces(faces), solver=wind.Solver(**solver),
                 turbulence=(wind.Turbulence(**inflow.turbulence_options(data),
                                             horizontal_gradient=spec.horizontal_gradient) if spec.turbulence_inflow
                             else wind.Turbulence(horizontal_gradient=spec.horizontal_gradient) if spec.turbulence
                             else None),
                 parameterizations=spec.parameterization_spec(),
                 footprints=None if spec.min_detail is None else wind.Footprints(
                     min_detail=spec.min_detail, exposed_faces=True, fallback="error"),
                 vertical_clearance=spec.clearance, max_cells=spec.max_cells))


def _tables(case: str):
    """(inflow table, probe points) of a case."""
    if case in ("A", "B"):
        return tables.load_inflow_ab(case), tables.load_points_ab(case)
    if case == "C":
        return tables.load_inflow_c(), tables.load_points_c()
    if case == "D":
        return tables.load_inflow_d(), tables.load_points_d()
    return tables.load_inflow_e(), tables.load_points_e()


def _isolated_fields(result, case: str, uref: float) -> tuple[dict, dict]:
    """Cases A and B: the centreline speeds (record) and the section planes and centre plane (arrays).

    Section planes (``plane_<z>_*``) are interpolated linearly in z, in m/s. The
    centre plane is sampled trilinearly at y = 0 on the cell centres in x and z,
    up to 2.5 H, as velocity / U_ref and k / U_ref².
    """
    x = np.asarray(result.x, dtype=np.float64) + result.origin[0]
    z = np.asarray(result.z, dtype=np.float64)
    behind = x[x > case_ab.size(case)[0] / 2]
    line = np.arange(np.ceil(behind[0] / CENTRELINE_STEP) * CENTRELINE_STEP, behind[-1], CENTRELINE_STEP)
    centreline = {}
    for height in CENTRELINE_HEIGHTS[case]:
        points = np.column_stack([line, np.zeros_like(line), np.full_like(line, height)])
        sample = result.sample_points(points, "linear", frame="global")
        centreline[f"{height:g}"] = dict(x=line, u=np.where(sample.valid, sample.velocity[:, 0] / uref, np.nan))
    arrays = {}
    measured = tables.load_results_ab(case)
    heights = sorted({float(z_) for s, z_ in zip(measured.section, measured.xyz[:, 2]) if s != "vertical"})
    for height in heights:
        plane = result.sample(height, "linear")  # the 2 m plane too: its height is a face here, not a centre
        arrays[f"plane_{height:g}_velocity"] = plane.velocity.astype(np.float32)
        arrays[f"plane_{height:g}_valid"] = plane.valid
    zc = z[z <= 2.5 * case_ab.size(case)[2]]
    xx, zz = np.meshgrid(x, zc)
    points = np.column_stack([xx.ravel(), np.zeros(xx.size), zz.ravel()])
    sample = result.sample_points(points, "linear", frame="global")
    shape = xx.shape
    arrays.update(centre_x=x, centre_z=zc, centre_valid=sample.valid.reshape(shape),
                  centre_velocity=(sample.velocity / uref).reshape(*shape, 3).astype(np.float32))
    if sample.stress is not None:
        k = np.where(sample.stress_valid, sampling.k_from_stress(sample.stress), np.nan) / uref ** 2
        arrays["centre_k"] = k.reshape(shape).astype(np.float32)
    return centreline, arrays


def _wake_scalar(sample, heights, table, rule_k, uref) -> dict:
    """Wake code 3 (WAKE_UPDATE_V2.md): the scalar speed √(|U|² + 2k)/U_ref with k = k_in (1 - D)² + k_w.

    ``K_scalar_wake`` takes k_in from the tunnel inflow table, interpolated in log
    height at the probe; ``K_scalar_wake_rule`` from the run's default, 5.5 u*²
    with u* fitted to the inflow profile.
    """
    deficit, wake_tke = sample["wake_deficit"], sample["wake_tke"]
    table_k = np.interp(np.log(np.asarray(heights, dtype=np.float64)), np.log(table.heights), table.k)
    speed2 = sample["speed"] ** 2
    out = dict(wake_deficit=deficit, wake_tke=wake_tke, k_inflow_table=table_k)
    for name, inflow in (("K_scalar_wake", table_k), ("K_scalar_wake_rule", rule_k)):
        out[name] = np.sqrt(speed2 + 2 * (inflow * (1 - deficit) ** 2 + wake_tke)) / uref
    return out


def _k_profile(result, plane) -> dict:
    """k = ½ tr(stress) on horizontal planes at ``K_PROFILE_HEIGHTS``, on the probe plane's x/y centres.

    Cells whose sample or stress is invalid are NaN; ``k_profile_valid`` keeps the sample validity.
    """
    layers, valid = [], []
    for height in K_PROFILE_HEIGHTS:
        layer = result.sample(height, "linear")
        if layer.stress is None or layer.velocity.shape[:2] != plane.velocity.shape[:2]:
            raise ValueError(f"The k plane at {height:g} m does not match the probe plane")
        ok = layer.valid & np.asarray(layer.stress_valid, dtype=bool)
        k = 0.5 * (layer.stress[..., 0] + layer.stress[..., 3] + layer.stress[..., 5])
        layers.append(np.where(ok, k, np.nan).astype(np.float32))
        valid.append(ok)
    return dict(k_profile_heights=np.array(K_PROFILE_HEIGHTS, dtype=np.float64), k_profile=np.stack(layers),
                k_profile_valid=np.stack(valid))


def _peak_rss() -> int:
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(rss if platform.system() == "Darwin" else rss * 1024)


def _history(record, reference_speed) -> dict:
    checkpoints = record["checkpoint_history"]
    iterations = [c["iteration"] for c in checkpoints]
    k = [[float(np.linalg.norm(r["sample"]["velocity"])) / reference_speed if r["sample"]["valid"] else None
          for r in c["receptors"]] for c in checkpoints]
    return dict(iterations=iterations, K=k, truncated=bool(record.get("history_truncated")))


def run(spec: RunSpec) -> tuple[dict, dict]:
    """Solve ``spec``; return the JSON record and the probe-height plane arrays."""
    from dtcc_qes import _qes, wind
    started = time.perf_counter()
    args = inputs(spec)
    result = wind.run(args["city"], args["profile"], **args["run"])
    wall = time.perf_counter() - started
    probes, uref = args["probes"], args["reference_speed"]
    sample = sampling.probe_sample(result, probes.xyz)
    if spec.case in ("A", "B"):
        wall_distance = case_ab.surface_distance(probes.xyz, spec.case)
    else:
        wall_distance = sampling.wall_distance(probes.xyz[:, :2], args["polygons"])
    probe = dict(ids=probes.ids, xyz=probes.xyz, wall_distance=wall_distance,
                 velocity=sample["velocity"], speed=sample["speed"], K=sample["speed"] / uref,
                 K_min=sample["speed_min"] / uref, K_max=sample["speed_max"] / uref,
                 method=sample["method"], sampled=sample["sampled"], radius=sample["radius"],
                 sampling_provenance=sample['sampling_provenance'])
    if "k" in sample:
        probe.update(k=sample["k"], K_scalar=np.sqrt(sample["speed"] ** 2 + 2 * sample["k"]) / uref,
                     stress=sample['stress'],stress_valid=sample['stress_valid'])
    if "wake_deficit" in sample:
        probe.update(_wake_scalar(sample, probes.xyz[:, 2], _tables(spec.case)[0],
                                  result.metadata["wake"]["inflow_tke"]["value"], uref))
    metadata = result.metadata
    footprints = metadata.get("footprints")
    record = dict(
        schema=RECORD_SCHEMA, key=spec.key, name=spec.name, spec=spec.to_dict(), fingerprint=fingerprint(),
        native=native_identity(),
        provenance=dict(git=git_state(), versions=metadata["versions"], environment=result.solver["environment"],
                        solver_policy_revision=_qes.solver_policy_revision, model=metadata["model"],
                        turbulence_numerics=metadata.get("turbulence", {}).get("numerics_version"),
                        city_digest=city_digest(args["city"]),
                        xls_sha256=cityutil.sha256(XLS[spec.case]),
                        omp_num_threads=os.environ.get("OMP_NUM_THREADS"), host=platform.node()),
        grid=dict(shape=list(result.velocity.shape[:3]), cells=int(np.prod(result.velocity.shape[:3])),
                  origin=list(result.origin), resolution=float(result.resolution),
                  z_faces=np.asarray(result.z_faces).tolist(), effective_bounds=metadata["domain"]["effective_bounds"]),
        profile=dict(kind=spec.inflow, reference_height=args["profile"].reference_height,
                     reference_speed=uref, roughness_length=args["profile"].roughness_length),
        diagnostics=asdict(result.diagnostics), qualification=result.qualification,
        timings=metadata["timings"], wall_seconds=wall,
        footprints=None if footprints is None else dict(counts=footprints["counts"], fallbacks=footprints["fallbacks"]),
        ignored_city_objects=metadata["ignored_city_objects"],
        probes=probe)
    if spec.monitor:
        record["history"] = _history(result.solver["record"], uref)
    if "stop_estimate" in result.solver:
        record["stop_estimate"] = result.solver["stop_estimate"]
    plane = result.sample(grids.PROBE_HEIGHT, "nearest")
    arrays = dict(x=plane.x.astype(np.float64) + result.origin[0], y=plane.y.astype(np.float64) + result.origin[1],
                  velocity=plane.velocity.astype(np.float32), valid=plane.valid, reference_speed=np.float64(uref),
                  sampled_height=np.float64(plane.sampled_height))
    if plane.stress is not None:
        stress = plane.stress
        arrays["k"] = (0.5 * (stress[..., 0] + stress[..., 3] + stress[..., 5])).astype(np.float32)
        if spec.case in K_PROFILE_CASES:
            arrays.update(_k_profile(result, plane))
    if spec.case in ("A", "B"):
        record["centreline"], extra = _isolated_fields(result, spec.case, uref)
        arrays.update(extra)
    record["peak_rss_bytes"] = _peak_rss()
    return record, arrays


def _clean(value):
    if isinstance(value, dict):
        return {str(k): _clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean(v) for v in value]
    if isinstance(value, np.ndarray):
        return _clean(value.tolist())
    if isinstance(value, (np.floating, float)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def write(record: dict, arrays: dict, directory: Path) -> Path:
    """Write ``<key>.npz`` then ``<key>.json`` atomically; the JSON marks the run complete."""
    directory.mkdir(parents=True, exist_ok=True)
    key = record["key"]
    tmp = directory / f".{key}.npz.tmp"
    with open(tmp, "wb") as handle:
        np.savez_compressed(handle, **arrays)
    os.replace(tmp, directory / f"{key}.npz")
    tmp = directory / f".{key}.json.tmp"
    tmp.write_text(json.dumps(_clean(record), indent=1, allow_nan=False) + "\n")
    os.replace(tmp, directory / f"{key}.json")
    return directory / f"{key}.json"


def load(directory: Path, key: str) -> dict | None:
    path = Path(directory) / f"{key}.json"
    if path.is_file() and path.with_suffix(".npz").is_file():
        return read_record(json.loads(path.read_text()))
    return None


def read_record(record):
    """Read v1/v2 records without inventing unavailable historical support."""
    if record.get('schema') not in ('aij-run-v1',RECORD_SCHEMA):
        raise ValueError('Unsupported AIJ run record schema')
    probes=dict(record['probes'])
    probes['sampling_provenance']=sampling.provenance(probes)
    return {**record,'probes':probes}
