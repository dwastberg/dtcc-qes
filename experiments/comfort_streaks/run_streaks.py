"""Run one offline 16-direction Lawson 2019 comfort assessment and capture planes."""
import argparse
from contextlib import ExitStack
from dataclasses import asdict
import json
import os
from pathlib import Path
import platform
from threading import Event, Thread
from time import perf_counter
from unittest.mock import patch

import numpy as np
import shapely
from dtcc_core import datasets
from dtcc_core.model import City
from dtcc_qes import _qes, comfort_dataset as cd
from dtcc_qes._comfort_weather import WindClimate
from dtcc_qes.parameterizations import Parameterizations
from dtcc_qes.result import WindResult

if __package__:
    from .freeze_inputs import BOUNDS, HERE, digest, request
else:
    from freeze_inputs import BOUNDS, HERE, digest, request


def offline(folder, args):
    manifest = json.loads((folder / "manifest.json").read_text())
    if (manifest["bounds"], manifest["start"], manifest["end"], manifest["source"], manifest["weather_source"]) != (
            BOUNDS, args.start, args.end, args.source, args.weather_source):
        raise ValueError("Frozen input request differs")
    for name, expected in manifest["sha256"].items():
        if digest(folder / name) != expected:
            raise ValueError(f"Frozen input hash differs for {name}")
    city = City()
    city.from_proto((folder / "city.dtcc").read_bytes())
    with np.load(folder / "weather.npz") as data:
        weather = json.loads((folder / "weather.json").read_text())
        climate = WindClimate(**data, **weather, context=None)
    if not np.array_equal(climate.times, np.arange(np.datetime64(args.start), np.datetime64(args.end),
                                                    np.timedelta64(1, "h"))):
        raise ValueError("Weather timestamps differ from declared hourly period")
    return manifest, city, climate


def timed_run(original, model, profile, timings):
    """Observe native phase start timestamps at 5 ms intervals on the two specified directions."""
    done = Event()
    phases = {}
    def observe():
        while not done.wait(.005):
            progress = model._runner._progress
            phase = progress["phase"]
            if phase == "parameterization" or (phase == "rhs" and "parameterization" in phases):
                phases.setdefault(phase, progress["elapsed_seconds"] - progress["phase_seconds"])
            if "rhs" in phases:
                return
    thread = Thread(target=observe)
    thread.start()
    try:
        result = original(model, profile)
    finally:
        done.set()
        thread.join()
    timings[str(profile.direction)] = phases.get("rhs", np.nan) - phases.get("parameterization", np.nan)
    return result


class EdgesComplete(Exception):
    """The two requested buffered-domain planes have been captured."""


def capture(resolution, blend, out, inputs, timing_only=False, edges_only=False):
    started = perf_counter()
    args = request(resolution)
    native_hash = digest(Path(_qes.__file__))
    manifest, city, climate = offline(inputs, args)
    directions = [247.5, 270.] if edges_only else list(map(float, cd.DIRECTIONS))
    edge_flags, edge_speeds = [], []
    edge_axes = {}
    planes = {k: [] for k in ("flags", "valid", "stress_valid", "horizontal_speed", "sigma")}
    footprint_rings = []
    records, phase_timings = [], {}
    plan, sample, run, assess = cd.plan_footprint_domain, WindResult.sample, cd.wind.PreparedWindModel.run, cd.comfort.assess
    settings = Parameterizations(wake_blend=blend)
    def with_settings(*args, **kwargs):
        geometry, domain = plan(*args, **kwargs)
        settings._apply(domain.model)
        footprint_rings.extend(geometry.rings)
        return geometry, domain

    def solve(model, profile):
        if timing_only and profile.direction in (247.5, 270.):
            result = timed_run(run, model, profile, phase_timings)
        else:
            result = run(model, profile)
        effective = result.metadata["model"]
        if (effective["wake_blend"] != blend or effective["parameterizations"]["wake_blend"] != blend
                or effective["wake_flag"] != 2):
            raise ValueError(f"Incorrect effective wake settings for {profile.direction:g}")
        if not result.diagnostics.converged:
            raise ValueError(f"Direction {profile.direction:g} failed to converge")
        records.append(dict(direction=profile.direction, model=effective, diagnostics=asdict(result.diagnostics),
                            solver=result.solver["spec"], timings=result.metadata["timings"]))
        if resolution == 1 and not timing_only and profile.direction in (247.5, 270.):
            k = int(np.argmin(abs(result.z.astype(float) - 1.5)))
            if result.z[k] != 1.5:
                raise ValueError("Unexpected full-field pedestrian level")
            v = result.velocity[k]
            edge_speeds.append(np.hypot(v[..., 0], v[..., 1]))
            edge_flags.append(result.cell_flags[k].copy())
            edge_axes.update(x=result.x.astype(float) + result.origin[0], y=result.y.astype(float) + result.origin[1])
            if edges_only and len(edge_flags) == 2:
                raise EdgesComplete
        return result

    def pedestrian_plane(result, height, **kwargs):
        value = sample(result, height, **kwargs)
        x = value.x.astype(float) + result.origin[0]
        y = value.y.astype(float) + result.origin[1]
        cells = np.ix_((y >= BOUNDS[1]) & (y < BOUNDS[3]), (x >= BOUNDS[0]) & (x < BOUNDS[2]))
        k = int(np.argmin(abs(result.z.astype(float) - height)))
        if value.sampled_height != height or result.z[k] != height:
            raise ValueError("Sampled pedestrian height differs")
        planes["flags"].append(result.cell_flags[k][cells])
        planes["valid"].append(value.valid[cells])
        planes["stress_valid"].append(value.stress_valid[cells])
        v = value.velocity[cells]
        planes["horizontal_speed"].append(np.hypot(v[..., 0], v[..., 1]))
        planes["sigma"].append(value.streamwise_std[cells])
        return value

    def with_mean_only(speeds, directions, fields, field_directions, reference, criterion, **kwargs):
        result = assess(speeds, directions, fields, field_directions, reference, criterion, **kwargs)
        mean = assess(speeds, directions, fields, field_directions, reference, criterion,
                      times=kwargs["times"], height=kwargs["height"])
        shape = np.shape(planes["flags"])
        planes["mean_only"] = mean.comfort.reshape(shape[1:])
        planes["mean"] = fields.reshape(shape)
        planes["gem"] = kwargs["gem_fields"].reshape(shape)
        return result

    out.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        for obj, name, func in ((cd, "fetch_climate", lambda *a: climate),
                                (cd, "_buffered_city", lambda *a: (city, manifest["fetch_bounds"], manifest["buffer_m"])),
                                (cd, "plan_footprint_domain", with_settings), (cd.wind.PreparedWindModel, "run", solve)):
            stack.enter_context(patch.object(obj, name, func))
        if edges_only:
            stack.enter_context(patch.object(cd, "DIRECTIONS", directions))
        if not timing_only and not edges_only:
            stack.enter_context(patch.object(WindResult, "sample", pedestrian_plane))
            stack.enter_context(patch.object(cd.comfort, "assess", with_mean_only))
        build_started = perf_counter()
        try:
            result = datasets.qes_wind_comfort(**args.model_dump())
        except EdgesComplete:
            if not edges_only:
                raise
        finished = perf_counter()
        elapsed = finished - started if timing_only else finished - build_started
    if [r["direction"] for r in records] != directions:
        raise ValueError("Unexpected meteorological directions")
    if edge_flags:
        np.savez_compressed(out / "edges.npz", **edge_axes, flags=edge_flags, horizontal_speed=edge_speeds,
                            directions=[247.5, 270.])
        edge_meta = dict(input_hashes=manifest["sha256"], wake_blend=blend, native_sha256=native_hash,
                         directions=[r for r in records if r["direction"] in (247.5, 270.)],
                         planes_sha256=digest(out / "edges.npz"))
        (out / "edges.json").write_text(json.dumps(edge_meta, indent=2) + "\n")
    if edges_only:
        return
    processing = result.dataset_context.provenance.processing_steps[-1]
    metadata = dict(schema=1, resolution=resolution, wake_blend=blend, input_hashes=manifest["sha256"],
                    native_sha256=native_hash, args=args.model_dump(mode="json"), platform=platform.platform(),
                    machine=platform.machine(), omp_num_threads=os.environ.get("OMP_NUM_THREADS"), directions=records,
                    domain=processing["domain"], wall_seconds=elapsed, parameterization_seconds=phase_timings)
    if timing_only:
        if len(phase_timings) != 2 or not all(np.isfinite(list(phase_timings.values()))):
            raise ValueError(f"Could not observe parameterization and RHS phases: {phase_timings}")
        (out / "timing.json").write_text(json.dumps(metadata, indent=2) + "\n")
        return
    x, y = np.unique(result.points[:, 0]), np.unique(result.points[:, 1])
    xx, yy = np.meshgrid(x, y)
    if not np.array_equal(np.c_[xx.ravel(), yy.ravel()], result.points[:, :2]):
        raise ValueError("Published cells are not in expected global grid order")
    tree = shapely.STRtree([shapely.Polygon(ring) for ring in footprint_rings])
    _, distance = tree.query_nearest(shapely.points(xx.ravel(), yy.ravel()), all_matches=False, return_distance=True)
    planes.update(x=x, y=y, directions=directions, footprint_distance=distance.reshape(xx.shape),
                  comfort=result.field("comfort").values.reshape(xx.shape),
                  assessed=result.field("valid").values.reshape(xx.shape).astype(bool))
    np.savez_compressed(out / "planes.npz", **planes)
    metadata["planes_sha256"] = digest(out / "planes.npz")
    (out / "capture.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resolution", type=int, choices=(1, 2), required=True)
    parser.add_argument("--wake-blend", type=float, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, default=HERE / "inputs")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--timing-only", action="store_true")
    mode.add_argument("--edges-only", action="store_true", help="Capture 247.5° and 270° over the full 1 m buffered domain")
    args = parser.parse_args()
    if args.edges_only and args.resolution != 1:
        parser.error("--edges-only requires 1 m resolution")
    capture(args.resolution, args.wake_blend, args.out, args.inputs, args.timing_only, args.edges_only)
