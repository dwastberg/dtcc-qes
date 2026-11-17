"""Solve the AIJ baseline runs in-process and cache the full 3D fields the transport prototype needs.

Usage: uv run --frozen --group validate python research/transport_field/fields.py D E C
Nothing in src/ or validation/ is changed. Turbulence is off (it does not affect the velocity).
"""
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "validation"))
CACHE = Path(__file__).resolve().parent / "cache"


def specs(case, resolution=2.0):
    from aij import campaigns
    if case == "C":
        out = campaigns.c_baseline(resolution)
    elif case in ("A", "B"):
        out = [s for s in campaigns.ab_baseline(resolution) if s.case == case]
    else:
        out = [s for s in campaigns.baseline(resolution) if s.case == case]
    return [replace(s, turbulence=False) for s in out]


def name(spec):
    return f"{spec.case}_{spec.state}_{spec.label}_r{spec.resolution:g}".replace(" ", "").replace(".", "p")


def solve(spec):
    from aij import runner, sampling
    from dtcc_qes import wind, profiles
    args = runner.inputs(spec)
    started = time.perf_counter()
    result = wind.run(args["city"], args["profile"], **args["run"])
    seconds = time.perf_counter() - started
    probes, uref = args["probes"], args["reference_speed"]
    sample = sampling.probe_sample(result, probes.xyz)
    z = np.asarray(result.z, dtype=np.float64)
    u, v = profiles.evaluate(args["profile"], z)
    faces = np.asarray(result.z_faces, dtype=np.float64)
    uf, vf = profiles.evaluate(args["profile"], faces)
    fit = profiles.friction_velocity(args["profile"], float(faces[-1]))
    return dict(
        velocity=np.asarray(result.velocity, dtype=np.float32), solid=np.asarray(result.solid_mask, dtype=bool),
        flags=np.asarray(result.cell_flags).astype(np.uint8),
        x=np.asarray(result.x, dtype=np.float64) + result.origin[0],
        y=np.asarray(result.y, dtype=np.float64) + result.origin[1], z=z, z_faces=faces,
        resolution=float(result.resolution), inflow=np.column_stack([u, v]), inflow_faces=np.column_stack([uf, vf]),
        direction=float(spec.direction), reference_speed=float(uref),
        roughness_length=float(args["profile"].roughness_length),
        friction_velocity=float(fit["friction_velocity"]), fitted_roughness=float(fit["roughness_length"]),
        probe_ids=np.asarray(probes.ids), probe_xyz=np.asarray(probes.xyz, dtype=np.float64),
        probe_velocity=np.asarray(sample["velocity"], dtype=np.float64),
        probe_K=np.asarray(sample["speed"], dtype=np.float64) / uref, solve_seconds=seconds)


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True)
    for case in sys.argv[1:]:
        for spec in specs(case):
            path = CACHE / f"{name(spec)}.npz"
            if path.exists():
                continue
            data = solve(spec)
            np.savez(path, **data)
            print(f"{path.name}: {data['velocity'].shape}, {data['solve_seconds']:.1f} s", flush=True)
