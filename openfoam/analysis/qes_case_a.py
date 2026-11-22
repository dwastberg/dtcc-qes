"""Run dtcc-qes on AIJ Case A and sample it where the OpenFOAM references are compared.

Usage (from the repository root):
    .venv/bin/python openfoam/analysis/qes_case_a.py [--resolution 2] [--direction 270] [--padding 96]
        [--downstream 256] [--clearance 128] [--wake 2] [--tag NAME]

The run uses the validation harness's Case A setup (``validation/aij``: the measured inflow, the A/B domain
3H/8H/3H/top 5H, fixed solver work) unless overridden. It writes
``openfoam/analysis/output/qes/<tag>.npz`` with the samples of ``comparison_points()``:

- ``aij_*``: the 186 AIJ points, through the harness's probe sampler (as the validation report scores them);
- ``plane_<z>_*``: horizontal planes at 2, 20 and 33 m on a 1 m grid over x -100..250, y -100..100;
- ``centre_*``: the y = 0 plane, x -100..250 every 1 m, z 0.5..96 every 1 m;
- the native cell centres, solid mask and velocity/k in the near field, as (z, y, x[, 3]).

Velocities are in m/s and k in m²/s² (½ tr of the QES-Turb stress), not normalised.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "validation"))

OUT = HERE / "output" / "qes"
PLANE_HEIGHTS = (2.0, 20.0, 33.0)
PLANE_X = np.arange(-100.0, 250.0 + 0.5, 1.0)
PLANE_Y = np.arange(-100.0, 100.0 + 0.5, 1.0)
CENTRE_Z = np.arange(0.5, 96.0 + 0.25, 1.0)
NEAR = dict(x=(-60.0, 200.0), y=(-60.0, 60.0), z=(0.0, 80.0))


def comparison_points() -> dict:
    """The sample locations shared by the dtcc-qes and OpenFOAM comparisons, in the AIJ frame."""
    from aij import tables
    out = {"aij": tables.load_points_ab("A").xyz}
    xx, yy = np.meshgrid(PLANE_X, PLANE_Y)
    for z in PLANE_HEIGHTS:
        out[f"plane_{z:g}"] = np.column_stack([xx.ravel(), yy.ravel(), np.full(xx.size, z)])
    xx, zz = np.meshgrid(PLANE_X, CENTRE_Z)
    out["centre"] = np.column_stack([xx.ravel(), np.zeros(xx.size), zz.ravel()])
    return out


def spec_for(args):
    from aij import campaigns
    from aij.runspec import RunSpec
    base = campaigns.ab_baseline(args.resolution)[0]
    assert base.case == "A"
    changes = dict(padding=args.padding, downstream=args.downstream, clearance=args.clearance)
    if args.wake is not None or args.params:
        params = dict(base.parameterizations)
        if args.wake is not None:
            params["wake"] = args.wake
        for item in args.params or ():
            name, value = item.split("=")
            params[name] = float(value) if "." in value else int(value)
        changes["parameterizations"] = params
    if args.max_iterations:
        changes["max_iterations"] = args.max_iterations
    spec = replace(base, **{k: v for k, v in changes.items() if v is not None})
    if args.direction != 270.0:
        spec = RunSpec(**{**spec.__dict__, "label": f"{270.0 - args.direction:g} deg.", "direction": args.direction})
    return spec


def sample(result, points) -> dict:
    from aij import sampling
    s = result.sample_points(points, "linear", frame="global")
    n = result.sample_points(points, "nearest", frame="global")
    velocity = np.where(s.valid[:, None], s.velocity, n.velocity)
    valid = s.valid | n.valid
    out = dict(velocity=velocity.astype(np.float32), valid=valid, linear=s.valid)
    if s.stress is not None:
        stress = np.where(s.stress_valid[:, None], s.stress, n.stress)
        ok = s.stress_valid | n.stress_valid
        out["k"] = np.where(ok, sampling.k_from_stress(stress), np.nan).astype(np.float32)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--resolution", type=float, default=2.0)
    ap.add_argument("--direction", type=float, default=270.0, help="meteorological; 270 is AIJ 0°, 225 is 45°")
    ap.add_argument("--padding", type=float)
    ap.add_argument("--downstream", type=float)
    ap.add_argument("--clearance", type=float)
    ap.add_argument("--wake", type=int)
    ap.add_argument("--param", dest="params", action="append", help="name=value Parameterizations override")
    ap.add_argument("--max-iterations", type=int)
    ap.add_argument("--tag")
    args = ap.parse_args(argv)

    from aij import runner, sampling
    from dtcc_qes import wind

    spec = spec_for(args)
    tag = args.tag or f"qes_r{args.resolution:g}_d{args.direction:g}"
    started = time.perf_counter()
    inputs = runner.inputs(spec)
    result = wind.run(inputs["city"], inputs["profile"], **inputs["run"])
    wall = time.perf_counter() - started

    arrays = {}
    pts = comparison_points()
    probe = sampling.probe_sample(result, pts["aij"])
    arrays["aij_xyz"] = pts["aij"]
    arrays["aij_velocity"] = np.asarray(probe["velocity"], dtype=np.float32)
    arrays["aij_k"] = np.asarray(probe.get("k", np.full(len(pts["aij"]), np.nan)), dtype=np.float32)
    for name, p in pts.items():
        if name == "aij":
            continue
        for key, value in sample(result, p).items():
            arrays[f"{name}_{key}"] = value
        arrays[f"{name}_xyz"] = p.astype(np.float32)
    arrays.update(plane_x=PLANE_X, plane_y=PLANE_Y, centre_z=CENTRE_Z)

    # Native near-field cells (centres in the AIJ frame) for restriction comparisons.
    x = np.asarray(result.x, dtype=np.float64) + result.origin[0]
    y = np.asarray(result.y, dtype=np.float64) + result.origin[1]
    z = np.asarray(result.z, dtype=np.float64)
    ix = np.flatnonzero((x >= NEAR["x"][0]) & (x <= NEAR["x"][1]))
    iy = np.flatnonzero((y >= NEAR["y"][0]) & (y <= NEAR["y"][1]))
    iz = np.flatnonzero((z >= NEAR["z"][0]) & (z <= NEAR["z"][1]))
    vel = np.asarray(result.velocity)  # (z, y, x, 3)
    arrays["native_x"], arrays["native_y"], arrays["native_z"] = x[ix], y[iy], z[iz]
    arrays["native_z_faces"] = np.asarray(result.z_faces, dtype=np.float64)
    arrays["native_velocity"] = vel[np.ix_(iz, iy, ix)].astype(np.float32)
    arrays["native_solid"] = np.asarray(result.solid_mask)[np.ix_(iz, iy, ix)]
    if result.turbulence is not None:
        stress = np.asarray(result.turbulence.stress)[np.ix_(iz, iy, ix)]
        arrays["native_k"] = (0.5 * (stress[..., 0] + stress[..., 3] + stress[..., 5])).astype(np.float32)
    meta = dict(tag=tag, spec=spec.to_dict(), wall_seconds=wall, reference_speed=inputs["reference_speed"],
                grid=dict(shape_zyx=list(vel.shape[:3]), origin=list(map(float, result.origin)),
                          resolution=float(result.resolution)),
                diagnostics={k: (v if isinstance(v, (int, float, bool, str)) or v is None else str(v))
                             for k, v in vars(result.diagnostics).items()} if hasattr(result.diagnostics, "__dict__")
                else str(result.diagnostics),
                versions=result.metadata.get("versions"), velocity_layout="native_velocity is (z, y, x, 3)")
    arrays["meta_json"] = np.frombuffer(json.dumps(meta, default=str).encode(), dtype=np.uint8)
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / f"{tag}.npz", **arrays)
    print(f"{tag}: {wall:.1f} s, grid {vel.shape[:3]}, written {OUT / (tag + '.npz')}")


if __name__ == "__main__":
    main()
