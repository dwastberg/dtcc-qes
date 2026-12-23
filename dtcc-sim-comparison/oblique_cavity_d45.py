"""Diagnosis of the AIJ Case D 45 deg loss under lee_cavity (OBLIQUE_CAVITY_PLAN.md rev 3, after phase 4).

    PACKAGE_GATE_PHASE=cavity .venv/bin/python dtcc-sim-comparison/oblique_cavity_d45.py [--resolution 2]

Re-solves Case D at 45 deg with the phase 4 campaign's exact inputs (package_gate specs and arm patching) for
production (legacy) and reflected (reflected_v1; equal to reflected_gated_v1 at 45 deg, where every face is at
45 deg), and keeps the full solved fields. Per thermistor probe it reports: position, the QES flag of its cell,
its nearest building and face, the face's position relative to the tower, the velocity of both arms, and the
measured K. For the probes the arm changes by more than 0.05 it traces (read-only, R1's trace) which stages and
buildings wrote the cell and the velocity before the solve. It then assigns every probe a section 4 stratum
(phase 2's code; wind from 225 deg, flow toward 45 deg) and attributes the campaign's D 45 deg R and hits loss
to probe groups by reverting each group to production's value. Diagnosis only: no setting is changed on
these numbers. Results: docs/OBLIQUE_CAVITY_D45_DIAGNOSIS.md.
Output: output/oblique-cavity/d45/{probes-<res>.csv, fields-<res>.npz}.
"""

import argparse
import csv
import os
from pathlib import Path
import sys

import numpy as np
import shapely

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("PACKAGE_GATE_PHASE", "cavity")
import package_gate as pg  # noqa: E402

OUT = HERE / "output" / "oblique-cavity" / "d45"
ARMS = ("production", "reflected")


def solve(spec, arm):
    from aij import runner
    from dtcc_qes import wind
    original, patched = pg.arm_inputs(runner, arm)
    args = patched(spec)
    result = wind.run(args["city"], args["profile"], **args["run"])
    assert result.diagnostics.converged, arm
    return args, result


def trace(spec, arm, xyz):
    """Per probe cell: the (stage, building) frames that changed its horizontal face velocities, and the
    face velocities (u-, u+, v-, v+) after the last parameterization stage, before the solve."""
    from aij import runner
    from dtcc_qes import wind
    _, patched = pg.arm_inputs(runner, arm)
    args = patched(spec)
    model = wind.prepare(args["city"], args["profile"], **args["run"])
    try:
        prepared = model._prepared
        condition = wind._native_condition(prepared.domain["profile"])
        options_n = wind._native_solver(wind.Solver(method="sor", max_iterations=1))  # trace control runs SOR only
        o, dx = prepared.origin, float(prepared.resolution)
        monitor = wind.MonitorSpec(region=(o[0] + 1, o[0] + 50, o[1] + 1, o[1] + 50), heights=(), frame="world",
                                   history_limit=4,
                                   receptors=(wind.Receptor("p", o[0] + 5.0, o[1] + 5.0, 2.0, required=False),))
        control = wind.Solver(max_iterations=1, max_solve_seconds=3600, checkpoint_interval=1,
                              monitor=monitor)._native(o, None)
        centres = wind._layer_heights(prepared)
        cells = [[int((x - o[0]) // dx), int((y - o[1]) // dx), int(np.abs(centres - z).argmin())] for x, y, z in xyz]
        frames = model._runner._solve_trace(condition, options_n, control=control, cells=cells)["trace"]["frames"]
        history, previous = [[] for _ in cells], None
        for f in frames:
            faces = np.asarray(f["faces"], np.float64)[:, :4]
            if previous is not None:
                for n in np.nonzero(np.any(np.abs(faces - previous) > 1e-9, axis=1))[0]:
                    history[n].append((f["stage"], int(f["building"])))
            previous = faces
        return history, previous
    finally:
        model.close()


GROUPS = {"taller": [8, 9, 34, 38, 44], "rear corners": [7, 12, 47, 52], "clean": [13, 14],
          "outside cavity / other": [31, 35, 46, 49, 50, 59]}


def strata(polygons, heights, xyz, flags):
    """Section 4 stratum of each probe (phase 2's rules) and the reason a probe is outside the strata."""
    import oblique_cavity_check as oc
    import oblique_cavity_phase2 as p2
    case = dict(buildings=[dict(height=float(h), rings=[list(p.exterior.coords)[:-1]]) for p, h in zip(polygons, heights)])
    d = np.array([np.cos(np.radians(45.0)), np.sin(np.radians(45.0))])
    px, py = xyz[:, 0], xyz[:, 1]
    a, b, owner = p2.walls(case, 2.0)
    dist, n, corner, wall = p2.nearest(px, py, a, b)
    cos_f = n @ d
    ang = np.degrees(np.arccos(np.clip(cos_f, -1, 1)))
    member = (flags == 4) & (dist <= oc.WALL) & (cos_f > 0) & (ang > oc.OBLIQUE) & ~corner
    pts = shapely.points(px, py)
    ring = np.stack([shapely.distance(shapely.LinearRing(r["rings"][0]), pts) for r in case["buildings"]])
    bld = owner[wall]
    near = ring <= p2.NEIGHBOUR_RADIUS
    near[bld, np.arange(len(px))] = False
    taller = np.where(near, heights[:, None], 0).max(0) > p2.NEIGHBOUR_RATIO * heights[bld]
    code = np.where(~member, "none", np.where(taller, "taller",
                                              np.where(ang <= p2.WEAK + p2.WEAK_TOL, "weak", "clean")))
    why = np.where(flags != 4, "not cavity", np.where(dist > oc.WALL, ">12 m", np.where(
        corner, "corner", np.where(cos_f <= 0, "not lee", ""))))
    return code, why, ang


def attribution():
    """Campaign D 45 deg R and hits per stratum, and with each probe group reverted to production."""
    from aij import gates, runner
    fp = runner.fingerprint()
    for res in pg.RESOLUTIONS:
        v = {a: gates.instrument_view(pg.rows(pg.load(res, a, fp))["D-thermistor-K"]) for a in ARMS}
        j = list(v["production"].labels).index("45 deg.")
        ids = list(np.asarray(v["production"].ids))
        m = v["production"].measured[:, j]
        ok = np.isfinite(m) & np.isfinite(v["production"].simulated[:, j])

        def score(x):
            h = np.abs(x[ok] - m[ok]) <= np.maximum(0.25 * np.abs(m[ok]), 0.05)
            return np.corrcoef(x[ok], m[ok])[0, 1], int(h.sum())
        prod, refl = v["production"].simulated[:, j], v["reflected"].simulated[:, j]
        print(f"--- {res:g} m: production R {score(prod)[0]:.3f} hits {score(prod)[1]}; "
              f"reflected R {score(refl)[0]:.3f} hits {score(refl)[1]}")
        for name, probes in [*GROUPS.items(), ("all four", sum(GROUPS.values(), []))]:
            x = refl.copy()
            for q in probes:
                x[ids.index(q)] = prod[ids.index(q)]
            print(f"   reflected with {name} reverted: R {score(x)[0]:.3f} hits {score(x)[1]}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--resolution", type=float, default=2.0)
    parser.add_argument("--trace", type=int, nargs="*", default=None, help="probe ids to trace")
    a = parser.parse_args()
    pg.setup()
    from aij import cityutil, sampling
    spec = next(s for s in pg.specs(a.resolution) if s.case == "D" and s.label == "45 deg.")
    out, fields = {}, {}
    for arm in ARMS:
        args, result = solve(spec, arm)
        probes = args["probes"]
        sample = sampling.probe_sample(result, probes.xyz)
        out[arm] = dict(velocity=np.asarray(sample["velocity"]), K=np.asarray(sample["speed"]) / args["reference_speed"])
        flags = np.asarray(result.cell_flags)
        fields[arm] = dict(velocity=np.asarray(result.velocity), flags=flags)
        geom = dict(origin=np.asarray(result.origin), resolution=float(result.resolution), z=np.asarray(result.z),
                    polygons=args["polygons"], heights=np.array([h for *_, h in cityutil.footprints(args["city"])]),
                    probes=probes, profile=args["profile"])
    probes = geom["probes"]
    xyz = probes.xyz
    o, dx, z = geom["origin"], geom["resolution"], geom["z"]
    print("velocity shape", fields["production"]["velocity"].shape, "flags shape", fields["production"]["flags"].shape)
    # flags are indexed [k][j, i] in dtcc-sim-comparison usage; check shape orientation
    fl = fields["production"]["flags"]
    i = np.floor((xyz[:, 0] - o[0]) / dx).astype(int)
    j = np.floor((xyz[:, 1] - o[1]) / dx).astype(int)
    k = np.abs(z[None, :] - xyz[:, 2][:, None]).argmin(1)
    flag = np.array([fl[kk][jj, ii] for ii, jj, kk in zip(i, j, k)]) if fl.ndim == 3 else None
    polys, heights = geom["polygons"], geom["heights"]
    tower = int(np.argmax(heights))
    points = shapely.points(xyz[:, 0], xyz[:, 1])
    dist = np.stack([shapely.distance(p, points) for p in polys])
    near = dist.argmin(0)
    rows = []
    t_c = np.array(polys[tower].centroid.coords[0])
    for n, pid in enumerate(probes.ids):
        vp, vr = out["production"]["velocity"][n], out["reflected"]["velocity"][n]
        rows.append(dict(probe=int(pid), x=float(xyz[n, 0]), y=float(xyz[n, 1]), z=float(xyz[n, 2]),
                         flag=int(flag[n]) if flag is not None else -1, building=int(near[n]),
                         building_height=float(heights[near[n]]), wall_distance=float(dist[near[n], n]),
                         tower_distance=float(dist[tower, n]),
                         dx_tower=float(xyz[n, 0] - t_c[0]), dy_tower=float(xyz[n, 1] - t_c[1]),
                         K_prod=float(out["production"]["K"][n]), K_refl=float(out["reflected"]["K"][n]),
                         u_prod=float(vp[0]), v_prod=float(vp[1]), u_refl=float(vr[0]), v_refl=float(vr[1])))
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / f"probes-{a.resolution:g}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    np.savez_compressed(OUT / f"fields-{a.resolution:g}.npz", origin=o, resolution=dx, z=z,
                        **{f"{arm}_velocity": fields[arm]["velocity"].astype(np.float32) for arm in ARMS},
                        **{f"{arm}_flags": fields[arm]["flags"] for arm in ARMS})
    print("direction", spec.direction, "inflow profile", geom["profile"])
    changed = [r for r in rows if abs(r["K_refl"] - r["K_prod"]) > 0.05]
    ids = list(np.asarray(probes.ids))
    picked = [r["probe"] for r in changed] if a.trace is None else a.trace
    sel = [ids.index(p) for p in picked]
    hist, before = {}, {}
    for arm in ARMS:
        hist[arm], before[arm] = trace(spec, arm, xyz[sel])
    for n, p in enumerate(picked):
        r = rows[ids.index(p)]
        writers = sorted({b for st, b in hist["reflected"][n] if st == "wake"})
        stages = sorted({st for st, b in hist["reflected"][n]})
        fp, fr = before["production"][n], before["reflected"][n]
        up = np.array([(fp[0] + fp[1]) / 2, (fp[2] + fp[3]) / 2])
        ur = np.array([(fr[0] + fr[1]) / 2, (fr[2] + fr[3]) / 2])
        print(f"probe {p:3d} ({r['x']:+5.0f},{r['y']:+5.0f}) flag {r['flag']} near b{r['building']} "
              f"({r['building_height']:.0f} m, {r['wall_distance']:.1f} m); wake writers {writers}; stages {stages}; "
              f"pre-solve prod ({up[0]:+.2f},{up[1]:+.2f}) refl ({ur[0]:+.2f},{ur[1]:+.2f}); "
              f"K prod {r['K_prod']:.3f} refl {r['K_refl']:.3f}", flush=True)
    code, why, ang = strata(polys, heights, xyz, np.array([r["flag"] for r in rows]))
    for p in picked:
        n = ids.index(p)
        print(f"probe {p:3d} stratum {code[n]:6s} {why[n]:10s} face {ang[n]:4.0f} deg")
    attribution()


if __name__ == "__main__":
    main()
