"""Phase 0b and 0c of OBLIQUE_CAVITY_PLAN.md: which way does dtcc-sim's lee flow run along oblique faces?

    .venv/bin/python dtcc-sim-comparison/oblique_cavity_check.py

For the seven development cases with oblique lee faces (demo 225, 270, 292.5; street +15, +30, -30, +45), every
plane point that QES flags as a wake cavity (flag 4) and that lies within 12 m of a wall is assigned
to the nearest wall of a building taller than the plane (footprint polygons from the case). Then:

- Points whose nearest wall point is a polygon corner are excluded and counted.
- The face is a lee face if its outward normal n has n . d > 0, where d is the inflow direction, and it is
  oblique if the angle between n and d exceeds 10 degrees.
- The tangent t is oriented so that d . t > 0. "Same sense" therefore means the flow runs along the face in
  the wind's own along-face direction (reflected_v1); legacy writes the opposite sense.
- dtcc-sim must be stable at the point. Its two finest meshes are both moving (>= 0.5 m/s), differ by
  <= 15 degrees, and have |v . t| >= 0.25 m/s with the same sign.

Pass conditions, declared in the plan before any run:
- reflected_v1: at 5 m, in at least 5 of 7 cases, at least 65 % of the along-wall points (|v . t| > |v . n|)
  run in the same sense.
- layered_v1: the same-sense share at 1.75 m is below the one at 5 m in at least 5 of 7 cases.
A case-height needs at least 20 points to count.

Output: output/oblique-cavity/{points.csv, summary.csv, coverage.csv}.
"""

import csv
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import error_attribution as ea  # noqa: E402
import reference_check as ref  # noqa: E402
from case import ROOT  # noqa: E402

OUT = ROOT / "output" / "oblique-cavity"
CASES = ("demo-225", "demo-270", "demo-292.5", "street+15", "street+30", "street-30", "street+45")
EXTRA = ("street+0",)  # development case without oblique lee faces: coverage only
WALL = 12.0  # m
OBLIQUE = 10.0  # degrees between face normal and inflow
SAME_SENSE = 65.0  # percent
MINIMUM = ref.MINIMUM_POINTS
CORNER = 1e-6  # segment parameter tolerance for an endpoint


def flow_vector(case):
    a = np.radians(ea.flow_to(case))
    return np.array([np.cos(a), np.sin(a)])


def segments(case, height):
    """(A, B) endpoints of every wall of a building taller than height."""
    a, b = [], []
    for building in case["buildings"]:
        if float(building["height"]) <= height:
            continue
        for ring in building["rings"]:
            r = np.asarray(ring, float)
            a.append(r)
            b.append(np.roll(r, -1, axis=0))
    return np.concatenate(a), np.concatenate(b)


def nearest_wall(px, py, a, b, chunk=4096):
    """Distance, outward normal and corner flag of the nearest wall for each point."""
    p = np.stack([px, py], -1)
    dist = np.full(len(p), np.inf)
    normal = np.zeros((len(p), 2))
    corner = np.zeros(len(p), bool)
    ab = b - a
    ab2 = np.maximum(np.sum(ab * ab, -1), 1e-12)
    for s in range(0, len(p), chunk):
        q = p[s:s + chunk, None, :]
        t = np.clip(np.sum((q - a) * ab, -1) / ab2, 0.0, 1.0)
        c = a + t[..., None] * ab
        d = np.linalg.norm(q - c, axis=-1)
        k = np.argmin(d, axis=1)
        rows = np.arange(len(k))
        dist[s:s + chunk] = d[rows, k]
        v = q[:, 0, :] - c[rows, k]
        normal[s:s + chunk] = v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-12)
        tk = t[rows, k]
        corner[s:s + chunk] = (tk <= CORNER) | (tk >= 1 - CORNER)
    return dist, normal, corner


def fields(name, case, lay):
    """dtcc-sim's two finest meshes, QES production, and QES flags on the plane grid."""
    meshes = ref.sim_samples(ref.REFERENCE / name, case, lay)
    sizes = sorted(meshes)  # fine first
    fine = meshes[sizes[0]]["plane"]
    coarse = meshes[sizes[1]]["plane"] if len(sizes) > 1 else None  # single mesh: no stability check
    cached = ea.OUT / f"{name}.npz"
    if cached.is_file():
        data = np.load(cached)
        qes, flag = data["production"], data["flag"]
    else:
        out = ea.points(name, case, lay, ["production"])
        qes, flag = out["production"], out["flag"]
    return fine, coarse, qes, flag, tuple(ref.rc.mesh_label(z) for z in sizes[:2])


def analyse(name, case):
    lay = ref.layout(case)
    fine, coarse, qes, flag, labels = fields(name, case, lay)
    d = flow_vector(case)
    xx, yy = np.meshgrid(lay["x"], lay["y"])
    rows, points = [], []
    for h, height in enumerate(lay["heights"].tolist()):
        a, b = segments(case, height)
        dist, n, corner = nearest_wall(xx.ravel(), yy.ravel(), a, b)
        cos_f = n @ d
        tangent = np.stack([-n[:, 1], n[:, 0]], -1)
        tangent *= np.where(tangent @ d < 0, -1.0, 1.0)[:, None]
        oblique_angle = np.degrees(np.arccos(np.clip(cos_f, -1, 1)))
        cavity = (flag[h].ravel() == 4) & (dist <= WALL)
        lee = cos_f > 0
        oblique = lee & (oblique_angle > OBLIQUE)
        s1 = fine[h][..., :2].reshape(-1, 2)
        s0 = coarse[h][..., :2].reshape(-1, 2) if coarse is not None else np.full_like(s1, np.nan)
        q = qes[h][..., :2].reshape(-1, 2)
        sp1, sp0 = np.linalg.norm(s1, axis=-1), np.linalg.norm(s0, axis=-1)
        at1, at0 = np.sum(s1 * tangent, -1), np.sum(s0 * tangent, -1)
        an1 = np.sum(s1 * n, -1)
        turn = np.abs(ea.wrap(ea.angle(s1) - ea.angle(s0)))
        finite = np.isfinite(s1).all(-1) & np.isfinite(s0).all(-1)
        stable = (finite & (sp1 >= ref.CALM) & (sp0 >= ref.CALM) & (turn <= ref.MESH_DIRECTION)
                  & (np.abs(at1) >= ref.COMPONENT) & (np.abs(at0) >= ref.COMPONENT) & (np.sign(at1) == np.sign(at0)))
        use = cavity & oblique & ~corner & stable
        # Information only: the finest mesh alone, without the stability check (not used by the verdict).
        single = cavity & oblique & ~corner & np.isfinite(s1).all(-1) & (sp1 >= ref.CALM) & (np.abs(at1) >= ref.COMPONENT)
        single_along = single & (np.abs(at1) > np.abs(an1))
        along = use & (np.abs(at1) > np.abs(an1))
        qt, qn = np.sum(q * tangent, -1), np.sum(q * n, -1)
        qmoving = np.isfinite(q).all(-1) & (np.linalg.norm(np.nan_to_num(q), axis=-1) >= ref.CALM)
        qalong = use & qmoving & (np.abs(qt) > np.abs(qn))

        def pct(mask, of):
            return float(100 * mask.sum() / of.sum()) if of.sum() else np.nan

        rows.append(dict(
            case=name, height_m=height, meshes=" vs ".join(labels),
            cavity_points=int(cavity.sum()), cavity_lee=int((cavity & lee).sum()),
            cavity_oblique=int((cavity & oblique).sum()), corner_excluded=int((cavity & oblique & corner).sum()),
            stable=int(use.sum()), stable_pct=pct(use, cavity & oblique & ~corner),
            toward_wall_pct=pct(use & (an1 < 0) & (np.abs(an1) >= np.abs(at1)), use),
            along_wall_pct=pct(along, use),
            along_n=int(along.sum()),
            same_sense_pct=pct(along & (at1 > 0), along),
            same_sense_all_pct=pct(use & (at1 > 0), use),
            fine_only_along_n=int(single_along.sum()),
            fine_only_same_sense_pct=pct(single_along & (at1 > 0), single_along),
            fine_only_toward_wall_pct=pct(single & (an1 < 0) & (np.abs(an1) >= np.abs(at1)), single),
            qes_along_n=int(qalong.sum()),
            qes_same_sense_pct=pct(qalong & (qt > 0), qalong),
            median_face_angle=float(np.median(oblique_angle[use])) if use.any() else np.nan,
        ))
        for k in np.flatnonzero(use):
            points.append(dict(case=name, height_m=height, x=float(xx.ravel()[k]), y=float(yy.ravel()[k]),
                               wall_m=float(dist[k]), face_angle=float(oblique_angle[k]),
                               sim_t=float(at1[k]), sim_n=float(an1[k]), qes_t=float(qt[k]), qes_n=float(qn[k])))
    coverage = dict(case=name, **{f"cavity_{h:g}m": r["cavity_points"] for h, r in zip(lay["heights"], rows)},
                    **{f"oblique_{h:g}m": r["cavity_oblique"] for h, r in zip(lay["heights"], rows)})
    return rows, points, coverage


def write(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def verdict(rows):
    by = {(r["case"], r["height_m"]): r for r in rows}
    reflected, layered = [], []
    for name in CASES:
        r5 = by.get((name, 5.0))
        if r5 and r5["along_n"] >= MINIMUM:
            reflected.append((name, r5["same_sense_pct"] >= SAME_SENSE, r5["same_sense_pct"], r5["along_n"]))
        r1 = by.get((name, 1.75))
        if r5 and r1 and r5["along_n"] >= MINIMUM and r1["along_n"] >= MINIMUM:
            layered.append((name, r1["same_sense_pct"] < r5["same_sense_pct"], r1["same_sense_pct"], r5["same_sense_pct"]))
    return reflected, layered


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    base = json.loads((ROOT / "output" / "case.json").read_text())
    every = ref.cases(base)
    rows, points, coverage = [], [], []
    for name in CASES + EXTRA:
        r, p, c = analyse(name, every[name])
        rows += r
        points += p
        coverage.append(c)
        for x in r:
            print(f"{name:11s} z={x['height_m']:5.2f} cavity {x['cavity_points']:5d} oblique {x['cavity_oblique']:5d} "
                  f"corner {x['corner_excluded']:4d} stable {x['stable']:4d} | toward {x['toward_wall_pct']:5.1f}% "
                  f"along {x['along_wall_pct']:5.1f}% (n={x['along_n']:4d}) same-sense {x['same_sense_pct']:5.1f}% "
                  f"| fine-only along n={x['fine_only_along_n']:4d} same {x['fine_only_same_sense_pct']:5.1f}% toward {x['fine_only_toward_wall_pct']:5.1f}% "
                  f"| QES along n={x['qes_along_n']:4d} same-sense {x['qes_same_sense_pct']:5.1f}%", flush=True)
    write(OUT / "summary.csv", rows)
    write(OUT / "points.csv", points)
    write(OUT / "coverage.csv", coverage)
    reflected, layered = verdict(rows)
    passed = sum(ok for _, ok, *_ in reflected)
    print(f"\nreflected_v1: {passed} of {len(reflected)} eligible cases pass (need 5 of 7)")
    for name, ok, share, n in reflected:
        print(f"  {name:11s} 5 m same-sense {share:5.1f}% (n={n}) {'pass' if ok else 'fail'}")
    lp = sum(ok for _, ok, *_ in layered)
    print(f"layered_v1: {lp} of {len(layered)} eligible cases pass (need 5 of 7)")
    for name, ok, s1, s5 in layered:
        print(f"  {name:11s} 1.75 m {s1:5.1f}% vs 5 m {s5:5.1f}% {'pass' if ok else 'fail'}")


if __name__ == "__main__":
    main()
