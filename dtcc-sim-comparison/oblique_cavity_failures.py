"""Where and how reflected_v1's mechanism fails in dtcc-sim (OBLIQUE_CAVITY_PLAN.md, phase 0 review).

    .venv/bin/python dtcc-sim-comparison/oblique_cavity_failures.py

The points are those of oblique_cavity_check.py: QES cavity, within 12 m of a lee face turned more than 10
degrees from the wind, not at a corner. For each point this script also records:
- the nearest face (building and segment), the face's length over its building's height, and the position
  along the face (0 at the leading end, 1 at the trailing end);
- the open distance in front of the face: a ray from the point along the face normal n to the next wall
  taller than the plane, plus the point's own wall distance. This is the gap width W, or open if the ray is
  longer than 100 m;
- dtcc-sim's vector in the face frame, on the finest mesh and on the next coarser one where that exists;
- QES production's vector in the same frame.

Writes output/oblique-cavity/{faces.csv, failure-points.npz} and one map per case and height
(figures/oblique-<case>-<z>.png).
"""

import csv
import json
from pathlib import Path
import sys

import numpy as np
from matplotlib.path import Path as MPath

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import oblique_cavity_check as oc  # noqa: E402
import reference_check as ref  # noqa: E402
from case import ROOT  # noqa: E402

OUT = ROOT / "output" / "oblique-cavity"
RAY = 100.0
STEP = 0.5


def walls(case, height):
    a, b, owner, seg = [], [], [], []
    paths = []
    for bi, building in enumerate(case["buildings"]):
        if float(building["height"]) <= height:
            continue
        for ring in building["rings"]:
            r = np.asarray(ring, float)
            a.append(r)
            b.append(np.roll(r, -1, 0))
            owner.append(np.full(len(r), bi))
            seg.append(np.arange(len(r)))
            paths.append(MPath(np.vstack([r, r[:1]])))
    return np.concatenate(a), np.concatenate(b), np.concatenate(owner), np.concatenate(seg), paths


def ray_gap(p, n, paths):
    """Distance from p along n to the first point inside any building (RAY if none)."""
    s = np.arange(STEP, RAY + STEP, STEP)
    q = p[:, None, :] + s[None, :, None] * n[:, None, :]
    hit = np.zeros(q.shape[:2], bool)
    flat = q.reshape(-1, 2)
    for path in paths:
        hit |= path.contains_points(flat).reshape(q.shape[:2])
    first = np.where(hit.any(1), s[np.argmax(hit, 1)], RAY)
    return first


def analyse(name, case):
    lay = ref.layout(case)
    fine, coarse, qes, flag, labels = oc.fields(name, case, lay)
    d = oc.flow_vector(case)
    xx, yy = np.meshgrid(lay["x"], lay["y"])
    rows = []
    for h, height in enumerate(lay["heights"].tolist()):
        a, b, owner, seg, paths = walls(case, height)
        p = np.stack([xx.ravel(), yy.ravel()], -1)
        dist, n, corner = oc.nearest_wall(p[:, 0], p[:, 1], a, b)
        # nearest segment index again (oc.nearest_wall does not return it)
        ab = b - a
        ab2 = np.maximum((ab * ab).sum(-1), 1e-12)
        k = np.empty(len(p), int)
        tk = np.empty(len(p))
        for s0 in range(0, len(p), 4096):
            q = p[s0:s0 + 4096, None, :]
            t = np.clip(((q - a) * ab).sum(-1) / ab2, 0, 1)
            dd = np.linalg.norm(q - (a + t[..., None] * ab), axis=-1)
            kk = dd.argmin(1)
            k[s0:s0 + 4096], tk[s0:s0 + 4096] = kk, t[np.arange(len(kk)), kk]
        cos_f = n @ d
        angle = np.degrees(np.arccos(np.clip(cos_f, -1, 1)))
        tangent = np.stack([-n[:, 1], n[:, 0]], -1)
        tangent *= np.where(tangent @ d < 0, -1.0, 1.0)[:, None]
        sel = (flag[h].ravel() == 4) & (dist <= oc.WALL) & (cos_f > 0) & (angle > oc.OBLIQUE) & ~corner
        idx = np.flatnonzero(sel)
        if not len(idx):
            continue
        gap = ray_gap(p[idx], n[idx], paths) + dist[idx]
        L = np.sqrt(ab2[k[idx]])
        height_b = np.array([float(case["buildings"][o]["height"]) for o in owner[k[idx]]])
        along_dir = ab[k[idx]] / L[:, None]
        frac = np.where(along_dir @ d > 0, tk[idx], 1 - tk[idx])
        s1 = fine[h][..., :2].reshape(-1, 2)[idx]
        s0 = coarse[h][..., :2].reshape(-1, 2)[idx] if coarse is not None else np.full_like(s1, np.nan)
        q = qes[h][..., :2].reshape(-1, 2)[idx]
        T, N = tangent[idx], n[idx]
        for m, i in enumerate(idx):
            rows.append(dict(
                case=name, z=height, x=p[i, 0], y=p[i, 1], building=int(owner[k[i]]), segment=int(seg[k[i]]),
                face_angle=float(angle[i]), face_L=float(L[m]), H=float(height_b[m]), L_over_H=float(L[m] / height_b[m]),
                frac=float(frac[m]), wall=float(dist[i]), gap=float(gap[m]), gap_over_H=float(gap[m] / height_b[m]),
                tx=float(T[m, 0]), ty=float(T[m, 1]), nx=float(N[m, 0]), ny=float(N[m, 1]),
                sim_t=float(s1[m] @ T[m]), sim_n=float(s1[m] @ N[m]),
                coarse_t=float(s0[m] @ T[m]), coarse_n=float(s0[m] @ N[m]),
                qes_t=float(q[m] @ T[m]), qes_n=float(q[m] @ N[m]),
                sim_u=float(s1[m, 0]), sim_v=float(s1[m, 1]),
            ))
    return rows, lay


def stable(r):
    s1 = np.hypot(r["sim_t"], r["sim_n"])
    s0 = np.hypot(r["coarse_t"], r["coarse_n"])
    if not np.isfinite(s0):
        return False
    a1 = np.degrees(np.arctan2(r["sim_n"], r["sim_t"]))
    a0 = np.degrees(np.arctan2(r["coarse_n"], r["coarse_t"]))
    turn = abs((a1 - a0 + 180) % 360 - 180)
    return (s1 >= ref.CALM and s0 >= ref.CALM and turn <= ref.MESH_DIRECTION and abs(r["sim_t"]) >= ref.COMPONENT
            and abs(r["coarse_t"]) >= ref.COMPONENT and np.sign(r["sim_t"]) == np.sign(r["coarse_t"]))


def figure(name, case, lay, rows, z):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pts = [r for r in rows if r["z"] == z]
    if not pts:
        return
    fig, ax = plt.subplots(figsize=(9, 9))
    for building in case["buildings"]:
        for ring in building["rings"]:
            r = np.asarray(ring)
            tall = float(building["height"]) > z
            ax.fill(r[:, 0], r[:, 1], color="0.35" if tall else "0.85", zorder=1)
    for r in pts:
        moving = np.hypot(r["sim_t"], r["sim_n"]) >= ref.CALM and abs(r["sim_t"]) >= ref.COMPONENT
        along = abs(r["sim_t"]) > abs(r["sim_n"])
        colour = "0.7" if not (moving and along) else ("tab:green" if r["sim_t"] > 0 else "tab:red")
        ax.scatter(r["x"], r["y"], s=6, c=colour, marker="o" if r["stable"] else "x", zorder=2, linewidths=0.6)
    sub = pts[::3]
    ax.quiver([r["x"] for r in sub], [r["y"] for r in sub], [r["sim_u"] for r in sub], [r["sim_v"] for r in sub],
              scale=60, width=0.002, color="k", zorder=3)
    d = oc.flow_vector(case)
    x0, x1 = lay["x"].min(), lay["x"].max()
    y0, y1 = lay["y"].min(), lay["y"].max()
    ax.annotate("", xy=(x0 + 25 * d[0] + 15, y1 - 15 + 25 * d[1]), xytext=(x0 + 15, y1 - 15),
                arrowprops=dict(arrowstyle="->", lw=2.5, color="tab:blue"))
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.set_title(f"{name} z={z:g} m: green = along face with the wind, red = against; o stable, x unstable/single mesh")
    out = OUT / "figures"
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"oblique-{name}-{z:g}.png", dpi=110, bbox_inches="tight")
    plt.close(fig)


def main():
    base = json.loads((ROOT / "output" / "case.json").read_text())
    every = ref.cases(base)
    allrows = []
    for name in oc.CASES:
        rows, lay = analyse(name, every[name])
        for r in rows:
            r["stable"] = bool(stable(r))
        allrows += rows
        for z in lay["heights"].tolist():
            figure(name, every[name], lay, rows, z)
        print(name, len(rows), flush=True)
    keys = list(allrows[0])
    with open(OUT / "failure-points.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(allrows)


if __name__ == "__main__":
    main()
