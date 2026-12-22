"""Do reflected_v1's failures sit beside a much taller neighbour? (reads failure-points-writer.csv)

For each stable point with its own building as cavity writer, the script takes the tallest other building
within R = 30 m of the point (footprint distance) and computes the ratio of its height to the face building's
height. It then reports the same-sense share and the legacy and reflected errors by height ratio, by face
angle, and by both.
"""
import csv, json, sys
from pathlib import Path
import numpy as np
from matplotlib.path import Path as MPath
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import oblique_cavity_check as oc, reference_check as ref
from case import ROOT
R = 30.0
def wrap(a): return (a + 180) % 360 - 180
every = ref.cases(json.loads((ROOT / "output" / "case.json").read_text()))
rows = [r for r in csv.DictReader(open(ROOT / "output/oblique-cavity/failure-points-writer.csv"))
        if r["stable"] == "True" and r["writer"] == r["building"]]
f = lambda r, k: float(r[k])

def seg_dist(p, ring):
    a = np.asarray(ring, float); b = np.roll(a, -1, 0); ab = b - a
    t = np.clip(((p - a) * ab).sum(-1) / np.maximum((ab * ab).sum(-1), 1e-12), 0, 1)
    return np.min(np.linalg.norm(p - (a + t[:, None] * ab), axis=-1))

cache = {}
out = []
for r in rows:
    case = every[r["case"]]; p = np.array([f(r, "x"), f(r, "y")]); own = int(r["building"])
    hmax = 0.0
    for bi, b in enumerate(case["buildings"]):
        if bi == own: continue
        if seg_dist(p, b["rings"][0]) <= R: hmax = max(hmax, float(b["height"]))
    d = oc.flow_vector(case); t = np.array([f(r, "tx"), f(r, "ty")]); n = np.array([f(r, "nx"), f(r, "ny")])
    sim = np.array([f(r, "sim_u"), f(r, "sim_v")]); a = lambda v: np.degrees(np.arctan2(v[1], v[0]))
    out.append(dict(case=r["case"], z=f(r, "z"), ratio=hmax / f(r, "H"), angle=f(r, "face_angle"),
                    st=f(r, "sim_t"), sn=f(r, "sim_n"), el=abs(wrap(a(-d) - a(sim))),
                    er=abs(wrap(a(-(d @ n) * n + (d @ t) * t) - a(sim)))))
O = {k: np.array([o[k] for o in out]) for k in out[0] if k != "case"}; C = np.array([o["case"] for o in out])
al = np.abs(O["st"]) > np.abs(O["sn"])
def line(m, label):
    if m.sum() < 20: return f"{label}: -"
    a = m & al
    return (f"{label}: n={m.sum():4d} same {100*np.mean(O['st'][a]>0):3.0f}% toward {100*np.mean((O['sn']<0)&~al&m)/np.mean(m):3.0f}%"
            f" | legacy {np.median(O['el'][m]):4.0f} reflected {np.median(O['er'][m]):4.0f} refl closer {100*np.mean(O['er'][m]<O['el'][m]):3.0f}%")
for z in (1.75, 5.0):
    print(f"\nz = {z} m, own-building points, all cases")
    for lo, hi in ((0, 1.0), (1.0, 1.5), (1.5, 99)):
        print("  neighbour/face height", line((O["z"] == z) & (O["ratio"] > lo) & (O["ratio"] <= hi), f"{lo}-{hi}"))
    for lo, hi in ((10, 22.5), (22.5, 90)):
        print("  face angle", line((O["z"] == z) & (O["angle"] > lo) & (O["angle"] <= hi), f"{lo}-{hi}"))
    print("  no taller neighbour (ratio <= 1.5) and angle > 22.5:", line((O["z"] == z) & (O["ratio"] <= 1.5) & (O["angle"] > 22.5), ""))
    print("  no taller neighbour and angle <= 22.5:", line((O["z"] == z) & (O["ratio"] <= 1.5) & (O["angle"] <= 22.5), ""))
    print("  taller neighbour (ratio > 1.5):", line((O["z"] == z) & (O["ratio"] > 1.5), ""))
print("\nper case, 5 m: all / without taller neighbour (ratio <= 1.5)")
for c in oc.CASES:
    m = (C == c) & (O["z"] == 5.0)
    if m.sum(): print(" ", c, line(m, "all"), "||", line(m & (O["ratio"] <= 1.5), "ratio<=1.5"))
