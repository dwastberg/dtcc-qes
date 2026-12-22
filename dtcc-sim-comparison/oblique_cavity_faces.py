"""Per-face breakdown of the reflected_v1 mechanism check (reads output/oblique-cavity/failure-points.csv).

For each stable point the script compares two directions with dtcc-sim's direction:
- the legacy cavity direction, -d;
- the reflected direction, -(d.n) n + (d.t) t.
It also gives production QES's direction after the solve. Errors are in degrees. Points are grouped per face
(building, segment) and per case. Each face also carries the gap in front of it (W/H, ray along n) and its
length over height.
"""
import csv, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import oblique_cavity_check as oc, reference_check as ref
from case import ROOT

def wrap(a): return (a + 180) % 360 - 180

def load():
    rows = list(csv.DictReader(open(ROOT / "output" / "oblique-cavity" / "failure-points.csv")))
    for r in rows:
        for k, v in r.items():
            if k not in ("case", "stable"):
                r[k] = float(v)
        r["stable"] = r["stable"] == "True"
    return rows

def errors(r, d):
    t = np.array([r["tx"], r["ty"]]); n = np.array([r["nx"], r["ny"]])
    sim = np.array([r["sim_u"], r["sim_v"]])
    legacy = -d
    reflected = -(d @ n) * n + (d @ t) * t
    qes = r["qes_t"] * t + r["qes_n"] * n
    ang = lambda v: np.degrees(np.arctan2(v[1], v[0]))
    e = lambda v: abs(wrap(ang(v) - ang(sim)))
    return e(legacy), e(reflected), (e(qes) if np.hypot(*qes) >= ref.CALM else np.nan)

def main():
    base = json.loads((ROOT / "output" / "case.json").read_text()); every = ref.cases(base)
    rows = [r for r in load() if r["stable"]]
    out = []
    for r in rows:
        d = oc.flow_vector(every[r["case"]])
        r["e_legacy"], r["e_reflected"], r["e_qes"] = errors(r, d)
    faces = {}
    for r in rows:
        faces.setdefault((r["case"], r["z"], int(r["building"]), int(r["segment"])), []).append(r)
    print("case        z     bld seg  n  angle  L/H  gap/H  same%  toward%  med|leg  med|refl  better(refl)%  qes")
    for key, rs in sorted(faces.items(), key=lambda kv: (kv[0][0], kv[0][1], -len(kv[1]))):
        if len(rs) < 15: continue
        t = np.array([x["sim_t"] for x in rs]); n = np.array([x["sim_n"] for x in rs])
        along = np.abs(t) > np.abs(n)
        el = np.array([x["e_legacy"] for x in rs]); er = np.array([x["e_reflected"] for x in rs]); eq = np.array([x["e_qes"] for x in rs])
        g = np.median([x["gap_over_H"] for x in rs])
        row = dict(case=key[0], z=key[1], building=key[2], segment=key[3], n=len(rs),
                   angle=np.median([x["face_angle"] for x in rs]), L_over_H=rs[0]["L_over_H"], gap_over_H=g,
                   same=100 * np.mean(t[along] > 0) if along.any() else np.nan,
                   toward=100 * np.mean((n < 0) & ~along), legacy=np.median(el), reflected=np.median(er),
                   better=100 * np.mean(er < el), qes=np.nanmedian(eq))
        out.append(row)
        print(f"{key[0]:11s} {key[1]:4.1f} {key[2]:4d} {key[3]:3d} {len(rs):3d} {row['angle']:5.1f} {row['L_over_H']:5.1f} {g:6.2f}"
              f" {row['same']:5.0f} {row['toward']:7.0f} {row['legacy']:8.0f} {row['reflected']:9.0f} {row['better']:12.0f} {row['qes']:5.0f}")
    with open(ROOT / "output" / "oblique-cavity" / "faces.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
    print("\nper case and height: median error legacy / reflected, share of points where reflected is closer")
    for c in oc.CASES:
        for z in sorted({r["z"] for r in rows if r["case"] == c}):
            rs = [r for r in rows if r["case"] == c and r["z"] == z]
            el = np.array([x["e_legacy"] for x in rs]); er = np.array([x["e_reflected"] for x in rs])
            print(f"  {c:11s} {z:5.2f} n={len(rs):4d} legacy {np.median(el):5.1f} p90 {np.percentile(el,90):5.1f} | reflected {np.median(er):5.1f} p90 {np.percentile(er,90):5.1f} | refl closer {100*np.mean(er<el):4.0f}%")

if __name__ == "__main__":
    main()
