"""Split the oblique-cavity check by who wrote the cavity (reads failure-points-writer.csv)."""
import csv, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import oblique_cavity_check as oc, reference_check as ref
from case import ROOT

def wrap(a): return (a + 180) % 360 - 180

every = ref.cases(json.loads((ROOT / "output" / "case.json").read_text()))
rows = [r for r in csv.DictReader(open(ROOT / "output/oblique-cavity/failure-points-writer.csv")) if r["stable"] == "True"]
def f(r, k): return float(r[k])
def group(r):
    w, b = int(r["writer"]), int(r["building"])
    if w < 0: return "no cavity writer"
    if w == b: return "own building"
    return "taller building" if f(r, "writer_H") > f(r, "H") else "other, not taller"
def err(r):
    d = oc.flow_vector(every[r["case"]]); t = np.array([f(r, "tx"), f(r, "ty")]); n = np.array([f(r, "nx"), f(r, "ny")])
    sim = np.array([f(r, "sim_u"), f(r, "sim_v")]); a = lambda v: np.degrees(np.arctan2(v[1], v[0]))
    return abs(wrap(a(-d) - a(sim))), abs(wrap(a(-(d @ n) * n + (d @ t) * t) - a(sim)))
print("case        z     group              n   same%  toward%  legacy med/p90   reflected med/p90  refl closer")
summary = []
for c in oc.CASES:
    for z in sorted({f(r, "z") for r in rows if r["case"] == c}):
        for g in ("own building", "taller building", "other, not taller", "no cavity writer"):
            rs = [r for r in rows if r["case"] == c and f(r, "z") == z and group(r) == g]
            if len(rs) < 20: continue
            t = np.array([f(r, "sim_t") for r in rs]); n = np.array([f(r, "sim_n") for r in rs]); al = np.abs(t) > np.abs(n)
            e = np.array([err(r) for r in rs])
            print(f"{c:11s} {z:5.2f} {g:18s} {len(rs):4d} {100*np.mean(t[al]>0):6.0f} {100*np.mean((n<0)&~al):7.0f}   {np.median(e[:,0]):5.0f}/{np.percentile(e[:,0],90):4.0f}       {np.median(e[:,1]):5.0f}/{np.percentile(e[:,1],90):4.0f}      {100*np.mean(e[:,1]<e[:,0]):4.0f}%")
            summary.append(dict(case=c, z=z, group=g, n=len(rs), same=100*np.mean(t[al]>0), along_n=int(al.sum())))
print("\nDeclared condition (5 m, along-wall same-sense >= 65 %, n >= 20), own-building points only:")
for c in oc.CASES:
    s = [x for x in summary if x["case"] == c and x["z"] == 5.0 and x["group"] == "own building"]
    if s: print(f"  {c:11s} {s[0]['same']:5.1f}% (along n={s[0]['along_n']}) {'pass' if s[0]['same'] >= 65 and s[0]['along_n'] >= 20 else 'fail'}")
