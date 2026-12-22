import json, sys, numpy as np
sys.path.insert(0, "/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison")
import error_attribution as ea, reference_check as ref
from case import ROOT
S = "/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison/quality_investigation/results/"
z = {**dict(np.load(S + "ablation.npz")), **dict(np.load(S + "ablation2.npz"))}
for e in ("0.5",):
    a = np.load(S + f"alpha/eta{e}.npz")
    for k in a.files:
        if "|" in k and not k.endswith("div"): z[k.replace("|production", "|eta0.5").replace("|phase3_package", "|eta0.5_pkg")] = a[k]
p3 = np.load(S + "alpha/eta1.npz")
for k in p3.files:
    if k.endswith("|phase3_package"): z[k] = p3[k]
arms = ["production", "phase3_package", "eta0.5", "wake3", "wake3_tall", "no_canyon", "bare"]
print(f"{'case':10s} n_common | " + " ".join(f"{a:>14s}" for a in arms))
tot = {a: [] for a in arms}
for name in ea.CASES:
    sim = np.load(ea.OUT / f"{name}.npz")["sim"][..., :2]
    ok = np.isfinite(sim).all(-1) & (np.linalg.norm(np.nan_to_num(sim), axis=-1) >= .5)
    for a in arms:
        q = z[f"{name}|{a}"][..., :2]; ok &= np.isfinite(q).all(-1) & (np.linalg.norm(np.nan_to_num(q), axis=-1) >= .05)
    cells = []
    for a in arms:
        q = z[f"{name}|{a}"][..., :2]
        err = np.abs(ea.wrap(ea.angle(q) - ea.angle(sim)))[ok]; tot[a].append(err)
        cells.append(f"{np.median(err):5.1f}/{np.percentile(err,90):5.1f}/{100*np.mean(err>30):4.1f}")
    print(f"{name:10s} {ok.sum():8d} | " + " ".join(f"{c:>14s}" for c in cells))
print("pooled    median/p90/%>30deg | " + " ".join(f"{np.median(np.concatenate(tot[a])):5.1f}/{np.percentile(np.concatenate(tot[a]),90):5.1f}/{100*np.mean(np.concatenate(tot[a])>30):4.1f}" for a in arms))
