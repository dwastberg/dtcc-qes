import json, sys, numpy as np
sys.path.insert(0, "dtcc-sim-comparison")
import error_attribution as ea, reference_check as ref
from case import ROOT
base = json.loads((ROOT / "output" / "case.json").read_text()); sel = ref.cases(base)
names = {0: "with", 1: "cross", 2: "against"}
for name in ea.CASES:
    d = dict(np.load(ea.OUT / f"{name}.npz")); case = sel[name]; to = ea.flow_to(case)
    s = d["sim"][..., :2]
    for arm in ("production", "phase3_package"):
        q = d[arm][..., :2]
        ok = np.isfinite(s).all(-1) & np.isfinite(q).all(-1) & (np.linalg.norm(np.nan_to_num(s), axis=-1) >= .5) & (np.linalg.norm(np.nan_to_num(q), axis=-1) >= .5)
        so = ea.wrap(ea.angle(s) - to); qo = ea.wrap(ea.angle(q) - to)
        cls = lambda o: np.where(np.abs(o) <= 45, 0, np.where(np.abs(o) <= 135, 1, 2))
        print(f"\n{name} {arm}")
        for zone, zl in ((4, "wake_cavity"), (5, "far_wake"), (1, "open"), (9, "sidewall"), (3, "upwind")):
            m = ok & (d["flag"] == zone)
            if m.sum() < 30: continue
            cm = np.zeros((3, 3), int)
            np.add.at(cm, (cls(so[m]), cls(qo[m])), 1)
            print(f"  {zl:12s} n={m.sum():5d} rows=sim(with,cross,against) cols=qes:", cm.tolist())
        # crossing regime: does QES deflect enough, and in the right sense?
        m = ok & (cls(so) == 1)
        same = np.sign(qo[m]) == np.sign(so[m])
        ratio = np.abs(qo[m]) / np.abs(so[m])
        print(f"  sim-crossing n={m.sum()}: same turning sense {100*same.mean():.0f}%, median |qes turn|/|sim turn| {np.median(ratio):.2f}, under-turned(<0.5) {100*np.mean(ratio<.5):.0f}%")
        for zone, zl in ((1,"open"),(4,"wake_cavity"),(5,"far_wake")):
            mm = m & (d["flag"] == zone)
            if mm.sum()>30:
                r = np.abs(qo[mm])/np.abs(so[mm]); print(f"     in {zl:11s} n={mm.sum():5d} same sense {100*np.mean(np.sign(qo[mm])==np.sign(so[mm])):.0f}% median ratio {np.median(r):.2f}")
        err = np.abs(ea.wrap(ea.angle(q) - ea.angle(s)))
        for h, z in enumerate(ref.layout(case)["heights"]):
            mh = ok[h]; print(f"  z={z:5.2f} median {np.median(err[h][mh]):5.1f} p90 {np.percentile(err[h][mh],90):5.1f}  speed ratio {np.median(np.linalg.norm(q[h][mh],axis=-1)/np.linalg.norm(s[h][mh],axis=-1)):.2f}")
