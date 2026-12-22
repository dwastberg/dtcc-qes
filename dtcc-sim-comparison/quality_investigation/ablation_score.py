import json, sys, numpy as np
sys.path.insert(0, "/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison")
import error_attribution as ea, reference_check as ref
from case import ROOT
base = json.loads((ROOT / "output" / "case.json").read_text()); sel = ref.cases(base)
z = np.load("/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison/quality_investigation/results/ablation.npz")
arms = sorted({k.split("|")[1] for k in z.files}, key=lambda a: ["production","no_rooftop","no_upwind","no_sidewall","no_canyon","wake1","wake3","legacy_package","bare"].index(a))
print(f"{'case':10s} {'arm':15s} | {'med':>5s} {'p90':>5s} {'rev%':>5s} | p90 cav  p90 far  p90 open | turn_open | spd_ratio cav  far  open  wall<4")
for name in ea.CASES:
    att = dict(np.load(ea.OUT / f"{name}.npz")); sim = att["sim"]; flag = att["flag"]; dist = att["distance"]; to = ea.flow_to(sel[name])
    for arm in arms:
        q = z[f"{name}|{arm}"]; s2, q2 = sim[..., :2], q[..., :2]
        ok = np.isfinite(s2).all(-1) & np.isfinite(q2).all(-1)
        ok &= (np.linalg.norm(np.nan_to_num(s2), axis=-1) >= .5) & (np.linalg.norm(np.nan_to_num(q2), axis=-1) >= .5)
        err = np.abs(ea.wrap(ea.angle(q2) - ea.angle(s2)))
        so = ea.wrap(ea.angle(s2) - to); qo = ea.wrap(ea.angle(q2) - to)
        cross = ok & (np.abs(so) > 45) & (np.abs(so) <= 135) & (flag == 1)
        sp = lambda m: np.median(np.linalg.norm(q2[m], axis=-1) / np.linalg.norm(s2[m], axis=-1))
        p = lambda m: np.percentile(err[m], 90)
        print(f"{name:10s} {arm:15s} | {np.median(err[ok]):5.1f} {p(ok):5.1f} {100*np.mean(err[ok]>90):5.1f} | {p(ok&(flag==4)):7.1f} {p(ok&(flag==5)):7.1f} {p(ok&(flag==1)):8.1f} | {np.median(np.abs(qo[cross])/np.abs(so[cross])):9.2f} | {sp(ok):8.2f} {sp(ok&(flag==4)):4.2f} {sp(ok&(flag==5)):4.2f} {sp(ok&(flag==1)):5.2f} {sp(ok&(dist<4)):6.2f}")
    print()
