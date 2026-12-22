import json, sys, numpy as np
sys.path.insert(0, "/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison")
import error_attribution as ea, reference_check as ref
from case import ROOT
D = "/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison/quality_investigation/results/alpha/"
base = json.loads((ROOT / "output" / "case.json").read_text()); sel = ref.cases(base)
etas = ["0.1", "0.25", "0.5", "1", "2", "4"]
runs = {e: np.load(D + f"eta{e}.npz") for e in etas}
print(f"{'case':11s} {'arm':15s} {'eta':>5s} | {'med':>5s} {'p90':>5s} {'rev%':>5s} | p90@1.75 p90@5 p90@10 | turn(open) turn(cross) | spd_ratio wall<4m_ratio")
for name in ea.CASES:
    att = dict(np.load(ea.OUT / f"{name}.npz")); sim = att["sim"]; flag = att["flag"]; dist = att["distance"]
    to = ea.flow_to(sel[name])
    for arm in ("production", "phase3_package"):
        for e in etas:
            q = runs[e][f"{name}|{arm}"]
            s2, q2 = sim[..., :2], q[..., :2]
            ok = np.isfinite(s2).all(-1) & np.isfinite(q2).all(-1)
            ok &= (np.linalg.norm(np.nan_to_num(s2), axis=-1) >= .5) & (np.linalg.norm(np.nan_to_num(q2), axis=-1) >= .5)
            err = np.abs(ea.wrap(ea.angle(q2) - ea.angle(s2)))
            so = ea.wrap(ea.angle(s2) - to); qo = ea.wrap(ea.angle(q2) - to)
            cross = ok & (np.abs(so) > 45) & (np.abs(so) <= 135)
            turn = np.median(np.abs(qo[cross & (flag == 1)]) / np.abs(so[cross & (flag == 1)]))
            turn_all = np.median(np.abs(qo[cross]) / np.abs(so[cross]))
            ratio = np.linalg.norm(q2[ok], axis=-1) / np.linalg.norm(s2[ok], axis=-1)
            wall = ok & (dist < 4)
            wr = np.median(np.linalg.norm(q2[wall], axis=-1) / np.linalg.norm(s2[wall], axis=-1))
            p90h = [np.percentile(err[h][ok[h]], 90) for h in range(3)]
            print(f"{name:11s} {arm:15s} {e:>5s} | {np.median(err[ok]):5.1f} {np.percentile(err[ok],90):5.1f} {100*np.mean(err[ok]>90):5.1f} | {p90h[0]:7.1f} {p90h[1]:5.1f} {p90h[2]:6.1f} | {turn:9.2f} {turn_all:10.2f} | {np.median(ratio):8.2f} {wr:10.2f}")
        print()
