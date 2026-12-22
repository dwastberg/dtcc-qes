import json, sys, numpy as np
from scipy import ndimage
sys.path.insert(0, "/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison")
import error_attribution as ea, reference_check as ref, rerun_current as rr
from case import ROOT
base = json.loads((ROOT / "output" / "case.json").read_text()); sel = ref.cases(base)
p3 = np.load("/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison/quality_investigation/results/alpha/eta1.npz")
for name in ea.CASES:
    case = sel[name]; lay = ref.layout(case); att = dict(np.load(ea.OUT / f"{name}.npz"))
    r = rr.solve(case, "production")
    gx = r.x + float(r.origin[0]); gy = r.y + float(r.origin[1]); res = float(gx[1] - gx[0])
    i = np.clip(np.round((lay["x"] - gx[0]) / res).astype(int), 0, len(gx) - 1)
    j = np.clip(np.round((lay["y"] - gy[0]) / res).astype(int), 0, len(gy) - 1)
    to = ea.flow_to(case)
    print(f"\n{name}")
    for h, zh in enumerate(lay["heights"]):
        k = int(np.argmin(np.abs(r.z - zh)))
        solid = np.isin(np.asarray(r.cell_flags[k]), (0, 2))
        d, (ii, jj) = ndimage.distance_transform_edt(~solid, return_indices=True)
        # normal: from nearest solid cell to this cell (in index space: axis0=y, axis1=x)
        ny_, nx_ = np.mgrid[0:solid.shape[0], 0:solid.shape[1]]
        nvec = np.stack([(nx_ - jj) , (ny_ - ii)], -1).astype(float)  # x, y
        nvec /= np.maximum(np.linalg.norm(nvec, axis=-1, keepdims=True), 1e-9)
        n = nvec[np.ix_(j, i)]; dist = d[np.ix_(j, i)] * res
        flag = att["flag"][h]; s = att["sim"][h][..., :2]; q = att["production"][h][..., :2]; q3 = p3[f"{name}|phase3_package"][h][..., :2]
        m = (flag == 4) & np.isfinite(s).all(-1) & (np.linalg.norm(np.nan_to_num(s), axis=-1) >= .5) & (dist <= 12)
        def along_share(v):
            u = v[m] / np.linalg.norm(v[m], axis=-1, keepdims=True)
            c = np.abs(np.sum(u * n[m], -1))  # |cos| to wall normal
            return 100 * np.mean(c < 0.5), 100 * np.mean(np.sum(u * n[m], -1) < -0.5)  # along-wall (>60 deg from normal), toward wall
        sa, st = along_share(s); qa, qt = along_share(q)
        # inflow-relative regime of sim in these points
        so = np.abs(ea.wrap(ea.angle(s[m]) - to))
        print(f"  z={zh:5.2f} cavity pts<=12m n={m.sum():4d}: along-wall sim {sa:4.0f}% qes {qa:4.0f}% | toward-wall sim {st:4.0f}% qes {qt:4.0f}% | sim crossing {100*np.mean((so>45)&(so<=135)):3.0f}%")
