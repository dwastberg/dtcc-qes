"""Does the error grow with the open upwind fetch (street aligned with the wind)? fetch.py"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parents[1] / "validation"))


def fetch(solid2d, x, y, points, direction, limit=200.0, step=0.5):
    """Distance upwind from each point to the first solid cell at the probe layer (capped)."""
    angle = np.deg2rad(direction)
    upwind = np.array([np.sin(angle), np.cos(angle)])  # meteorological: wind comes FROM direction
    dx = x[1] - x[0]
    out = np.full(len(points), limit)
    for n, (px, py) in enumerate(points):
        for s in np.arange(step, limit, step):
            qx, qy = px + s * upwind[0], py + s * upwind[1]
            i, j = int(round((qx - x[0]) / dx)), int(round((qy - y[0]) / dx))
            if not (0 <= i < len(x) and 0 <= j < len(y)):
                break
            if solid2d[j, i]:
                out[n] = s
                break
    return out


def main():
    from aij import tables
    np.set_printoptions(precision=3, suppress=True)
    for state in ("before", "after"):
        m = tables.load_results_e(state)
        F, S, M = [], [], []
        for c, label in enumerate(m.labels):
            d = np.load(HERE / "cache" / f"E_{state}_{label}_r2.npz")
            solid = d["solid"][1]
            F.append(fetch(solid, d["x"], d["y"], d["probe_xyz"][:, :2], float(d["direction"])))
            S.append(d["probe_K"])
            M.append(m.values[:, c])
        F, S, M = (np.column_stack(a).ravel() for a in (F, S, M))
        ok = np.isfinite(M)
        F, S, M = F[ok], S[ok], M[ok]
        print(f"Case E {state}: fetch quartiles {np.percentile(F, [25, 50, 75])} m")
        for lo, hi in ((0, 10), (10, 20), (20, 40), (40, 80), (80, 201)):
            k = (F >= lo) & (F < hi)
            print(f"  fetch {lo:3d}-{hi:3d} m: n {k.sum():4d}  measured {M[k].mean():.3f}  dtcc-qes {S[k].mean():.3f}  error {np.mean(S[k] - M[k]):+.3f}")
        print(f"  Spearman-like R(log fetch, error) {np.corrcoef(np.log(F), S - M)[0, 1]:.2f}; R(log fetch, measured) {np.corrcoef(np.log(F), M)[0, 1]:.2f}; R(log fetch, model) {np.corrcoef(np.log(F), S)[0, 1]:.2f}")
    # Case D
    t = tables.load_exp_t()
    print("Case D")
    for c, label in enumerate(t.labels):
        d = np.load(HERE / "cache" / f"D_-_{label.replace(' ', '').replace('.', 'p')}_r2.npz")
        f = fetch(d["solid"][1], d["x"], d["y"], d["probe_xyz"][:, :2], float(d["direction"]))
        mm = t.values[:, c]; ok = np.isfinite(mm)
        long = ok & (f >= 40); short = ok & (f < 40)
        print(f"  {label:9s}: fetch >= 40 m n {long.sum():2d} measured {mm[long].mean():.3f} model {d['probe_K'][long].mean():.3f} | "
              f"< 40 m n {short.sum():2d} measured {mm[short].mean():.3f} model {d['probe_K'][short].mean():.3f}")


if __name__ == "__main__":
    main()
