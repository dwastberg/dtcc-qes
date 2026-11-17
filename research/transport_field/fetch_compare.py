"""Error by upwind fetch for several models (Case E both states, Case D): fetch_compare.py"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "validation"))
from fetch import fetch  # noqa: E402

BINS = ((0, 10), (10, 20), (20, 40), (40, 80), (80, 201))


def models(case, state, label):
    name = f"{case}_{state}_{label}_r2".replace(" ", "").replace(".", "p")
    base = np.load(HERE / "cache" / f"{name}.npz")
    out = {"dtcc-qes default": base["probe_K"]}
    w = HERE / "out" / "options" / "w3tb" / f"{name}.npz"
    if w.exists():
        d = np.load(w)
        out["wake=3 tb=1 vector"] = d["probe_K"]
        out["wake=3 tb=1 scalar"] = d["probe_K_scalar"]
    t = HERE / "out" / "fit_local" / f"{name}.npz"
    if t.exists():
        d = np.load(t)
        out["transport (fit, local) matched_s"] = np.sqrt((d["probe_K"] * d["correction"]) ** 2 + 2 * d["k"])
    return base, out


def main():
    from aij import tables
    for state in ("before", "after"):
        m = tables.load_results_e(state)
        F, M, S = [], [], {}
        for c, label in enumerate(m.labels):
            base, out = models("E", state, label)
            F.append(fetch(base["solid"][1], base["x"], base["y"], base["probe_xyz"][:, :2], float(base["direction"])))
            M.append(m.values[:, c])
            for k, v in out.items():
                S.setdefault(k, []).append(v)
        F, M = np.concatenate(F), np.concatenate(M)
        ok = np.isfinite(M)
        print(f"Case E {state}: mean error (model - measured) by upwind fetch at 2 m; measured mean per bin in the first row")
        print("  " + " " * 34 + "".join(f"{lo:>4d}-{hi:<4d}m " for lo, hi in BINS) + "  R(log fetch, error)  q")
        print("  " + f"{'measured':34s}" + "".join(f"  {M[ok & (F >= lo) & (F < hi)].mean():.3f}   " for lo, hi in BINS))
        for name, values in S.items():
            v = np.concatenate(values)
            k = ok & np.isfinite(v)
            e = v - M
            hit = np.mean((np.abs(e[k]) <= 0.25 * M[k]) | (np.abs(e[k]) <= 0.05))
            row = "".join(f" {np.mean(e[k & (F >= lo) & (F < hi)]):+.3f}   " for lo, hi in BINS)
            print(f"  {name:34s}{row}  {np.corrcoef(np.log(F[k]), e[k])[0, 1]:+.2f}               {hit:.2f}")


if __name__ == "__main__":
    main()
