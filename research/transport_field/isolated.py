"""Mechanism test on the isolated buildings (AIJ Cases A and B, split-fibre mean vectors).

Not used to choose anything: it asks whether the transported deficit of ONE building, with the
predeclared constants, has the measured width and decay. isolated.py <tag> [key=value ...]
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "validation"))
import run_one  # noqa: E402


def main(tag, overrides):
    from aij import tables
    np.set_printoptions(linewidth=220, precision=2, suppress=True)
    out = {}
    for case in "AB":
        name = f"{case}_-_0degp_r2"
        res, arrays = run_one.run(name, tag=tag, **overrides)
        r = tables.load_results_ab(case)
        assert list(r.ids) == list(arrays["probe_ids"])
        uh = r.reference["speed"]
        measured = np.linalg.norm(r.velocity, axis=1) / uh
        k0, q, c, inflow = arrays["probe_K"], arrays["q"], arrays["correction"], arrays["inflow"]
        variants = dict(qes=k0, inflow=inflow, budget=q, product=k0 * q / inflow, matched=k0 * c)
        b = 16.0 if case == "A" else 8.0
        print(f"Case {case}: {res['seconds']:.0f} s, picard {len(res['history'])}, last p99 change {res['history'][-1]['q_p99']:.4f}")
        for section in sorted(set(r.section)):
            m = (r.section == section) & np.isfinite(measured) & np.isfinite(q)
            line = f"  {section:10s} n {m.sum():3d}"
            for v, values in variants.items():
                e = values[m] - measured[m]
                hit = np.mean((np.abs(e) <= 0.25 * measured[m]) | (np.abs(e) <= 0.05))
                line += f" | {v} q {hit:.2f} bias {e.mean():+.3f}"
                out[f"{case}-{section}-{v}"] = dict(q=float(hit), bias=float(e.mean()), mae=float(np.abs(e).mean()))
            print(line)
        # the lowest horizontal section: profiles across the wake behind the building
        section = [s for s in sorted(set(r.section)) if s != "vertical"][0]
        m = r.section == section
        xs = np.unique(np.round(r.xyz[m, 0] / b, 2))
        print(f"  {section}: speed / U_H across the wake (y/b from the centreline outwards)")
        for x in xs[xs > 0.9]:
            row = m & np.isclose(r.xyz[:, 0] / b, x, atol=0.01)
            order = np.argsort(-r.xyz[row, 1])
            print(f"   x/b {x:5.2f}  y/b     ", -r.xyz[row, 1][order] / b)
            for v in ("qes", "budget", "matched"):
                print(f"              {v:8s}", variants[v][row][order])
            print("              measured", measured[row][order])
    return out


if __name__ == "__main__":
    overrides = {}
    for item in sys.argv[2:]:
        key, value = item.split("=")
        overrides[key] = value if key in ("drag_model", "stress") else float(value) if key == "drag_coefficient" else int(float(value))
    main(sys.argv[1], overrides)
