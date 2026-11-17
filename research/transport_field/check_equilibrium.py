"""Empty-domain checks: the approach profile of each case must survive a long fetch unchanged."""
import sys
from dataclasses import replace
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
import transport as T

HERE = Path(__file__).parent
for name in ("D_-_0degp_r2", "E_before_N_r2", "E_before_SW_r2", "C_1H_0degp_r2"):
    d = dict(np.load(HERE / "cache" / f"{name}.npz"))
    nz = len(d["z"])
    shape = (nz, 60, 300)  # 600 m of fetch at 2 m
    d["solid"] = np.zeros(shape, dtype=bool)
    v = np.zeros(shape + (3,), dtype=np.float32)
    v[..., 0] = d["inflow"][:, 0][:, None, None]
    v[..., 1] = d["inflow"][:, 1][:, None, None]
    d["velocity"] = v
    d["x"] = 2.0 * np.arange(300) + 1.0
    d["y"] = 2.0 * np.arange(60) + 1.0
    for coarsen in (2,):
        r = T.solve(d, replace(T.Params(), coarsen=coarsen, stress=sys.argv[1] if len(sys.argv) > 1 else "tail"))
        g = r["geometry"]
        rel = np.abs(r["q"] - g.inflow[:, None, None]) / g.inflow[:, None, None]
        print(f"{name} coarsen {coarsen}: max |q - U_in| / U_in = {rel.max():.2e} (at 2 m: {rel[1].max():.2e}), "
              f"picard {len(r['history'])}, u*_w/U_ref {np.sqrt(g.wall_stress) / g.reference_speed:.4f}")
