"""Solve one cached run and save q and the probe values: run_one.py <cache name> [key=value ...]"""
import sys
from dataclasses import replace
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
import transport as T

HERE = Path(__file__).parent


def run(name, tag="central", save_field=False, **overrides):
    data = dict(np.load(HERE / "cache" / f"{name}.npz"))
    params = replace(T.Params(), **overrides)
    res = T.solve(data, params)
    pv = T.probe_values(res, data["probe_xyz"])
    out = HERE / "out" / tag
    out.mkdir(parents=True, exist_ok=True)
    arrays = dict(probe_K=data["probe_K"], probe_xyz=data["probe_xyz"], probe_ids=data["probe_ids"],
                  seconds=res["seconds"], picard=len(res["history"]), last_change=res["history"][-1]["change"], **pv)
    if save_field:
        g = res["geometry"]
        arrays.update(q_field=res["q"].astype(np.float32), k_field=res["k"].astype(np.float32), fluid=g.fluid, x=g.x, y=g.y, zc=g.zc, inflow_profile=g.inflow,
                      frontal=g.frontal.astype(np.float32), velocity=g.velocity.astype(np.float32),
                      ratio_mean=g.ratio_mean.astype(np.float32), reference_speed=g.reference_speed)
    np.savez(out / f"{name}.npz", **arrays)
    return res, arrays


if __name__ == "__main__":
    overrides = {}
    for item in sys.argv[2:]:
        key, value = item.split("=")
        overrides[key] = value if key in ("tag", "drag_model", "stress") else float(value) if key == "drag_coefficient" else type(getattr(T.Params(), key))(float(value))
    tag = overrides.pop("tag", "central")
    res, arrays = run(sys.argv[1], tag=tag, save_field=True, verbose=True, **overrides)
    print("seconds", round(res["seconds"], 1))
