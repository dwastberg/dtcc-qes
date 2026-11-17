"""Probe K of the shipped wake=3 / tall_buildings options for Cases C, D and E at 2 m (for the fetch test).

options_runs.py <tag> <cases> key=value ...  ->  out/options/<tag>/<cache name>.npz with probe_K, probe_K_scalar
"""
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "validation"))
import fields  # noqa: E402

if __name__ == "__main__":
    from aij import runner, sampling
    from dtcc_qes import wind
    tag, cases = sys.argv[1], sys.argv[2]
    options = {k: int(v) for k, v in (a.split("=") for a in sys.argv[3:])}
    out = HERE / "out" / "options" / tag
    out.mkdir(parents=True, exist_ok=True)
    for case in cases:
        for spec in fields.specs(case):
            spec = replace(spec, parameterizations=tuple(options.items()), turbulence=True)
            path = out / f"{fields.name(spec)}.npz"
            if path.exists():
                continue
            args = runner.inputs(spec)
            result = wind.run(args["city"], args["profile"], **args["run"])
            s = sampling.probe_sample(result, args["probes"].xyz)
            uref = args["reference_speed"]
            n = len(s["speed"])
            deficit = np.asarray(s.get("wake_deficit", np.full(n, np.nan)), dtype=float)
            wake_tke = np.asarray(s.get("wake_tke", np.full(n, np.nan)), dtype=float)
            inflow_tke = float(result.metadata["wake"]["inflow_tke"]["value"]) if result.metadata.get("wake") else np.nan
            speed = np.asarray(s["speed"], dtype=float)
            scalar = np.sqrt(speed ** 2 + 2 * (inflow_tke * (1 - deficit) ** 2 + wake_tke))  # result.scalar_speed()
            np.savez(path, probe_ids=np.asarray(args["probes"].ids), probe_xyz=np.asarray(args["probes"].xyz),
                     probe_K=speed / uref, probe_K_scalar=scalar / uref, wake_deficit=deficit)
            print(path.name, flush=True)
