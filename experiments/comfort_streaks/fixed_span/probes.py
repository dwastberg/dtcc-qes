"""Capture independent 2 m-high split-fibre measurements and matched solver samples."""
import argparse
import hashlib
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "validation"))
from aij import campaigns, runner, sampling, tables
from dtcc_qes import wind
from dtcc_qes.turbulence import NUMERICS_VERSION


def capture(spec, out):
    args = runner.inputs(spec)
    obs = tables.load_exp_s() if spec.case == "D" else tables.load_results_ab(spec.case)
    section = obs.measured if spec.case == "D" else obs.section != "vertical"
    select = section & np.isclose(obs.xyz[:, 2], 2)
    assert spec.direction == obs.direction == 270.
    points = obs.xyz[select]
    result = wind.run(args["city"], args["profile"], **args["run"])
    if not result.diagnostics.converged:
        raise RuntimeError(f"AIJ {spec.case} {spec.resolution} m failed to converge")
    sample = sampling.probe_sample(result, points)
    observed = obs.reference["speed"]
    simulated = args["reference_speed"]
    np.savez_compressed(out / f"{spec.case}-{spec.resolution:g}.npz",
                        ids=obs.ids[select], xyz=points, method=sample["method"],
                        observed_u=obs.velocity[select, 0] / observed,
                        observed_var=obs.variance[select, 0] / observed**2,
                        u=sample["velocity"][:, 0] / simulated,
                        var=sample["stress"][:, 0] / simulated**2,
                        stress_valid=sample["stress_valid"],
                        mean_sha256=hashlib.sha256(np.ascontiguousarray(result.velocity)).hexdigest(),
                        converged=result.diagnostics.converged, iterations=result.diagnostics.iterations,
                        native=runner.native_identity()["sha256"], version=NUMERICS_VERSION)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for res in (2, 1):
        options = dict(resolution=res, stop="velocity", relaxation="grid", max_iterations=20000)
        for spec in [*(campaigns.case_ab(c, **options) for c in "AB"), campaigns.case_d(0, **options)]:
            capture(spec, args.out)
