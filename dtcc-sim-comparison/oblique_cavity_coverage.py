"""Phase 0c of OBLIQUE_CAVITY_PLAN.md: AIJ D and E probes in a cavity behind an oblique face.

    .venv/bin/python dtcc-sim-comparison/oblique_cavity_coverage.py [--resolution 2]

The run inputs are those of the AIJ package gate (default model, converged settings), but each case is
solved for one iteration only, because the zone flags are written before the solve.

For each probe the script reads the QES flag of its cell. For a cavity probe (flag 4) it finds the nearest
solid cell in the probe's layer (a grid estimate of the nearest wall). The probe is behind an oblique face if
that wall's outward normal is more than 10 degrees from the inflow and faces downwind.

This is coverage only: it bounds which probes lee_cavity could change. No velocity is used.
Plan rev 3 (phase R1) adds cavity_oblique_gated: the cavity probes whose estimated face is more than
22.5 + 0.01 degrees from the inflow, which reflected_gated_v1 can change. The face is the grid estimate above,
exact for walls aligned with the grid and approximate for others.
Output: output/oblique-cavity/aij-coverage.csv.
"""

import argparse
import csv
from dataclasses import replace
import os
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("PACKAGE_GATE_PHASE", "5c")
import package_gate as pg  # noqa: E402

OUT = HERE / "output" / "oblique-cavity"
OBLIQUE = 10.0
GATE = 22.5 + 0.01  # reflected_gated_v1 (OBLIQUE_CAVITY_PLAN.md rev 3, section 3)


def coverage(spec):
    from aij import runner
    from dtcc_qes import wind
    args = runner.inputs(spec)
    run = dict(args["run"])
    run["solver"] = wind.Solver(max_iterations=1)
    result = wind.run(args["city"], args["profile"], **run)
    flags = np.asarray(result.cell_flags)
    gx = np.asarray(result.x) + float(result.origin[0])
    gy = np.asarray(result.y) + float(result.origin[1])
    z = np.asarray(result.z)
    xyz = np.asarray(args["probes"].xyz, float)
    i = np.clip(np.searchsorted(gx, xyz[:, 0]) - 1, 0, len(gx) - 1)
    i = np.where(np.abs(gx[np.minimum(i + 1, len(gx) - 1)] - xyz[:, 0]) < np.abs(gx[i] - xyz[:, 0]), i + 1, i)
    j = np.clip(np.searchsorted(gy, xyz[:, 1]) - 1, 0, len(gy) - 1)
    j = np.where(np.abs(gy[np.minimum(j + 1, len(gy) - 1)] - xyz[:, 1]) < np.abs(gy[j] - xyz[:, 1]), j + 1, j)
    k = np.array([int(np.argmin(np.abs(z - h))) for h in xyz[:, 2]])
    a = np.radians(270.0 - spec.direction)
    d = np.array([np.cos(a), np.sin(a)])
    flag = flags[k, j, i]
    oblique = np.zeros(len(flag), bool)
    normal_face = np.zeros(len(flag), bool)
    gated = np.zeros(len(flag), bool)
    for layer in np.unique(k[flag == 4]):
        solid = np.isin(flags[layer], (0, 2))
        _, (jj, ii) = ndimage.distance_transform_edt(~solid, return_indices=True)
        sel = np.flatnonzero((flag == 4) & (k == layer))
        v = np.stack([i[sel] - ii[j[sel], i[sel]], j[sel] - jj[j[sel], i[sel]]], -1).astype(float)
        v /= np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-9)
        c = v @ d
        ang = np.degrees(np.arccos(np.clip(c, -1, 1)))
        oblique[sel] = (c > 0) & (ang > OBLIQUE)
        normal_face[sel] = (c > 0) & (ang <= OBLIQUE)
        gated[sel] = (c > 0) & (ang > GATE)
    return dict(case=spec.case, state=spec.state, label=spec.label, direction=spec.direction,
                probes=len(flag), cavity=int((flag == 4).sum()), cavity_oblique=int(oblique.sum()),
                cavity_oblique_gated=int(gated.sum()),
                cavity_normal=int(normal_face.sum()), far_wake=int((flag == 5).sum()), canyon=int((flag == 6).sum()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--resolution", type=float, default=2.0)
    args = parser.parse_args()
    pg.setup()
    rows = []
    for spec in pg.specs(args.resolution):
        if spec.case not in ("D", "E"):
            continue
        row = coverage(spec)
        row["resolution"] = args.resolution
        rows.append(row)
        print(row, flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "aij-coverage.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
