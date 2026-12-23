"""Phase R1 checks of OBLIQUE_CAVITY_PLAN.md rev 3 (lee_cavity=reflected_gated_v1).

    .venv/bin/python dtcc-sim-comparison/oblique_cavity_r1.py [--skip-resolve]

1. reflected_v1 is bitwise unchanged: re-solve the seven development cases and the control on both canyon
   settings and compare the sampled planes and flags with phase 2's cache (output/oblique-cavity/phase2).
2. Gate against strata (production canyon): every stratum point of phase 2 (a QES cavity cell within 12 m of
   an oblique lee face) is traced at the end of the wake stage under legacy, reflected_v1 and
   reflected_gated_v1. A cell is "legacy" if the gated faces equal legacy's, "reflected" if they equal
   reflected_v1's, "mixed" if neither (a cell whose faces two lee faces wrote), and "same" where legacy and
   reflected_v1 agree (no oblique write). Counted by stratum and by the nearest face's angle. The plan's
   exception: more than 5 % of weak-stratum points in reflected cells.
3. Boundary points: stratum points whose nearest face angle lies within 0.01 deg of 22.5 deg (the points the
   section 4 tolerance can move).

Output: output/oblique-cavity/r1/{resolve.csv, gate.csv, gate_angle.csv}.
"""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import oblique_cavity_check as oc  # noqa: E402
import oblique_cavity_phase2 as p2  # noqa: E402
import reference_check as ref  # noqa: E402
import rerun_current as rr  # noqa: E402
from case import ROOT, flat_city  # noqa: E402
from solvers import qes_profile  # noqa: E402

OUT = ROOT / "output" / "oblique-cavity" / "r1"
SETTINGS = ("legacy", "reflected_v1", "reflected_gated_v1")
STRATA = {1: "clean", 2: "weak", 3: "taller"}
BATCH = 500


def wake_faces(case, px, py, pz, lee):
    """Horizontal face velocities (u-, u+, v-, v+) after the wake stage, of the QES cell containing each point
    (at the layer nearest its height)."""
    from dtcc_qes import wind
    options = dict(resolution=1.0, bounds=tuple(case["domain"]), terrain=case["domain"][2],
                   footprints=wind.Footprints(fallback="tallest"), height_policy="allow_estimated",
                   parameterizations=wind.Parameterizations(**rr.ARMS["production"], lee_cavity=lee),
                   solver=wind.Solver(raise_on_failure=True), turbulence=wind.Turbulence())
    model = wind.prepare(flat_city(case), qes_profile(case), **options)
    try:
        prepared = model._prepared
        condition = wind._native_condition(prepared.domain["profile"])
        options_n = wind._native_solver(wind.Solver(method="sor", max_iterations=1))  # trace control runs SOR only
        b = case["domain"]
        monitor = wind.MonitorSpec(region=(float(b[0]), float(b[3]), float(b[1]), float(b[4])), heights=(),
                                   frame="world", history_limit=4,
                                   receptors=(wind.Receptor("p", b[0] + 5.0, b[1] + 5.0, 2.0, required=False),))
        control = wind.Solver(max_iterations=1, max_solve_seconds=3600, checkpoint_interval=1,
                              monitor=monitor)._native(prepared.origin, None)
        origin, spacing = prepared.origin, float(prepared.resolution)
        centres = wind._layer_heights(prepared)
        ci = np.floor((px - origin[0]) / spacing).astype(int)
        cj = np.floor((py - origin[1]) / spacing).astype(int)
        ck = np.abs(centres[None, :] - pz[:, None]).argmin(1)
        cells, back = np.unique(np.column_stack([ci, cj, ck]), axis=0, return_inverse=True)
        out = np.empty((len(cells), 4))
        for c0 in range(0, len(cells), BATCH):
            chunk = cells[c0:c0 + BATCH]
            native = model._runner._solve_trace(condition, options_n, control=control, cells=chunk.tolist())
            frames = native["trace"]["frames"]
            after = max(n for n, f in enumerate(frames) if f["stage"] == "wake" and f["building"] < 0)
            out[c0:c0 + BATCH] = np.asarray(frames[after]["faces"], np.float64)[:, :4]
        return out[back.ravel()]
    finally:
        model.close()


def resolve(every):
    rows = []
    for name in (p2.CONTROL,) + p2.CASES:
        case = every[name]
        lay = ref.layout(case)
        cache = dict(np.load(p2.OUT / f"{name}.npz"))
        for canyon in p2.CANYONS:
            plane, flags, diag = p2.solve(case, lay, canyon, "reflected_v1")
            old, old_flags = cache[f"{canyon}_reflected_v1"], cache[f"flag_{canyon}_reflected_v1"]
            same = bool(np.array_equal(plane, old, equal_nan=True) and np.array_equal(flags, old_flags))
            rows.append(dict(case=name, canyon=canyon, bitwise_equal=same,
                             max_abs_diff=float(np.nanmax(np.abs(plane - old))), iterations=diag["iterations"]))
            print("resolve", rows[-1], flush=True)
    return rows


def gate(every):
    rows, angle_rows, boundary = [], [], []
    bins = [(10.0, 15.0), (15.0, 20.0), (20.0, 22.5), (22.5, 22.51), (22.51, 25.0), (25.0, 30.0), (30.0, 45.0),
            (45.0, 60.0), (60.0, 90.0)]
    for name in (p2.CONTROL,) + p2.CASES:
        case = every[name]
        lay = ref.layout(case)
        cache = dict(np.load(p2.OUT / f"{name}.npz"))
        flags = cache["flag_production_legacy"]
        code, n, _ = p2.strata(case, lay, flags)
        d = oc.flow_vector(case)
        angle = np.degrees(np.arccos(np.clip(n @ d, -1, 1)))
        hh, jj, ii = np.nonzero(code > 0)
        if not len(hh):
            print(name, "no stratum points", flush=True)
            continue
        px, py, pz = lay["x"][ii], lay["y"][jj], np.asarray(lay["heights"], float)[hh]
        faces = {lee: wake_faces(case, px, py, pz, lee) for lee in SETTINGS}
        L, R, G = faces["legacy"], faces["reflected_v1"], faces["reflected_gated_v1"]
        differs = np.abs(R - L).max(1) > 1e-6
        kind = np.where(~differs, "same", np.where(np.all(G == L, 1), "legacy",
                                                    np.where(np.all(G == R, 1), "reflected", "mixed")))
        stratum = code[hh, jj, ii]
        a = angle[hh, jj, ii]
        for s, label in STRATA.items():
            sel = stratum == s
            row = dict(case=name, stratum=label, points=int(sel.sum()))
            row.update({k: int((kind[sel] == k).sum()) for k in ("same", "legacy", "reflected", "mixed")})
            rows.append(row)
            print("gate", row, flush=True)
        for lo, hi in bins:
            sel = (a > lo) & (a <= hi)
            row = dict(case=name, angle_lo=lo, angle_hi=hi, points=int(sel.sum()))
            row.update({k: int((kind[sel] == k).sum()) for k in ("same", "legacy", "reflected", "mixed")})
            angle_rows.append(row)
        boundary.append(dict(case=name, points_within_0p01_of_22p5=int((np.abs(a - p2.WEAK) <= p2.WEAK_TOL).sum())))
    return rows, angle_rows, boundary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-resolve", action="store_true")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    every = ref.cases(json.loads((ROOT / "output" / "case.json").read_text()))
    rows, angle_rows, boundary = gate(every)
    p2.write(OUT / "gate.csv", rows)
    p2.write(OUT / "gate_angle.csv", angle_rows)
    p2.write(OUT / "boundary.csv", boundary)
    weak = [r for r in rows if r["stratum"] == "weak"]
    total = sum(r["points"] for r in weak)
    reflected = sum(r["reflected"] for r in weak)
    print(f"weak-stratum points in reflected cells: {reflected} of {total} "
          f"({100 * reflected / max(total, 1):.2f} %; plan exception above 5 %)")
    print("boundary points:", boundary)
    if not args.skip_resolve:
        res = resolve(every)
        p2.write(OUT / "resolve.csv", res)
        print("reflected_v1 bitwise equal to phase 2 cache:", all(r["bitwise_equal"] for r in res))


if __name__ == "__main__":
    main()
