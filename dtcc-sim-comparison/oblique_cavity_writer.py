"""Which building's cavity wrote each point of the oblique-cavity check (QES read-only construction trace).

    .venv/bin/python dtcc-sim-comparison/oblique_cavity_writer.py

The plan asks for the lee face "that wrote it (from the wake trace, or else the nearest lee face)"; phase 0b
used the nearest face. This adds the building whose cavity last overwrote each point's cell during the wake
stage (as validation/wake_overlap.py does), production settings at 1 m. Writes writer columns into
output/oblique-cavity/failure-points-writer.csv.
"""
import csv, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import oblique_cavity_check as oc, reference_check as ref, rerun_current as rr
from case import ROOT, flat_city
from solvers import qes_profile

def writers(case, pts):
    from dtcc_qes import wind
    options = dict(resolution=1.0, bounds=tuple(case["domain"]), terrain=case["domain"][2],
                   footprints=wind.Footprints(fallback="tallest"), height_policy="allow_estimated",
                   parameterizations=wind.Parameterizations(), solver=wind.Solver(raise_on_failure=True),
                   turbulence=wind.Turbulence())
    model = wind.prepare(flat_city(case), qes_profile(case), **options)
    try:
        prepared = model._prepared
        origin, spacing = prepared.origin, float(prepared.resolution)
        centres = wind._layer_heights(prepared)
        xyz = np.array([[float(p["x"]), float(p["y"]), float(p["z"])] for p in pts])
        i = np.floor((xyz[:, 0] - origin[0]) / spacing).astype(int)
        j = np.floor((xyz[:, 1] - origin[1]) / spacing).astype(int)
        k = np.array([int(np.abs(centres - z).argmin()) for z in xyz[:, 2]])
        cells = np.column_stack([i, j, k])
        unique, back = np.unique(cells, axis=0, return_inverse=True)
        condition = wind._native_condition(prepared.domain["profile"])
        options_n = wind._native_solver(wind.Solver(method="sor", max_iterations=1))  # trace control runs SOR only
        lo, hi = xyz[:, :2].min(0) - 10, xyz[:, :2].max(0) + 10
        monitor = wind.MonitorSpec(region=(float(lo[0]), float(hi[0]), float(lo[1]), float(hi[1])), heights=(), frame="world",
                                   history_limit=4, receptors=(wind.Receptor("p", *map(float, xyz[0]), required=False),))
        control = wind.Solver(max_iterations=1, max_solve_seconds=3600, checkpoint_interval=1, monitor=monitor)._native(origin, None)
        last_cav = np.full(len(unique), -1)
        n_cav = np.zeros(len(unique), int)
        native = None
        for c0 in range(0, len(unique), 500):
            chunk = unique[c0:c0 + 500]
            native = model._runner._solve_trace(condition, options_n, control=control, cells=chunk.tolist(),
                                                maximum_frames=1024, building_frames=True)
            frames = native["trace"]["frames"]
            stages = [(f["stage"], f["building"]) for f in frames]
            before = max(n for n, (s_, b) in enumerate(stages) if s_ == "cavity" and b < 0)
            after = max(n for n, (s_, b) in enumerate(stages) if s_ == "wake" and b < 0)
            wake = [n for n in range(before + 1, after) if stages[n][0] == "wake" and stages[n][1] >= 0]
            H = lambda f: np.asarray(f["faces"], float)[:, :4]
            prev = H(frames[before])
            for n in wake:
                cur = H(frames[n])
                changed = cur != prev
                with np.errstate(divide="ignore", invalid="ignore"):
                    ratio = np.where(changed, cur / prev, 1.0)
                mult = np.where(changed, (prev != 0) & (ratio >= 0) & (ratio < 1), True).all(1)
                cav = changed.any(1) & ~mult
                last_cav[c0:c0 + 500] = np.where(cav, frames[n]["building"], last_cav[c0:c0 + 500])
                n_cav[c0:c0 + 500] += cav
                prev = cur
    finally:
        model.close()
    last_cav, n_cav = last_cav[back.ravel()], n_cav[back.ravel()]
    table = np.asarray(native["trace"]["buildings"])  # native_index, id, cx, cy, ci, cj, xmin, ymin, xmax, ymax, height
    # map native index to case building by centroid
    cents = np.array([np.asarray(b["rings"][0], float).mean(0) for b in case["buildings"]])
    native_to_case = {}
    for row in table:
        c = np.array([row[2], row[3]]) + np.asarray(origin[:2])
        native_to_case[int(row[0])] = int(np.argmin(np.linalg.norm(cents - c, axis=1)))
    return np.array([native_to_case.get(int(b), -1) if b >= 0 else -1 for b in last_cav]), n_cav

def main():
    every = ref.cases(json.loads((ROOT / "output" / "case.json").read_text()))
    rows = list(csv.DictReader(open(ROOT / "output/oblique-cavity/failure-points.csv")))
    out = []
    for name in oc.CASES:
        pts = [r for r in rows if r["case"] == name]
        w, n = writers(every[name], pts)
        for r, a, b in zip(pts, w, n):
            r["writer"] = int(a); r["n_cavities"] = int(b)
            r["writer_H"] = float(every[name]["buildings"][a]["height"]) if a >= 0 else np.nan
            out.append(r)
        same = np.mean([int(r["writer"]) == int(r["building"]) for r in pts if r["stable"] == "True"])
        print(name, len(pts), f"writer = nearest-face building for {100*same:.0f}% of stable points", flush=True)
    with open(ROOT / "output/oblique-cavity/failure-points-writer.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(out[0])); wr.writeheader(); wr.writerows(out)

if __name__ == "__main__":
    main()
