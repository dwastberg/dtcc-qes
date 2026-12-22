"""Where does QES's remaining direction error against dtcc-sim come from?

    .venv/bin/python dtcc-sim-comparison/error_attribution.py [--arms production phase3_package]

For the three demo reference cases (225, 270, 292.5 degrees; dtcc-sim's finest mesh), each plane point is
attributed to the QES zone flag of its cell (1 open, 3 upwind cavity, 4 wake cavity, 5 far wake, 6 canyon,
9 sidewall, 10 rooftop), to its distance from the nearest building and to the dtcc-sim flow regime (aligned
with the inflow, crossing it, or against it). Direction is primary (dtcc-sim is trusted for direction);
speed ratio is information. Writes output/error-attribution/{points.npz,zones.csv,distance.csv,regime.csv}.
"""

import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import reference_check as ref  # noqa: E402
import rerun_current as rr  # noqa: E402
from case import ROOT  # noqa: E402
from report import sample_qes  # noqa: E402

OUT = ROOT / "output" / "error-attribution"
CASES = ("demo-225", "demo-270", "demo-292.5")
ZONES = {1: "open", 3: "upwind_cavity", 4: "wake_cavity", 5: "far_wake", 6: "canyon", 9: "sidewall", 10: "rooftop"}
DISTANCE_BINS = (0, 2, 4, 8, 16, 32, 1e9)


def angle(uv):
    return np.degrees(np.arctan2(uv[..., 1], uv[..., 0]))


def wrap(d):
    return (d + 180.0) % 360.0 - 180.0


def flow_to(case):
    """Mathematical direction the inflow blows towards (meteorological 'from' + 180)."""
    wind = case["wind"]["direction"]
    return wrap(270.0 - wind)


def points(name, case, lay, arms):
    folder = ref.REFERENCE / name
    meshes = ref.sim_samples(folder, case, lay)
    sim = meshes[min(meshes)]["plane"]  # finest mesh, (H, ny, nx, 3)
    out = dict(sim=sim)
    for arm in arms:
        result = rr.solve(case, arm)
        top = lay["heights"].max()
        volume = ref.qes_volume(result, top)
        out[arm] = sample_qes(volume, lay["x"], lay["y"], lay["heights"], 3)
        if "flag" not in out:
            gx = result.x + float(result.origin[0])
            gy = result.y + float(result.origin[1])
            i = np.clip(np.searchsorted(gx, lay["x"]) - 1, 0, len(gx) - 1)
            i = np.where(np.abs(gx[np.minimum(i + 1, len(gx) - 1)] - lay["x"]) < np.abs(gx[i] - lay["x"]), i + 1, i)
            j = np.clip(np.searchsorted(gy, lay["y"]) - 1, 0, len(gy) - 1)
            j = np.where(np.abs(gy[np.minimum(j + 1, len(gy) - 1)] - lay["y"]) < np.abs(gy[j] - lay["y"]), j + 1, j)
            flags, dist = [], []
            for h in lay["heights"]:
                k = int(np.argmin(np.abs(result.z - h)))
                layer = np.asarray(result.cell_flags[k])
                solid = (layer == 0) | (layer == 2)
                d = ndimage.distance_transform_edt(~solid) * float(gx[1] - gx[0])
                flags.append(layer[np.ix_(j, i)])
                dist.append(d[np.ix_(j, i)])
            out["flag"], out["distance"] = np.stack(flags), np.stack(dist)
        print(name, arm, "solved", flush=True)
        del result, volume
    return out


def rows(table, name, arm, key, labels, sim, qes, groups, regime_to):
    """One row per group: count, share of the total direction-error mass, median/p90 error, reversed share."""
    s, q = sim[..., :2], qes[..., :2]
    ok = np.isfinite(s).all(-1) & np.isfinite(q).all(-1)
    ok &= (np.linalg.norm(np.nan_to_num(s), axis=-1) >= ref.CALM) & (np.linalg.norm(np.nan_to_num(q), axis=-1) >= ref.CALM)
    err = np.abs(wrap(angle(q) - angle(s)))
    total = err[ok].sum()
    for g, label in labels.items():
        m = ok & (groups == g)
        if m.sum() < 10:
            continue
        e = err[m]
        ratio = np.linalg.norm(q[m], axis=-1) / np.linalg.norm(s[m], axis=-1)
        table.append({"case": name, "arm": arm, key: label, "n": int(m.sum()), "share_points": m.sum() / ok.sum(),
                      "share_error": e.sum() / total, "median_deg": np.median(e), "p90_deg": np.percentile(e, 90),
                      "reversed_pct": 100 * np.mean(e > 90), "speed_ratio_median": np.median(ratio)})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arms", nargs="+", default=["production", "phase3_package"], choices=list(rr.ARMS))
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    base = json.loads((ROOT / "output" / "case.json").read_text())
    selected = ref.cases(base)
    zones, distance, regime, saved = [], [], [], {}
    for name in CASES:
        case = selected[name]
        lay = ref.layout(case)
        cache = OUT / f"{name}.npz"
        if cache.is_file() and all(a in np.load(cache).files for a in args.arms):
            data = dict(np.load(cache))
        else:
            data = points(name, case, lay, args.arms)
            np.savez_compressed(cache, **data)
        sim = data["sim"]
        dist_class = np.digitize(data["distance"], DISTANCE_BINS) - 1
        dist_labels = {i: f"{DISTANCE_BINS[i]:g}-{DISTANCE_BINS[i + 1]:g} m" for i in range(len(DISTANCE_BINS) - 1)}
        off = np.abs(wrap(angle(sim) - flow_to(case)))
        reg = np.where(off <= 45, 0, np.where(off <= 135, 1, 2))
        for arm in args.arms:
            rows(zones, name, arm, "zone", ZONES, sim, data[arm], data["flag"], None)
            rows(distance, name, arm, "distance", dist_labels, sim, data[arm], dist_class, None)
            rows(regime, name, arm, "regime", {0: "with inflow", 1: "crossing", 2: "against inflow"}, sim, data[arm], reg, None)
    for path, table in (("zones.csv", zones), ("distance.csv", distance), ("regime.csv", regime)):
        with open(OUT / path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(table[0]))
            writer.writeheader()
            for row in table:
                writer.writerow({k: (f"{v:.3f}" if isinstance(v, float) else v) for k, v in row.items()})
        print("Wrote", OUT / path)


if __name__ == "__main__":
    main()
