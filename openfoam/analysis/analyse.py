"""Analyse the OpenFOAM reference results against the AIJ Case A data and dtcc-qes.

Usage (from the repository root, after ``qes_case_a.py`` has written the dtcc-qes samples):
    .venv/bin/python openfoam/analysis/analyse.py

Writes ``openfoam/analysis/output/report.json`` and figures in ``openfoam/analysis/output/figures/``,
and prints the tables quoted in OPENFOAM_RESULTS_PLAN.md. Every number in that plan comes from here.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "validation"))
sys.path.insert(0, str(HERE))

from ofresults import Run, all_runs, sample_set  # noqa: E402
from qes_case_a import CENTRE_Z, PLANE_X, PLANE_Y, comparison_points  # noqa: E402

OUT = HERE / "output"
FIG = OUT / "figures"
QES = OUT / "qes"
H, B = 32.0, 16.0
U_H = 4.491
LEVELS = ("L2", "L1", "L067")
LEVEL_DELTA = {"L2": 2.0, "L1": 1.0, "L067": 2.0 / 3.0}


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    return o


def fmt(v, digits=3):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "-"
    return f"{v:.{digits}f}"


def table(rows, headers):
    widths = [max(len(str(h)), *(len(str(r[i])) for r in rows)) for i, h in enumerate(headers)]
    line = "| " + " | ".join(str(h).ljust(w) for h, w in zip(headers, widths)) + " |"
    sep = "|" + "|".join("-" * (w + 2) for w in widths) + "|"
    body = ["| " + " | ".join(str(c).ljust(w) for c, w in zip(r, widths)) + " |" for r in rows]
    return "\n".join([line, sep, *body])


# ---------------------------------------------------------------------------------------------------------
# 1. Run quality

def run_quality() -> list[dict]:
    out = []
    for case in ("01_empty_domain", "02_case_a_0deg_mesh", "03_case_a_0deg_sst", "04_case_a_45deg"):
        for r in all_runs(case):
            s = r.summary
            res = {k.replace("_initial", ""): v["final"] for k, v in s["residuals"].items() if isinstance(v, dict)}
            fm = s.get("flow_metrics", {})
            out.append(dict(case=case, run=r.name, closure=r.closure, level=r.level,
                            cells=len(r.npz["V"]) if (r.path / "fields.npz").exists() else None,
                            iterations=s["residuals"]["iterations"], seconds=s["log"]["execution_time_s"],
                            p_residual=res.get("p"), worst_residual=max(res.values()),
                            drift=s.get("probe_worst_drift_over_Uref"),
                            oscillation=s.get("probe_worst_oscillation_over_Uref"),
                            flags=s["flags"], bounding=s["log"]["bounding_messages"],
                            budget_limited=r.budget["budget_limited"], cd=s.get("forces", {}).get("Cd_x_frontal_UH"),
                            uprime_max=None, wake_over_H=fm.get("wake_recirculation_length_at_2m_over_H"),
                            roof_reverse=fm.get("roof_first_cell_reverse_fraction"),
                            front_reverse_m=fm.get("front_reverse_flow_extent_at_2m_m"),
                            max_speed_ratio_2m=(fm.get("max_speed_ratio_2m_vs_inlet_2m") or {}).get("ratio"),
                            errors=s["errors"]))
    return out


def iterative_unsteadiness(run: Run) -> float:
    """Largest sqrt(tr UPrime2Mean)/U_H over the cells within 3H of the building (iterative wobble)."""
    up = np.asarray(run.npz["UPrime2Mean"], dtype=np.float64)
    c = np.asarray(run.npz["C"])
    near = (np.abs(c[:, 0]) < 3 * H) & (np.abs(c[:, 1]) < 3 * H) & (c[:, 2] < 2 * H)
    tr = up[near, 0] + up[near, 3] + up[near, 5]
    return float(np.sqrt(np.maximum(tr, 0).max()) / U_H)


# ---------------------------------------------------------------------------------------------------------
# 2. Empty domain

def empty_domain() -> dict:
    out = {}
    for r in all_runs("01_empty_domain"):
        inlet = sample_set(r, "profile_x-0168.0") if _has_set(r, "profile_x-0168.0") else None
        here = sample_set(r, "profile_x+0000.0")
        far = sample_set(r, "profile_x+0256.0") if _has_set(r, "profile_x+0256.0") else None
        prof = np.loadtxt(r.path / "inputs" / "inflow_profile.csv", delimiter=",", skiprows=1, ndmin=2) \
            if (r.path / "inputs" / "inflow_profile.csv").exists() else None
        rows = {}
        for z in (2.0, 5.0, 10.0, 20.0, 32.0, 64.0):
            def at(s, key, comp=0):
                v = s[key][:, comp] if s[key].ndim > 1 else s[key]
                return float(np.interp(z, s["z"], v))
            rows[f"{z:g}"] = dict(U_in=at(inlet, "UMean") if inlet else None, U_0=at(here, "UMean"),
                                  k_in=at(inlet, "kMean") if inlet else None, k_0=at(here, "kMean"),
                                  U_far=at(far, "UMean") if far else None, k_far=at(far, "kMean") if far else None)
        out[r.name] = dict(profile=rows, header=None if prof is None else "inflow_profile.csv")
    return out


def _has_set(run: Run, name: str) -> bool:
    folder = run.path / "postProcessing" / "sampleSets"
    t = sorted(folder.iterdir(), key=lambda p: float(p.name))[-1]
    return any(f.name.startswith(name + "_") for f in t.iterdir())


def empty_sets(run: Run) -> list[str]:
    folder = run.path / "postProcessing" / "sampleSets"
    t = sorted(folder.iterdir(), key=lambda p: float(p.name))[-1]
    import re
    return sorted({re.split(r"_(?=(?:epsilon|k|nut|omega|p|U)_)", f.stem, maxsplit=1)[0] for f in t.iterdir()})


# ---------------------------------------------------------------------------------------------------------
# 3. AIJ points

def measured():
    from aij import compare, tables
    data = tables.load_results_ab("A")
    m = compare.ab_measured("A")
    return data, m, compare.ab_strata("A"), compare.null_model("A")


def fields_from(velocity, k, uref=U_H) -> dict:
    v = np.asarray(velocity, dtype=np.float64) / uref
    return dict(K=np.linalg.norm(v, axis=1), U=v[:, 0], W=v[:, 2], V=v[:, 1],
                k=np.asarray(k, dtype=np.float64) / uref ** 2)


def of_at(run: Run, points) -> dict:
    return fields_from(run.sample(points, "UMean"), run.sample(points, "kMean"), run.u_ref)


def qes_load(tag: str):
    path = QES / f"{tag}.npz"
    if not path.exists():
        return None
    z = np.load(path)
    meta = json.loads(bytes(z["meta_json"]).decode())
    return z, meta


def qes_at_aij(tag: str):
    loaded = qes_load(tag)
    if loaded is None:
        return None
    z, meta = loaded
    return fields_from(z["aij_velocity"], z["aij_k"], meta["reference_speed"])


def score_all(sim: dict, meas: dict, strata: dict) -> dict:
    from aij import compare, metrics
    out = {}
    for q in ("K", "U", "W", "k"):
        out[q] = {kk: v for kk, v in metrics.scores(sim[q], meas[q]).items() if kk != "hit_rate_sweep"}
    out["sign"] = compare.sign_scores(sim["U"], meas["U"])
    out["K_by_region"] = {reg: float(np.nanmean(np.abs(sim["K"] - meas["K"])[strata["region"] == reg]))
                          for reg in ("upwind", "roof", "side", "wake")}
    out["K_by_section"] = {sec: float(np.nanmean(np.abs(sim["K"] - meas["K"])[strata["section"] == sec]))
                           for sec in ("vertical", "z=0.125b", "z=1.25b")}
    return out


# ---------------------------------------------------------------------------------------------------------
# 4. Mesh and closure bands

def gci(f1, f2, f3, r21=1.5, r32=2.0):
    """Celik et al. (2008) GCI on the finest grid for grids 1 (fine), 2, 3 (coarse); per point arrays.

    Returns (observed order p, GCI_fine absolute, monotone mask). Non-monotone points use p = 2, Fs = 3.
    """
    e21, e32 = f2 - f1, f3 - f2
    mono = (e21 * e32 > 0) & (np.abs(e21) > 1e-9)
    s = np.sign(e32 / np.where(e21 == 0, 1e-30, e21))
    p = np.full_like(f1, 2.0)
    for _ in range(50):  # fixed-point iteration for unequal ratios
        q = np.log((r21 ** p - s) / (r32 ** p - s))
        p_new = np.abs(np.log(np.abs(e32 / np.where(e21 == 0, 1e-30, e21))) + q) / np.log(r21)
        p = np.where(mono, np.clip(p_new, 0.5, 4.0), 2.0)
    fs = np.where(mono, 1.25, 3.0)
    g = fs * np.abs(e21) / (r21 ** p - 1)
    return p, g, mono


# ---------------------------------------------------------------------------------------------------------
# 5. Fields: OpenFOAM and dtcc-qes on the common planes

def centreline(fields_u, x, z_index):
    return fields_u[z_index]


def reattachment(x, u, start):
    from aij.compare import reattachment as r
    keep = x > start
    return r(x[keep], u[keep])


def plane_metrics(Kq, Ko, xx, yy, valid):
    regions = {
        "upwind (x<-8)": (xx < -8) & (xx > -60) & (np.abs(yy) < 40),
        "side (|x|<=8, 8<|y|<40)": (np.abs(xx) <= 8) & (np.abs(yy) > 8) & (np.abs(yy) < 40),
        "near wake (8<x<72)": (xx > 8) & (xx < 72) & (np.abs(yy) < 40),
        "far wake (72<x<250)": (xx >= 72) & (xx < 250) & (np.abs(yy) < 40),
        "all within 40 m of axis": (xx > -60) & (xx < 250) & (np.abs(yy) < 40),
    }
    out = {}
    for name, m in regions.items():
        m = m & valid & np.isfinite(Kq) & np.isfinite(Ko)
        d = Kq[m] - Ko[m]
        out[name] = dict(n=int(m.sum()), mae=float(np.mean(np.abs(d))), bias=float(np.mean(d)),
                         rmse=float(np.sqrt(np.mean(d ** 2))))
    return out


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    report = {}

    # 1 ---------------------------------------------------------------------------------------------------
    quality = run_quality()
    for row in quality:
        if row["case"] != "01_empty_domain":
            row["uprime_max"] = iterative_unsteadiness(Run(row["case"], row["run"]))
    report["quality"] = quality
    print("\n## Run quality\n")
    print(table([[q["case"][:2], q["run"], q["iterations"], f"{q['seconds'] / 60:.0f}", f"{q['worst_residual']:.0e}",
                  f"{q['drift']:.1e}", "-" if q["uprime_max"] is None else f"{q['uprime_max']:.1e}",
                  q["bounding"], fmt(q["cd"]), fmt(q["wake_over_H"], 2), fmt(q["roof_reverse"], 2),
                  fmt(q["max_speed_ratio_2m"], 3)] for q in quality],
                ["case", "run", "it", "min", "max res", "drift/U_H", "sqrt(u'u')/U_H", "bound", "Cd",
                 "X_R/H", "roof rev", "max K(2m)/K_in"]))

    # 2 ---------------------------------------------------------------------------------------------------
    sets = empty_sets(Run("01_empty_domain", "aij_a_realizableKE_L1"))
    report["empty_sets"] = sets
    emp = {}
    for r in all_runs("01_empty_domain"):
        prof = {}
        names = [s for s in empty_sets(r) if s.startswith("profile_x")]
        for name in names:
            s = sample_set(r, name)
            prof[name] = dict(z=s["z"], U=s["UMean"][:, 0], k=s["kMean"])
        emp[r.name] = prof
    build_name = "profile_x+0000.0"
    inlet_name = "inlet column"
    for prof in emp.values():  # the most upstream column (the first cell centres) differs per level
        prof[inlet_name] = prof[sorted((n for n in prof if n.startswith("profile_x")), key=lambda n: float(n[9:]))[0]]
    rows = []
    report["empty"] = {}
    for name, prof in emp.items():
        a, b_ = prof[inlet_name], prof[build_name]
        rec = {}
        for z in (2.0, 5.0, 10.0, 32.0):
            ua, ub = np.interp(z, a["z"], a["U"]), np.interp(z, b_["z"], b_["U"])
            ka, kb = np.interp(z, a["z"], a["k"]), np.interp(z, b_["z"], b_["k"])
            rec[f"{z:g}"] = dict(dU=ub / ua - 1, dk=kb / ka - 1)
        report["empty"][name] = rec
        rows.append([name] + [f"{100 * rec[z]['dU']:+.1f} / {100 * rec[z]['dk']:+.0f}" for z in ("2", "5", "10", "32")])
    print(f"\n## Empty domain: change from the first cell column to the building position (x = 0), dU % / dk %\n")
    print(table(rows, ["run", "z=2", "z=5", "z=10", "z=32"]))
    _plot_empty(emp, inlet_name, build_name)

    # 3 ---------------------------------------------------------------------------------------------------
    data, meas, strata, null = measured()
    pts = data.xyz
    sims = {}
    for case in ("02_case_a_0deg_mesh", "03_case_a_0deg_sst"):
        for r in all_runs(case):
            sims[f"OF {r.closure} {r.level}"] = of_at(r, pts)
    for tag in ("qes_r2_d270", "qes_r1_d270", "qes_r2_d270_wake3", "qes_r1_d270_wake3", "qes_r2_d270_ofdomain"):
        v = qes_at_aij(tag)
        if v is not None:
            sims[tag] = v
    sims["null (approach flow)"] = null
    scores = {name: score_all(v, meas, strata) for name, v in sims.items()}
    report["aij_scores"] = scores
    print("\n## Against the AIJ Case A measurements (186 points; K = |U|/U_H)\n")
    rows = []
    for name, s in scores.items():
        rows.append([name, fmt(s["K"]["hit_rate"], 2), fmt(s["K"]["mae"]), fmt(s["K"]["bias"], 3), fmt(s["K"]["r"], 2),
                     fmt(s["U"]["mae"]), fmt(s["W"]["mae"]), fmt(s["k"]["mae"], 4), fmt(s["k"]["bias"], 4),
                     fmt(s["sign"]["reverse_recall"], 2), fmt(s["sign"]["false_reverse"], 2)]
                    + [fmt(s["K_by_region"][g]) for g in ("upwind", "roof", "side", "wake")])
    print(table(rows, ["model", "q(K)", "MAE K", "bias K", "r K", "MAE U", "MAE W", "MAE k", "bias k",
                       "rev recall", "false rev", "upwind", "roof", "side", "wake"]))

    # 4 ---------------------------------------------------------------------------------------------------
    print("\n## Mesh and closure bands at the AIJ points (|U|/U_H and k/U_H^2)\n")
    report["bands"] = {}
    rows = []
    for closure in ("realizableKE", "kOmegaSST"):
        f = {lv: sims[f"OF {closure} {lv}"] for lv in LEVELS}
        for q in ("K", "k"):
            p, g, mono = gci(f["L067"][q], f["L1"][q], f["L2"][q])
            d1 = np.abs(f["L1"][q] - f["L067"][q])
            d2 = np.abs(f["L2"][q] - f["L067"][q])
            rec = dict(mean_abs_L1_L067=float(np.nanmean(d1)), mean_abs_L2_L067=float(np.nanmean(d2)),
                       p95_abs_L2_L067=float(np.nanpercentile(d2, 95)),
                       median_p=float(np.nanmedian(p[mono])) if mono.any() else None,
                       monotone_fraction=float(mono.mean()), gci_median=float(np.nanmedian(g)),
                       gci_p90=float(np.nanpercentile(g, 90)))
            report["bands"][f"{closure} {q}"] = rec
            rows.append([closure, q, fmt(rec["mean_abs_L2_L067"], 4), fmt(rec["p95_abs_L2_L067"], 4),
                         fmt(rec["mean_abs_L1_L067"], 4), fmt(rec["monotone_fraction"], 2), fmt(rec["median_p"], 2),
                         fmt(rec["gci_median"], 4), fmt(rec["gci_p90"], 4)])
    for q in ("K", "k"):
        d = np.abs(sims["OF realizableKE L067"][q] - sims["OF kOmegaSST L067"][q])
        report["bands"][f"closure {q}"] = dict(mean_abs=float(np.nanmean(d)), p95=float(np.nanpercentile(d, 95)))
        rows.append(["RKE-SST (L067)", q, fmt(float(np.nanmean(d)), 4), fmt(float(np.nanpercentile(d, 95)), 4),
                     "", "", "", "", ""])
        for tag in ("qes_r2_d270", "qes_r1_d270"):
            if tag in sims:
                d = np.abs(sims[tag][q] - sims["OF realizableKE L067"][q])
                report["bands"][f"{tag}-RKE {q}"] = dict(mean_abs=float(np.nanmean(d)), p95=float(np.nanpercentile(d, 95)))
                rows.append([f"{tag} - RKE L067", q, fmt(float(np.nanmean(d)), 4),
                             fmt(float(np.nanpercentile(d, 95)), 4), "", "", "", "", ""])
    print(table(rows, ["closure", "q", "mean|L2-L067|", "p95|L2-L067|", "mean|L1-L067|", "monotone", "median p",
                       "GCI median", "GCI p90"]))

    # 5 ---------------------------------------------------------------------------------------------------
    cp = comparison_points()
    ofruns = {f"OF {r.closure} {r.level}": r for c in ("02_case_a_0deg_mesh", "03_case_a_0deg_sst") for r in all_runs(c)}
    planes = {}
    for name, r in ofruns.items():
        if r.level == "L2" and "SST" in name:
            continue
        U = r.grid("UMean")
        k = r.grid("kMean")
        planes[name] = {pn: fields_from(r.sample(cp[pn], "UMean", U), r.sample(cp[pn], "kMean", k), r.u_ref)
                        for pn in ("plane_2", "plane_20", "centre")}
    for tag in ("qes_r2_d270", "qes_r1_d270", "qes_r2_d270_wake3", "qes_r2_d270_ofdomain"):
        loaded = qes_load(tag)
        if loaded is None:
            continue
        z, meta = loaded
        planes[tag] = {pn: fields_from(z[f"{pn}_velocity"], z[f"{pn}_k"] if f"{pn}_k" in z else
                                       np.full(len(z[f"{pn}_velocity"]), np.nan), meta["reference_speed"])
                       for pn in ("plane_2", "plane_20", "centre")}
        planes[tag]["valid"] = {pn: z[f"{pn}_valid"] for pn in ("plane_2", "plane_20", "centre")}
    nx, ny, nz = len(PLANE_X), len(PLANE_Y), len(CENTRE_Z)
    xx, yy = np.meshgrid(PLANE_X, PLANE_Y)
    ref = "OF realizableKE L067"
    report["planes"] = {}
    print("\n## dtcc-qes and OpenFOAM on the 2 m and 20 m planes: |U|/U_H difference from " + ref + "\n")
    rows = []
    for name, pl in planes.items():
        if name == ref:
            continue
        for pn in ("plane_2", "plane_20"):
            Ko = planes[ref][pn]["K"].reshape(ny, nx)
            Kq = pl[pn]["K"].reshape(ny, nx)
            valid = pl.get("valid", {}).get(pn, np.ones(nx * ny, bool)).reshape(ny, nx)
            outside = ~((np.abs(xx) <= 8) & (np.abs(yy) <= 8))
            m = plane_metrics(Kq, Ko, xx, yy, valid & outside)
            report["planes"][f"{name} {pn}"] = m
            rows.append([name, pn] + [f"{m[g]['mae']:.3f} ({m[g]['bias']:+.3f})" for g in m])
    print(table(rows, ["model", "plane", *plane_metrics(np.zeros((ny, nx)), np.zeros((ny, nx)), xx, yy,
                                                         np.ones((ny, nx), bool)).keys()]))

    # Centreline and flow features
    print("\n## Flow features on the centreline (y = 0)\n")
    from aij.compare import LITERATURE
    rows = []
    report["features"] = {}
    iz2 = int(np.argmin(np.abs(CENTRE_Z - 2.5)))   # z = 2.5 (centre grid 0.5, 1.5, ...); 2 m by interpolation
    for name, pl in planes.items():
        Uc = pl["centre"]["U"].reshape(nz, nx)
        u2 = np.array([np.interp(2.0, CENTRE_Z, Uc[:, i]) for i in range(nx)])
        u16 = np.array([np.interp(16.0, CENTRE_Z, Uc[:, i]) for i in range(nx)])
        xr2 = reattachment(PLANE_X, u2, 8.0)
        xr16 = reattachment(PLANE_X, u16, 8.0)
        # front: most upstream reverse flow at 2 m
        front = PLANE_X[(PLANE_X < -8) & (u2 < 0)]
        # roof: reverse flow at z = 33.5 above the roof (x in -8..8)
        iz = int(np.argmin(np.abs(CENTRE_Z - 33.5)))
        roof = (PLANE_X > -8) & (PLANE_X < 8)
        roof_rev = float(np.mean(Uc[iz, roof] < 0))
        # roof reattachment: last x where reverse flow at 33.5
        rec = dict(wake_reattach_2m_over_b=None if xr2 is None else (xr2 - 8) / B,
                   wake_reattach_16m_over_b=None if xr16 is None else (xr16 - 8) / B,
                   front_reverse_from_face_m=float(-8 - front.min()) if len(front) else 0.0,
                   roof_reverse_fraction_z33_5=roof_rev)
        for xs in (1, 2, 4, 8):
            x0 = 8 + xs * H
            rec[f"U_2m_at_{xs}H"] = float(np.interp(x0, PLANE_X, u2))
            rec[f"U_16m_at_{xs}H"] = float(np.interp(x0, PLANE_X, u16))
        report["features"][name] = rec
        rows.append([name, fmt(rec["wake_reattach_2m_over_b"], 2), fmt(rec["wake_reattach_16m_over_b"], 2),
                     fmt(rec["front_reverse_from_face_m"], 1), fmt(rec["roof_reverse_fraction_z33_5"], 2)]
                    + [fmt(rec[f"U_2m_at_{xs}H"], 2) for xs in (1, 2, 4, 8)])
    rows.append(["experiment / literature", fmt(LITERATURE["A"]["wake_experiment"], 2), "", "",
                 f"roof X_R {LITERATURE['A']['roof_experiment']}b", "", "", "", ""])
    print(table(rows, ["model", "X_F/b (2 m)", "X_F/b (16 m)", "front rev m", "roof rev (z=33.5)",
                       "U/U_H 1H", "2H", "4H", "8H"]))
    _plot_centreline(planes, nz, nx)
    _plot_planes(planes, ny, nx, ref)

    # k comparison
    print("\n## Turbulence: k/U_H^2 on the 2 m plane and centre plane, mean over regions\n")
    rows = []
    report["k_planes"] = {}
    for name, pl in planes.items():
        kk = pl["plane_2"]["k"].reshape(ny, nx)
        regs = {"upwind": (xx < -20) & (xx > -60) & (np.abs(yy) < 20),
                "side": (np.abs(xx) <= 8) & (np.abs(yy) > 10) & (np.abs(yy) < 24),
                "near wake": (xx > 10) & (xx < 72) & (np.abs(yy) < 12),
                "far wake": (xx > 100) & (xx < 250) & (np.abs(yy) < 12)}
        rec = {g: float(np.nanmean(kk[m])) for g, m in regs.items()}
        report["k_planes"][name] = rec
        rows.append([name] + [fmt(rec[g], 4) for g in regs])
    print(table(rows, ["model", "upwind", "side", "near wake", "far wake"]))

    # Approach-flow k profile 90 m upstream (centre plane), against the tunnel table
    from aij import tables
    tab = tables.load_inflow_ab("A")
    zs = (1.5, 5.5, 10.5, 20.5, 40.5, 60.5, 90.5)
    i90 = int(np.argmin(np.abs(PLANE_X + 90)))
    print("\n## Approach-flow k/U_H^2 at x = -90 m, y = 0 (centre plane)\n")
    rows = [["AIJ inflow table"] + [fmt(float(np.interp(np.log(z), np.log(tab.heights), tab.k)) / U_H ** 2, 3)
                                    for z in zs]]
    report["approach_k"] = {}
    for name, pl in planes.items():
        kc = pl["centre"]["k"].reshape(nz, nx)[:, i90]
        vals = [float(np.interp(z, CENTRE_Z, kc)) for z in zs]
        report["approach_k"][name] = dict(zip([f"{z:g}" for z in zs], vals))
        rows.append([name] + [fmt(v, 3) for v in vals])
    print(table(rows, ["model"] + [f"z={z:g}" for z in zs]))

    # k at the AIJ points by height
    print("\n## k/U_H^2 at the AIJ points by height: MAE (bias)\n")
    bands_z = {"z<=2": pts[:, 2] <= 2.01, "2<z<=16": (pts[:, 2] > 2.01) & (pts[:, 2] <= 16),
               "z>16": pts[:, 2] > 16}
    rows = [["measured mean"] + [fmt(float(meas["k"][m].mean()), 4) for m in bands_z.values()]]
    report["k_by_height"] = {}
    for name, v in sims.items():
        rec = {b: dict(mae=float(np.nanmean(np.abs(v["k"][m] - meas["k"][m]))),
                       bias=float(np.nanmean(v["k"][m] - meas["k"][m]))) for b, m in bands_z.items()}
        report["k_by_height"][name] = rec
        rows.append([name] + [f"{rec[b]['mae']:.4f} ({rec[b]['bias']:+.4f})" for b in bands_z])
    print(table(rows, ["model"] + [f"{b} (n={int(m.sum())})" for b, m in bands_z.items()]))

    # Where dtcc-qes lies outside the RANS band (mesh GCI of RKE + RKE..SST spread at L067)
    print("\n## AIJ points: the RANS band (RKE/SST L067 envelope widened by the RKE GCI)\n")
    rke = {lv: sims[f"OF realizableKE {lv}"]["K"] for lv in LEVELS}
    _, g, _ = gci(rke["L067"], rke["L1"], rke["L2"])
    lo = np.minimum(rke["L067"], sims["OF kOmegaSST L067"]["K"]) - g
    hi = np.maximum(rke["L067"], sims["OF kOmegaSST L067"]["K"]) + g
    inside = (meas["K"] >= lo) & (meas["K"] <= hi)
    report["band"] = dict(measured_inside=float(inside.mean()))
    rows = [["measured", fmt(float(inside.mean()), 2), "", "", "", "", ""]]
    for tag in ("qes_r2_d270", "qes_r2_d270_wake3"):
        if tag not in sims:
            continue
        q = sims[tag]["K"]
        out = (q < lo) | (q > hi)
        closer = np.abs(q - meas["K"]) < np.abs(rke["L067"] - meas["K"])
        rec = dict(outside=float(out.mean()), closer_than_rans_when_outside=float(closer[out].mean()),
                   outside_by_region={r: float(out[strata["region"] == r].mean())
                                      for r in ("upwind", "roof", "side", "wake")})
        report["band"][tag] = rec
        rows.append([tag, fmt(1 - rec["outside"], 2), fmt(rec["closer_than_rans_when_outside"], 2)]
                    + [fmt(rec["outside_by_region"][r], 2) for r in ("upwind", "roof", "side", "wake")])
    print(table(rows, ["model", "inside band", "closer than RKE (outside pts)", "outside: upwind", "roof", "side",
                       "wake"]))

    # Point detail upwind and over the roof
    print("\n## AIJ points upwind and above the roof: U/U_H (K for wake3)\n")
    rows = []
    for i in np.flatnonzero(np.isin(strata["region"], ("upwind", "roof")) & (data.section == "vertical")):
        rows.append([strata["region"][i], "%g, %g, %g" % tuple(pts[i]), fmt(meas["U"][i], 2), fmt(meas["K"][i], 2),
                     fmt(sims["OF realizableKE L067"]["U"][i], 2), fmt(sims["OF kOmegaSST L067"]["U"][i], 2),
                     fmt(sims["qes_r2_d270"]["U"][i], 2) if "qes_r2_d270" in sims else "-",
                     fmt(sims["qes_r2_d270"]["K"][i], 2) if "qes_r2_d270" in sims else "-"])
    print(table(rows, ["region", "x, y, z", "meas U", "meas K", "RKE U", "SST U", "QES U", "QES K"]))

    # Areas on the 2 m plane
    print("\n## Areas on the 2 m plane, 0 deg (m^2, outside the building)\n")
    outside_b = ~((np.abs(xx) <= 8) & (np.abs(yy) <= 8))
    off_wall = (np.abs(xx) > 9) | (np.abs(yy) > 9)
    rows = []
    report["areas"] = {}
    for name, pl in planes.items():
        K = pl["plane_2"]["K"].reshape(ny, nx)
        rec = dict(K_lt_0_3=float(np.sum(outside_b & (K < 0.3))), K_lt_0_5=float(np.sum(outside_b & (K < 0.5))),
                   K_gt_0_75=float(np.sum(outside_b & (K > 0.75))),
                   max_K_off_wall=float(np.nanmax(np.where(outside_b & off_wall, K, np.nan))))
        report["areas"][name] = rec
        rows.append([name, f"{rec['K_lt_0_3']:.0f}", f"{rec['K_lt_0_5']:.0f}", f"{rec['K_gt_0_75']:.0f}",
                     fmt(rec["max_K_off_wall"], 2)])
    print(table(rows, ["model", "K<0.3", "K<0.5", "K>0.75", "max K >=1 m from wall"]))

    # Where the SST runs wobble
    print("\n## Iterative unsteadiness: cells with sqrt(tr UPrime2Mean) > 0.02 U_H\n")
    rows = []
    report["unsteady_cells"] = {}
    for case in ("02_case_a_0deg_mesh", "03_case_a_0deg_sst", "04_case_a_45deg"):
        for r in all_runs(case):
            up = np.asarray(r.npz["UPrime2Mean"], dtype=np.float64)
            c = np.asarray(r.npz["C"])
            a = np.sqrt(np.maximum(up[:, 0] + up[:, 3] + up[:, 5], 0)) / U_H
            big = a > 0.02
            rec = dict(n=int(big.sum()), max=float(a.max()),
                       x=[float(c[big, 0].min()), float(c[big, 0].max())] if big.any() else None,
                       z_max=float(c[big, 2].max()) if big.any() else None)
            report["unsteady_cells"][f"{case} {r.name}"] = rec
            rows.append([case[:2], r.name, rec["n"], f"{rec['max']:.1e}", "-" if rec["x"] is None else
                         "%.0f..%.0f" % tuple(rec["x"]), "-" if rec["z_max"] is None else f"{rec['z_max']:.1f}"])
    print(table(rows, ["case", "run", "cells", "max (all cells)", "x range", "z max"]))

    # 45 degrees -------------------------------------------------------------------------------------------
    print("\n## 45 degrees: 2 m plane, |U|/U_H\n")
    report["deg45"] = {}
    rows = []
    of45 = {r.level: r for r in all_runs("04_case_a_45deg")}
    p2 = cp["plane_2"]
    ref45 = fields_from(of45["L1"].sample(p2, "UMean"), of45["L1"].sample(p2, "kMean"))
    K45 = {"OF RKE L1": ref45["K"], "OF RKE L2": fields_from(of45["L2"].sample(p2, "UMean"),
                                                              of45["L2"].sample(p2, "kMean"))["K"]}
    for tag in ("qes_r2_d225", "qes_r1_d225"):
        loaded = qes_load(tag)
        if loaded:
            z, meta = loaded
            K45[tag] = fields_from(z["plane_2_velocity"], z["plane_2_k"], meta["reference_speed"])["K"]
    # inlet K at 2 m for the OpenFOAM inflow is the AIJ profile value
    for name, K in K45.items():
        Kg = K.reshape(ny, nx)
        near = (np.abs(xx) < 40) & (np.abs(yy) < 40) & ~((np.abs(xx) <= 8) & (np.abs(yy) <= 8))
        imax = np.nanargmax(np.where(near, Kg, -1))
        d = Kg - ref45["K"].reshape(ny, nx)
        dom = near & np.isfinite(d) & (yy < 96) & (xx < 96)
        rec = dict(max_K=float(Kg.flat[imax]), at=[float(xx.flat[imax]), float(yy.flat[imax])],
                   area_K_gt_0_8=float(np.sum(near & (Kg > 0.8))),
                   mae_vs_L1=float(np.nanmean(np.abs(d[dom]))), bias_vs_L1=float(np.nanmean(d[dom])))
        report["deg45"][name] = rec
        rows.append([name, fmt(rec["max_K"]), str(rec["at"]), f"{rec['area_K_gt_0_8']:.0f}", fmt(rec["mae_vs_L1"]),
                     f"{rec['bias_vs_L1']:+.3f}"])
    print(table(rows, ["model", "max K (2 m, within 40 m)", "at (x, y)", "area K>0.8 m^2", "MAE vs OF L1",
                       "bias"]))
    _plot_45(K45, ny, nx)

    (OUT / "report.json").write_text(json.dumps(jsonable(report), indent=1))
    print(f"\nwritten {OUT / 'report.json'} and figures in {FIG}")


# ---------------------------------------------------------------------------------------------------------
# Figures

def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _plot_empty(emp, inlet_name, build_name):
    plt = _plt()
    fig, axes = plt.subplots(1, 2, figsize=(10, 5), sharey=True)
    for name, prof in emp.items():
        if not name.endswith("L1"):
            continue
        for ax, q in zip(axes, ("U", "k")):
            ls = "-" if "realizable" in name else "--"
            col = "C0" if name.startswith("aij") else "C1"
            ax.plot(prof[build_name][q], prof[build_name]["z"], ls, color=col, label=f"{name} at x=0")
    for ax, q in zip(axes, ("U", "k")):
        p = emp["aij_a_realizableKE_L1"][inlet_name]
        ax.plot(p[q], p["z"], "k:", label="inlet (AIJ)")
        p = emp["log_realizableKE_L1"][inlet_name]
        ax.plot(p[q], p["z"], ":", color="grey", label="inlet (log)")
        ax.set_yscale("log")
        ax.set_ylim(0.5, 150)
        ax.set_xlabel({"U": "U [m/s]", "k": "k [m²/s²]"}[q])
    axes[0].set_ylabel("z [m]")
    axes[1].legend(fontsize=7)
    fig.suptitle("Empty domain: inlet and building position (L1)")
    fig.tight_layout()
    fig.savefig(FIG / "empty_domain_profiles.png", dpi=120)
    plt.close(fig)


def _plot_centreline(planes, nz, nx):
    plt = _plt()
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    for name, pl in planes.items():
        Uc = pl["centre"]["U"].reshape(nz, nx)
        for ax, z in zip(axes, (2.0, 16.0)):
            u = np.array([np.interp(z, CENTRE_Z, Uc[:, i]) for i in range(nx)])
            ls = "-" if name.startswith("OF") else "--"
            ax.plot(PLANE_X / H, u, ls, label=name, lw=1.2)
    data, meas, _, _ = measured()
    vert = (data.section == "vertical") & (np.abs(data.xyz[:, 1]) < 0.1)
    for ax, z in zip(axes, (2.0, 16.0)):
        m = vert & np.isclose(data.xyz[:, 2], z)
        ax.plot(data.xyz[m, 0] / H, meas["U"][m], "ko", label="AIJ measured")
        ax.axhline(0, color="grey", lw=0.5)
        ax.axvspan(-0.25, 0.25, color="lightgrey")
        ax.set_ylabel(f"U/U_H at z = {z:g} m")
        ax.set_xlim(-3, 8)
    axes[0].legend(fontsize=7, ncol=2)
    axes[1].set_xlabel("x/H")
    fig.tight_layout()
    fig.savefig(FIG / "centreline_U.png", dpi=120)
    plt.close(fig)


def _plot_planes(planes, ny, nx, ref):
    plt = _plt()
    names = [n for n in (ref, "OF kOmegaSST L067", "OF realizableKE L2", "qes_r2_d270", "qes_r1_d270",
                         "qes_r2_d270_wake3") if n in planes]
    fig, axes = plt.subplots(len(names), 2, figsize=(13, 2.6 * len(names)))
    for row, name in enumerate(names):
        K = planes[name]["plane_2"]["K"].reshape(ny, nx)
        im = axes[row, 0].pcolormesh(PLANE_X, PLANE_Y, K, vmin=0, vmax=1.0, cmap="viridis", shading="auto")
        axes[row, 0].set_title(f"{name}: |U|/U_H at 2 m", fontsize=8)
        d = K - planes[ref]["plane_2"]["K"].reshape(ny, nx)
        im2 = axes[row, 1].pcolormesh(PLANE_X, PLANE_Y, d, vmin=-0.3, vmax=0.3, cmap="RdBu_r", shading="auto")
        axes[row, 1].set_title(f"{name} minus {ref}", fontsize=8)
        for ax in axes[row]:
            ax.set_aspect("equal")
            ax.set_xlim(-60, 200)
            ax.set_ylim(-60, 60)
            ax.add_patch(plt.Rectangle((-8, -8), 16, 16, color="k"))
    fig.colorbar(im, ax=axes[:, 0], shrink=0.6)
    fig.colorbar(im2, ax=axes[:, 1], shrink=0.6)
    fig.savefig(FIG / "plane_2m_K.png", dpi=110)
    plt.close(fig)


def _plot_45(K45, ny, nx):
    plt = _plt()
    fig, axes = plt.subplots(1, len(K45), figsize=(4.5 * len(K45), 4.2))
    for ax, (name, K) in zip(axes, K45.items()):
        im = ax.pcolormesh(PLANE_X, PLANE_Y, K.reshape(ny, nx), vmin=0, vmax=1.0, cmap="viridis", shading="auto")
        ax.set_title(f"{name} (45°): |U|/U_H at 2 m", fontsize=8)
        ax.set_aspect("equal")
        ax.set_xlim(-60, 120)
        ax.set_ylim(-60, 100)
        ax.add_patch(plt.Rectangle((-8, -8), 16, 16, color="k"))
    fig.colorbar(im, ax=axes, shrink=0.7)
    fig.savefig(FIG / "plane_2m_K_45deg.png", dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    main()
