"""Diagnose the Case D 45° excess of the signed tangent (docs/CASE_D45_EXCESS_DIAGNOSIS.md).

    .venv/bin/python dtcc-sim-comparison/case_d45_excess.py

Reads the phase 3 records (output/package-gate/runs; run package_gate.py campaign first) and the
AIJ tables. Explanation only: nothing here selects a model or a constant. Writes
output/case-d45-excess/summary.json and prints the tables.

1. The 8 phase 2 probes against the other 58, per angle (instrument view).
2. The simulated velocity at the 8 probes at 45°: along-street u, cross-street v, w, |U|, H(|U|).
3. The thermistor operator's floor: the constant against the local thermistor² − vector² at the
   33 split-fibre points (0°), and the measured mean speed at the narrow-street probes.
4. The 8 probes, the D row and the development benefit under three views of the thermistor rows:
   H(|U|) with the constant floor (the declared gate), raw mean-vector K, and √(|U|² + 2k).
5. The along-street speed the Wang / Maison (2022a) profile gives in these streets, per angle, with
   no adjustment (U_H = the approach flow at the reference cell).
"""

import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "output" / "case-d45-excess"
PROBES = (1, 2, 3, 4, 75, 76, 77, 78)
DEVELOPMENT = ("D-thermistor-K", "E-before-thermistor-K", "E-after-thermistor-K")
KAPPA = 0.41
STREET = dict(height=10.0, width=10.0)  # the x-running streets between block rows (m)
Z_PROBE, Z_REFERENCE = 2.0, 11.0  # probe height; QES reference cell centre on the 2 m grid (m)


def hit(s, m):
    return np.abs(s - m) <= np.maximum(0.25 * np.abs(m), 0.05)


def mw_factor(z, height, width, phi, z0):
    """Maison et al. (2022a) eq. 18-28: U(z) / U_H,phi, with U(z0) = 0 and U(H) = 1."""
    from scipy.special import i0, k0
    ar = height / width
    f = abs(math.cos(2 * math.radians(phi))) ** 3 if phi <= 45 else 0.0
    if f < 1e-12:
        return math.log(z / z0) / math.log(height / z0)
    lc = 0.5 * width
    s_h = lc / (lc + KAPPA * height)
    alpha = 0.31 * (1 - math.exp(-1.6 * ar)) * f * ar / (KAPPA * s_h)
    g = lambda zz: 2 * math.sqrt(alpha * zz / height)
    c1 = 1 / (i0(g(height)) - i0(g(z0)) * k0(g(height)) / k0(g(z0)))
    c2 = -c1 * i0(g(z0)) / k0(g(z0))
    return c1 * i0(g(z)) + c2 * k0(g(z))


def main():
    sys.path.insert(0, str(HERE))
    import package_gate as pg
    pg.setup()
    from aij import compare, gates, inflow, metrics, runner, tables

    fingerprint = runner.fingerprint()
    summary = {}
    for resolution in pg.RESOLUTIONS:
        records = {arm: pg.load(resolution, arm, fingerprint) for arm in ("production", "signed", "package")}
        rows = {arm: pg.rows(r) for arm, r in records.items()}
        base = rows["production"]["D-thermistor-K"]
        ids = list(np.asarray(base.ids))
        idx = [ids.index(p) for p in PROBES]
        rest = [i for i in range(len(ids)) if i not in idx]
        part = summary.setdefault(f"{resolution:g} m", {})

        # 1. per angle, instrument view
        angles = []
        views = {arm: gates.instrument_view(rows[arm]["D-thermistor-K"]) for arm in rows}
        for j, label in enumerate(base.labels):
            m = views["production"].measured[:, j]
            entry = dict(angle=label, measured_8=float(np.mean(m[idx])))
            for arm, v in views.items():
                s = v.simulated[:, j]
                entry[f"{arm}_8"] = float(np.mean(s[idx]) / np.mean(m[idx]))
                entry[f"{arm}_58"] = float(np.nanmean(s[rest]) / np.nanmean(m[rest]))
            angles.append(entry)
        part["angles"] = angles

        # 2. velocity at 45°
        velocity = {}
        for arm, group in records.items():
            record = group["D", "-", "45 deg."]
            probes = record["probes"]
            if list(probes["ids"][:len(ids)]) != [int(i) for i in ids]:
                raise ValueError("Unexpected probe order")
            v = np.array(probes["velocity"], float)[idx] / record["profile"]["reference_speed"]
            speed = np.linalg.norm(v, axis=1)
            floor = compare.thermistor_operator()["floor"]
            velocity[arm] = dict(u=float(v[:, 0].mean()), v=float(v[:, 1].mean()), w=float(v[:, 2].mean()),
                                 speed=float(speed.mean()), instrument=float(np.sqrt(speed ** 2 + floor).mean()))
        part["velocity_45"] = velocity

        # 4. views
        view_fns = {"instrument (declared)": gates.instrument_view, "raw K": lambda r: r}
        part["views"] = {}
        for name, fn in view_fns.items():
            entry = {}
            for arm in rows:
                c = fn(rows[arm]["D-thermistor-K"])
                s, m = c.simulated[:, 2], c.measured[:, 2]
                entry[f"{arm}_hits_8"] = int(hit(s[idx], m[idx]).sum())
                entry[f"{arm}_mean_8"] = float(np.mean(s[idx]))
            for arm in ("package", "signed"):
                b = gates.benefit([(fn(rows["production"][n]), fn(rows[arm][n])) for n in DEVELOPMENT])
                entry[f"{arm}_benefit"] = dict(dq=b["q"].point, low=b["q"].low, high=b["q"].high,
                                               dbias=b["abs_bias"].point, passes=b["passes"])
                d = gates.paired_changes(fn(rows["production"]["D-thermistor-K"]), fn(rows[arm]["D-thermistor-K"]))
                entry[f"{arm}_D_row"] = {k: dict(point=c.point, low=c.low, high=c.high) for k, c in d.items()}
            part["views"][name] = entry
        entry = {}
        for arm in rows:
            c = rows[arm]["D-thermistor-K_scalar"]
            s, m = c.simulated[:, 2], c.measured[:, 2]
            entry[f"{arm}_hits_8"] = int(hit(s[idx], m[idx]).sum())
            entry[f"{arm}_mean_8"] = float(np.mean(s[idx]))
        for arm in ("package", "signed"):
            b = gates.benefit([(rows["production"][n + "_scalar"], rows[arm][n + "_scalar"]) for n in DEVELOPMENT])
            entry[f"{arm}_benefit"] = dict(dq=b["q"].point, low=b["q"].low, high=b["q"].high,
                                           dbias=b["abs_bias"].point, passes=b["passes"])
        part["views"]["sqrt(|U|^2 + 2k)"] = entry

    # 3. the operator's floor
    exp_s, exp_t = tables.load_exp_s(), tables.load_exp_t()
    both = exp_s.measured & np.isfinite(exp_t.values[:, 0])
    local = exp_t.values[both, 0] ** 2 - exp_s.speed_ratio[both] ** 2
    point_ids = [int(i) for i in np.asarray(exp_s.ids)[both]]
    summary["floor"] = dict(
        constant=compare.thermistor_operator()["floor"], local_min=float(local.min()),
        local_median=float(np.median(local)), local_max=float(local.max()),
        at_probes={p: dict(local=float(local[point_ids.index(p)]), vector=float(exp_s.speed_ratio[both][point_ids.index(p)]),
                           thermistor=float(exp_t.values[both, 0][point_ids.index(p)]))
                   for p in PROBES if p in point_ids})

    # 5. the literature profile in these streets
    profile = inflow.measured_profile(tables.load_inflow_d(), 0.0)
    reference = inflow.reference_speed(profile)
    u_ref = inflow.reference_speed(profile, Z_REFERENCE) / reference
    summary["approach"] = dict(k_2m=inflow.reference_speed(profile, Z_PROBE) / reference, k_ref=u_ref)
    summary["wang_maison"] = {
        str(phi): u_ref * math.cos(math.radians(phi)) * mw_factor(Z_PROBE, STREET["height"], STREET["width"], phi, 0.001)
        for phi in (0.0, 22.5, 45.0)}

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
