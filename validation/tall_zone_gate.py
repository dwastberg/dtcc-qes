"""T1 of CASE_D_PLAN.md section 8: Case D near the tower, control (wake 2) against wake 2 + tall_buildings.

    python validation/tall_zone_gate.py --output-root OUTPUT   (with OUTPUT/control and OUTPUT/tall run caches)

Near the tower: measured thermistor probes within 0.75 H (75 m) of the tower's walls. Bias per direction of
  H(|U|)          the AIJ thermistor operator on the mean speed,
  K_scalar_wake   sqrt(|U|^2 + 2 (k_inflow (1 - D)^2 + k_w)) / U_ref with the tunnel's inflow k; for the
                  control, which has no wake fields, D = k_w = 0 with the same k_inflow.
T1 passes if, at 22.5 and 45 degrees, the absolute bias of both halves at least, and at 0 degrees neither
grows by more than 0.02.
"""

import argparse
from pathlib import Path

import numpy as np

import run_full_validation as full
from aij import compare, runner, tables

TOWER_HALF, REACH = 12.5, 75.0


def thermistor_operator(k):
    return np.sqrt(k ** 2 + compare.thermistor_operator()["floor"])


def load(root, arm, settings):
    specs = [s for s in full.specs(2., True, settings) if s.case == "D"]
    return {s.label: runner.load(root / arm / "runs" / s.case, s.key) for s in specs}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-root", type=Path, default=full.VALIDATION / "output" / "tall")
    args = parser.parse_args()
    control, tall = load(args.output_root, "control", {}), load(args.output_root, "tall", dict(tall_buildings=1))
    exp = tables.load_exp_t()
    points = tables.load_points_d()
    xy = {int(i): p[:2] for i, p in zip(points.ids, points.xyz)}
    wall = {i: max(abs(x) - TOWER_HALF, abs(y) - TOWER_HALF, 0.0) if min(abs(x), abs(y)) <= TOWER_HALF
            else np.hypot(abs(x) - TOWER_HALF, abs(y) - TOWER_HALF) for i, (x, y) in xy.items()}
    rows = []
    for d, label in enumerate(exp.labels):
        c, t = control[label]["probes"], tall[label]["probes"]
        ids_c, ids_t = [int(i) for i in c["ids"]], [int(i) for i in t["ids"]]
        assert ids_c == ids_t, "probe order differs"
        kc, kt = np.asarray(c["K"], float), np.asarray(t["K"], float)
        uref = np.nanmedian(np.asarray(t["speed"], float) / kt)
        k_in = np.asarray(t["k_inflow_table"], float) / uref ** 2
        scalar_c = np.sqrt(kc ** 2 + 2 * k_in)
        scalar_t = np.asarray(t["K_scalar_wake"], float)
        for p, pid in enumerate(ids_c):
            row = np.nonzero(exp.ids == pid)[0]
            if not len(row) or exp.mirrored[row[0], d] or not np.isfinite(exp.values[row[0], d]):
                continue
            if wall.get(pid, np.inf) > REACH:
                continue
            m = exp.values[row[0], d]
            rows.append((label, m, thermistor_operator(kc[p]), thermistor_operator(kt[p]), scalar_c[p], scalar_t[p]))
    print(f"Case D near the tower (thermistor probes within {REACH:g} m of its walls), bias = simulated - measured")
    print(f"{'direction':>10} {'n':>4} {'H(|U|) control':>15} {'H(|U|) tall':>12} {'K_scalar_wake control':>22} {'K_scalar_wake tall':>19}")
    verdict = []
    for label in exp.labels:
        r = np.array([x[1:] for x in rows if x[0] == label], float)
        if not len(r):
            continue
        m = r[:, 0]
        b = [np.mean(r[:, i] - m) for i in (1, 2, 3, 4)]
        print(f"{label:>10} {len(r):4d} {b[0]:+15.3f} {b[1]:+12.3f} {b[2]:+22.3f} {b[3]:+19.3f}")
        if label.startswith("0"):
            verdict.append(abs(b[1]) <= abs(b[0]) + .02 and abs(b[3]) <= abs(b[2]) + .02)
        else:
            verdict.append(abs(b[1]) <= .5 * abs(b[0]) and abs(b[3]) <= .5 * abs(b[2]))
    print("T1:", "PASS" if all(verdict) else "FAIL", verdict)


if __name__ == "__main__":
    main()
