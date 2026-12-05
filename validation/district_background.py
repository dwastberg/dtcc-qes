"""Density-aware district background (CASE_D_PLAN.md section 10.1) on D, E and the held-out Case C.

    python validation/district_background.py [--solve] [--output-root DIR]

Per configuration: H and lambda_f within 200 m of the probes (canopy_sensitivity.geometry), the weight
w = smoothstep((lambda_f - 0.2) / 0.1), and the inflow: the measured approach profile where w = 0, else
the "district" blend with z_b = 1.8 H and z0_u = 0.05 H. Arms: control, district, and both with
tall_buildings=1. 2 m; D at its three directions, E at the four fast directions in both states, C at all
nine height/direction configurations.

Held-out test (declared): in every C state the district arm keeps q and R of the K row within 0.01 of the
control, and the mean |bias| over the three states does not grow.
"""

import argparse
from pathlib import Path

import numpy as np

import run_full_validation as full
from aij import campaigns, compare, runner
from aij.conventions import C_ANGLES, C_STATES, D_ANGLES
from aij.execution import execute
from canopy_sensitivity import geometry

ZB, Z0 = 1.8, 0.05
LOW, HIGH = 0.2, 0.3
BASE = {"wake": 2, "wake_blend": 0.0}


def weight(lambda_f):
    t = min(max((lambda_f - LOW) / (HIGH - LOW), 0.0), 1.0)
    return t * t * (3 - 2 * t)


def builders():
    out = [(lambda a: lambda **o: campaigns.case_d(a, resolution=2.0, **o))(a) for a in D_ANGLES]
    out += [(lambda l, s: lambda **o: campaigns.case_e(l, s, resolution=2.0, **o))(label, state)
            for state in ("before", "after") for label in full.FAST_E_LABELS]
    out += [(lambda a, s: lambda **o: campaigns.case_c(a, s, resolution=2.0, **o))(angle, state)
            for state in C_STATES for angle in C_ANGLES]
    return out


def plan():
    builds = builders()
    geo = [geometry(build()) for build in builds]
    out = {}
    for district in (False, True):
        for tall in (False, True):
            parameterizations = dict(BASE, **({"tall_buildings": 1} if tall else {}))
            specs = []
            for build, (h, lf) in zip(builds, geo):
                w = weight(lf)
                options = dict(inflow="district", blending_height=ZB * h, canopy_roughness=Z0 * h,
                               district_weight=w) if district and w > 0 else {}
                specs.append(campaigns.fixed_work(build(parameterizations=parameterizations, **options)))
            out[("district" if district else "control") + ("+tall" if tall else "")] = specs
    return out, [(b(), g) for b, g in zip(builds, geo)]


def rows(specs, directory):
    records = {(s.case, s.state, s.label): runner.load(directory / s.case, s.key) for s in specs}
    out = {}
    for c in compare.case_d(records) + compare.case_e_comparisons(records) + compare.case_c(records):
        if c.instrument == "thermistor" and c.quantity in ("K", "K_operator"):
            out[c.name] = c.scores()
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-root", type=Path, default=full.VALIDATION / "output" / "district")
    parser.add_argument("--solve", action="store_true")
    args = parser.parse_args()
    campaign, geo = plan()
    for spec, (h, lf) in geo:
        print(f"geometry {spec.case} {spec.state} {spec.label}: H {h:.2f} m, lambda_f {lf:.3f}, w {weight(lf):.3f}")
    if args.solve:
        for name, specs in campaign.items():
            failed = execute(specs, args.output_root / name / "runs", jobs=1)
            print(f"{name}: {'failed ' + str(len(failed)) if failed else 'ok'}", flush=True)
    table = {name: rows(specs, args.output_root / name / "runs") for name, specs in campaign.items()}
    names = sorted(table["control"])
    print(f"\n{'comparison':30s}" + "".join(f"{arm:>26}" for arm in table))
    for n in names:
        cells = ["q{:.3f} R{:.3f} b{:+.3f}".format(s[n]["hit_rate"], s[n]["r"], s[n]["bias"]) for s in table.values()]
        print(f"{n:30s}" + "".join(f"{c:>26}" for c in cells))
    for arm, base in (("district", "control"), ("district+tall", "control+tall")):
        c_rows = [n for n in names if n.startswith("C-") and n.endswith("thermistor-K")]
        ok = all(table[base][n]["hit_rate"] - table[arm][n]["hit_rate"] <= .01 and table[base][n]["r"] - table[arm][n]["r"] <= .01
                 for n in c_rows)
        bias = (np.mean([abs(table[base][n]["bias"]) for n in c_rows]), np.mean([abs(table[arm][n]["bias"]) for n in c_rows]))
        print(f"held-out C, {arm} vs {base}: q/R within 0.01 in every state {ok}; mean |bias| {bias[0]:.3f} -> {bias[1]:.3f}"
              f" -> {'PASS' if ok and bias[1] <= bias[0] + 1e-12 else 'FAIL'}")


if __name__ == "__main__":
    main()
