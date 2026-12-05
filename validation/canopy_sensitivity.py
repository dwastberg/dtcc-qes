"""In-canopy background sensitivity on the development cases D and E (CASE_D_PLAN.md, section 9).

    python validation/canopy_sensitivity.py [--solve] [--output-root DIR]

Arms: the measured approach profile (control); the runner's "canopy" inflow (shifted log below z_b) with
z_b/H in {1.8, 2.5} and z0_u/H in {0.05, 0.1}; "canopy_exp" (U_a(H) exp(a (z/H - 1)) below H, a = 9.6 lambda_f
for the wind direction); each with and without tall_buildings=1. H is the area-weighted mean building height
within 200 m of the probes' centre, lambda_f the frontal area index there. 2 m fast screen (D: 3 directions,
E: NE, SE, SW, NW in both states). Every arm is reported; none is gated here.
"""

import argparse
from pathlib import Path

import numpy as np

import run_full_validation as full
from aij import campaigns, cityutil, compare, runner
from aij.conventions import D_ANGLES
from aij.execution import execute

RADIUS = 200.0
F1 = [(zb, z0) for zb in (1.8, 2.5) for z0 in (0.05, 0.1)]
MACDONALD = 9.6  # a = 9.6 lambda_f (Macdonald 2000, cube arrays, lambda_f < 0.3)
BASE = {"wake": 2, "wake_blend": 0.0}


def geometry(spec):
    """(H, lambda_f) within RADIUS of the probes' centre for the spec's wind direction."""
    args = runner.inputs(spec)
    rows = cityutil.footprints(args["city"])
    centre = np.asarray(args["probes"].xyz)[:, :2].mean(0)
    flow = np.radians(270.0 - spec.direction)
    across = np.array([-np.sin(flow), np.cos(flow)])
    area = height_area = frontal = 0.0
    for _, polygon, height in rows:
        if np.hypot(polygon.centroid.x - centre[0], polygon.centroid.y - centre[1]) > RADIUS:
            continue
        corners = np.asarray(polygon.exterior.coords)[:, :2] @ across
        area += polygon.area
        height_area += polygon.area * height
        frontal += height * (corners.max() - corners.min())
    return height_area / area, frontal / (np.pi * RADIUS ** 2)


def cases():
    """(build, key) per configuration: build(**options) makes the RunSpec."""
    out = [((lambda a: lambda **o: campaigns.case_d(a, **o))(a), None) for a in D_ANGLES]
    out += [((lambda l, st: lambda **o: campaigns.case_e(l, st, **o))(label, state), None)
            for state in ("before", "after") for label in full.FAST_E_LABELS]
    return [build for build, _ in out]


def arms():
    out = {"control": lambda h, lf: {}}
    for zb, z0 in F1:
        out[f"log-zb{zb:g}-z0{z0:g}"] = lambda h, lf, zb=zb, z0=z0: dict(
            inflow="canopy", blending_height=zb * h, canopy_roughness=z0 * h)
    out["exp"] = lambda h, lf: dict(inflow="canopy_exp", blending_height=h, canopy_attenuation=MACDONALD * lf)
    return out


def plan():
    builds = cases()
    geo = [geometry(build()) for build in builds]
    out = {}
    for name, options in arms().items():
        for tall in (False, True):
            parameterizations = dict(BASE, **({"tall_buildings": 1} if tall else {}))
            out[name + ("+tall" if tall else "")] = [
                campaigns.fixed_work(build(parameterizations=parameterizations, **options(h, lf)))
                for build, (h, lf) in zip(builds, geo)]
    return out, {(b().case, b().state, b().label): g for b, g in zip(builds, geo)}


def scores(specs, directory):
    records = {(s.case, s.state, s.label): runner.load(directory / s.case, s.key) for s in specs}
    rows = {}
    for c in compare.case_d(records) + compare.case_e_comparisons(records):
        if c.instrument == "thermistor" and c.quantity in ("K", "K_operator"):
            rows[c.name] = c
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-root", type=Path, default=full.VALIDATION / "output" / "canopy")
    parser.add_argument("--solve", action="store_true")
    args = parser.parse_args()
    campaign, geo = plan()
    for key, (h, lf) in sorted(geo.items()):
        print(f"geometry {key}: H {h:.2f} m, lambda_f {lf:.3f}, a {MACDONALD * lf:.2f}")
    if args.solve:
        for name, specs in campaign.items():
            failed = execute(specs, args.output_root / name / "runs", jobs=1)
            print(f"{name}: {'failed ' + str(len(failed)) if failed else 'ok'}", flush=True)
    base = scores(campaign["control"], args.output_root / "control" / "runs")
    names = ["D-thermistor-K", "D-thermistor-K_operator", "E-before-thermistor-K", "E-after-thermistor-K"]
    print("\narm                        " + " | ".join(f"{n.replace('-thermistor', ''):>24}" for n in names) + " | V2 losses vs control")
    for name, specs in campaign.items():
        rows = scores(specs, args.output_root / name / "runs")
        cells, losses = [], []
        for n in names:
            s = rows[n].scores()
            cells.append(f"q{s['hit_rate']:.3f} R{s['r']:.3f} b{s['bias']:+.3f}")
            if name != "control":
                bad = [k for k, v in (("q", base[n].scores()["hit_rate"] - s["hit_rate"]), ("R", base[n].scores()["r"] - s["r"]),
                                      ("|bias|", abs(s["bias"]) - abs(base[n].scores()["bias"]))) if v > .01]
                losses += [f"{n.split('-')[0]}{'-' + n.split('-')[1] if n.startswith('E') else ''}:{b}" for b in bad]
        print(f"{name:26s} " + " | ".join(f"{c:>24}" for c in cells) + " | " + (", ".join(losses) or "-"))


if __name__ == "__main__":
    main()
