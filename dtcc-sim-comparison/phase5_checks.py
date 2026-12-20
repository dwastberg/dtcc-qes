"""Phase 5 mechanism checks, before any score (SKEWED_VORTEX_PLAN.md, phase 5, declared 2026-12-19).

    .venv/bin/python dtcc-sim-comparison/phase5_checks.py identity
    .venv/bin/python dtcc-sim-comparison/phase5_checks.py trace
    .venv/bin/python dtcc-sim-comparison/phase5_checks.py coverage

``identity``: the idealized street with the wind normal to it, legacy against ``street_axis_v1``:
canyon flags must be identical and the velocity equal to float rounding.

``trace``: Case D at 0°, 22.5° and 45° (2 m) with the phase 5 package. From the canyon decision trace
of the blocks around the 8 narrow-street probes: per qualified search line at the probe layer, phi, W,
H, the reference speed U_H and the written along-street speed. Checks the native profile against the
formula (scipy Bessel functions) and reports the along-street speed written at the probes against the
diagnosis (0.31, 0.40, 0.39 U_H; CASE_D45_EXCESS_DIAGNOSIS.md).

``coverage``: canyon cells per Case D, C, E direction and the demo's three gaps for all 16
directions, legacy against street_axis_v1 (flags only; set before the solve).

Writes output/phase5-checks/.
"""

import argparse
from dataclasses import replace
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "output" / "phase5-checks"
VALIDATION = ROOT / ".worktrees" / "openfoam-slope" / "validation"
CANYON = 6
PROBES = (1, 2, 3, 4, 75, 76, 77, 78)
DIAGNOSIS = {"0 deg.": 0.308, "22.5 deg.": 0.404, "45 deg.": 0.389}  # U_mw at 2 m, U_H = approach at 11 m
PACKAGE = dict(canyon_search="street_axis_v1", along_street_profile="mw_v1")
BOUND = dict(canyon_search="street_axis_v1", along_street_profile="mw_cap_v1")


def street_run(angle, parameterizations, resolution=2.0):
    from dtcc_qes import wind
    import reference_cases as rc
    from case import flat_city
    from solvers import qes_profile

    case = rc.street_case(angle)
    with wind.prepare(flat_city(case), qes_profile(case, resolution=resolution), resolution=resolution,
                      bounds=tuple(case["domain"]), terrain=case["domain"][2],
                      footprints=wind.Footprints(fallback="tallest"), height_policy="allow_estimated",
                      solver=wind.Solver(raise_on_failure=True), parameterizations=parameterizations) as model:
        result = model.run(qes_profile(case, resolution=resolution))
    if not result.diagnostics.converged:
        raise RuntimeError("Unconverged")
    return result


def identity():
    from dtcc_qes import wind
    base = wind.Parameterizations()
    out = {}
    for angle in (0.0,):
        a = street_run(angle, base)
        b = street_run(angle, replace(base, canyon_search="street_axis_v1"))
        fa, fb = np.asarray(a.cell_flags), np.asarray(b.cell_flags)
        va, vb = np.asarray(a.velocity), np.asarray(b.velocity)
        out[f"{angle:+g}"] = dict(flags_identical=bool(np.array_equal(fa, fb)), canyon_cells=int((fa == CANYON).sum()),
                                  canyon_cells_axis=int((fb == CANYON).sum()),
                                  velocity_max_abs_diff=float(np.max(np.abs(va - vb))),
                                  velocity_max=float(np.max(np.abs(va))))
        print(angle, out[f"{angle:+g}"], flush=True)
    return out


def aij_inputs(label, parameterizations=None):
    sys.path.insert(0, str(VALIDATION))
    import run_full_validation as full
    from aij import runner
    spec = next(s for s in full.specs(2.0, False, full.PRODUCT, full.PRODUCT_GRADIENT)
                if s.case == "D" and s.label == label)
    args = runner.inputs(spec)
    if parameterizations:
        run = dict(args["run"])
        run["parameterizations"] = replace(run["parameterizations"], **parameterizations)
        args = dict(args, run=run)
    return spec, args


def mw_formula(z, H, W, phi, z0):
    """Maison et al. (2022a) eq. 18-28 with scipy's Bessel functions: u(z) / (U_H |cos phi|)."""
    from scipy.special import i0, k0
    f = abs(math.cos(2 * phi)) ** 3 if phi <= math.pi / 4 else 0.0
    if f == 0:
        return math.log(z / z0) / math.log(H / z0)
    ar, lc = H / W, 0.5 * W
    s_h = lc / (lc + 0.41 * H)
    alpha = 0.31 * (1 - math.exp(-1.6 * ar)) * f * ar / (0.41 * s_h)
    g = lambda zz: 2 * math.sqrt(alpha * zz / H)
    c1 = 1 / (i0(g(H)) - i0(g(z0)) * k0(g(H)) / k0(g(z0)))
    return c1 * i0(g(z)) - c1 * i0(g(z0)) / k0(g(z0)) * k0(g(z))


def trace():
    """Trace the package at Case D around the 8 probes and check the written along-street speed."""
    from dtcc_qes import wind
    import case_d45 as cd

    z0 = wind.Parameterizations().wall_roughness
    nominal = {"0 deg.": 0.0, "22.5 deg.": 22.5, "45 deg.": 45.0}
    out = {}
    for label in DIAGNOSIS:
        spec, args = aij_inputs(label, PACKAGE)
        model = wind.prepare(args["city"], args["profile"], **args["run"])
        try:
            result = model.run(args["profile"])
            origin = np.asarray(result.origin, float)
            axes = (result.x + origin[0], result.y + origin[1], result.z + origin[2])
            ids = list(args["probes"].ids)
            xyz = np.asarray(args["probes"].xyz, float)[[ids.index(p) for p in PROBES]]
            ii, jj = (np.abs(axes[d][None, :] - xyz[:, [d]]).argmin(1) for d in (0, 1))
            layers = [int(k) for k in np.argsort(np.abs(axes[2] - xyz[0, 2]))[:2]]  # the two layers around 2 m
            observed = sorted({(int(i), int(j), k + 1) for i, j in zip(ii, jj) for k in layers})
            raw = cd.full_trace(model, len(result.metadata["buildings"]), observed)
        finally:
            model.close()
        U_H = args["reference_speed"]
        qualified, profile, rows = {}, {}, []
        for event, actor, values in zip(raw["canyon_events"], raw["canyon_actors"], raw["canyon_values"]):
            v = np.asarray(values, float)
            ray = (int(actor), int(v[0]), int(v[1]), int(v[2]))
            if event == "qualified":
                qualified[ray] = v
            elif event == "profile":
                profile[ray] = v
            elif event in ("write_u", "write_v") and ray in qualified and ray in profile:
                q, f = qualified[ray], profile[ray]
                z, H, W, phi, factor = (float(f[n]) for n in (3, 4, 5, 6, 7))
                rows.append(dict(face=event[-1], i=int(v[3]), j=int(v[4]), z=z, H=H, phi_deg=math.degrees(phi), W=W,
                                 matched=bool(f[8]), U_ref=float(q[8]) / U_H, along=abs(float(q[12])) / U_H,
                                 native=factor, formula=mw_formula(z, H, W, phi, z0)))
        found = {}
        for pid, i, j in zip(PROBES, ii, jj):
            near = [r for r in rows if (r["face"] == "u" and r["j"] == j and r["i"] in (i, i + 1))
                    or (r["face"] == "v" and r["i"] == i and r["j"] in (j, j + 1))]
            per_z = {}
            for r in near:
                per_z.setdefault(round(r["z"], 2), []).append(r)
            found[pid] = {z: dict(along=float(np.mean([r["along"] for r in rs])), phi_deg=rs[0]["phi_deg"], W=rs[0]["W"],
                                  H=rs[0]["H"], U_ref=float(np.mean([r["U_ref"] for r in rs])),
                                  expected=0.666 * math.cos(math.radians(nominal[label]))
                                  * mw_formula(z, 10.0, 10.0, math.radians(nominal[label]), z0))
                          for z, rs in sorted(per_z.items())}
        finite = [abs(r["native"] - r["formula"]) for r in rows if np.isfinite(r["native"])]
        out[label] = dict(rows=len(rows), max_native_minus_formula=max(finite, default=float("nan")), probes=found)
        print(label, "writes traced", len(rows), "max |native - formula|", out[label]["max_native_minus_formula"], flush=True)
        for pid, per_z in found.items():
            print("   ", pid, {z: {k: round(v, 3) for k, v in d.items()} for z, d in per_z.items()} or "no canyon write",
                  flush=True)
    return out


def bound():
    """Phase 5b: trace the bound at Case D. Every candidate keeps |a'| <= B and |a'| <= |a| with a's sign,
    never raises the speed of the face vector, and faces written by production's canyons are skipped.
    Reports what the bound writes at the faces of the 8 narrow-street probes."""
    from dtcc_qes import wind
    import case_d45 as cd

    out = {}
    for label in DIAGNOSIS:
        spec, args = aij_inputs(label, BOUND)
        model = wind.prepare(args["city"], args["profile"], **args["run"])
        try:
            result = model.run(args["profile"])
            origin = np.asarray(result.origin, float)
            axes = (result.x + origin[0], result.y + origin[1], result.z + origin[2])
            ids = list(args["probes"].ids)
            xyz = np.asarray(args["probes"].xyz, float)[[ids.index(p) for p in PROBES]]
            ii, jj = (np.abs(axes[d][None, :] - xyz[:, [d]]).argmin(1) for d in (0, 1))
            k2 = int(np.abs(axes[2] - xyz[0, 2]).argmin()) + 1  # native k of the 2 m layer
            raw = cd.full_trace(model, len(result.metadata["buildings"]), [(int(ii[0]), int(jj[0]), k2)])
        finally:
            model.close()
        U_H = args["reference_speed"]
        events = [np.asarray(v, float) for e, v in zip(raw["canyon_events"], raw["canyon_values"]) if e == "bound"]
        if not events:
            out[label] = dict(candidates=0)
            print(label, "no bound candidates", flush=True)
            continue
        v = np.stack(events)
        own, value, a, B, legacy, other = v[:, 5], v[:, 6], v[:, 7], v[:, 8], v[:, 9].astype(bool), v[:, 11]
        before = np.hypot(own, other)
        after = np.hypot(value, other)
        free = ~legacy
        checks = dict(
            candidates=int(len(v)), skipped_production=int(legacy.sum()),
            max_speed_rise=float(np.max(after[free] - before[free], initial=0.0)),
            capped=int(np.sum(free & (np.abs(a) > B))),
            unchanged_when_below=float(np.max(np.abs(value - own)[free & (np.abs(a) <= B)], initial=0.0)),
        )
        # The 8 probes: candidates on the two horizontal faces of the probe cell at 2 m (Python k = k2 - 1)
        probes = {}
        for pid, i, j in zip(PROBES, ii, jj):
            rows = []
            for axis, (fi, fj) in ((0, (i, j)), (0, (i + 1, j)), (1, (i, j)), (1, (i, j + 1))):
                hit = (v[:, 4] == axis) & (v[:, 12] == fi) & (v[:, 13] == fj) & (v[:, 2] == k2)
                if hit.any():
                    rows.append(dict(axis="uv"[axis], before=float(own[hit][0]) / U_H,
                                     after=float(value[hit][np.argmin(np.abs(value[hit]))]) / U_H,
                                     bound=float(B[hit].min()) / U_H, production=bool(legacy[hit].any())))
            probes[int(pid)] = rows
        out[label] = dict(checks=checks, probes=probes)
        print(label, checks, flush=True)
        for pid, rows in probes.items():
            print("   ", pid, [{k: (round(x, 3) if isinstance(x, float) else x) for k, x in r.items()} for r in rows]
                  or "no candidate", flush=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("check", choices=("identity", "trace", "coverage", "bound"))
    args = parser.parse_args()
    sys.path.insert(0, str(HERE))
    OUT.mkdir(parents=True, exist_ok=True)
    result = globals()[args.check]()
    (OUT / f"{args.check}.json").write_text(json.dumps(result, indent=1, default=str))


if __name__ == "__main__":
    main()
