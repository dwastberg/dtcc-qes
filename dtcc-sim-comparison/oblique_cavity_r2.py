"""Phase R2 of OBLIQUE_CAVITY_PLAN.md rev 3: development consistency check of lee_cavity=reflected_gated_v1.

    .venv/bin/python dtcc-sim-comparison/oblique_cavity_r2.py

Not evidence: the gate was chosen on these cases. A mechanical check that the gate acts as declared after
the solve. Arms: phase 2's cached legacy and reflected_v1 fields (output/oblique-cavity/phase2; R1 showed
reflected_v1 is bitwise unchanged and compare_native_builds that legacy is), plus reflected_gated_v1, solved
here and cached in output/oblique-cavity/r2/{case}.npz. Both canyon settings. Mask, strata, metrics, mesh
pairing and the robust rule are phase 2's (oblique_cavity_phase2.py), unchanged.

How the plan's expectations are applied (declared here, before the first run of this script, 2026-12-21):

- E1 weak stratum: in every mesh-paired case with weak points, reflected_gated_v1 is not robustly different
  from legacy in any of phase 2's six metrics (median, p90, off30, reversed, along and cross agreement),
  pooled over plane heights. "Robustly different" is phase 2's robust rule without the sign: the same sign
  on both meshes and |difference| >= 2 (deg or pp) on the finer mesh.
- E2 clean stratum: likewise, reflected_gated_v1 is not robustly different from reflected_v1, per case.
- E3 control: street 0 deg, reflected_gated_v1 equals legacy exactly (sampled planes and flags), both canyons.
- E4 strata: the section 4 tolerance (WEAK_TOL = 0.01 deg) moves no development point: the stratum codes
  with and without it are identical in every case.
- Flags: reflected_gated_v1's flags equal legacy's in every case.
- The taller-neighbour stratum is reported against both arms, as information; the gate does not target it.
- Phase 2's four development conditions are reported for reflected_gated_v1 against legacy, as information,
  with phase 2's code paths (benefit in >= 2/3 of mesh-paired cases, etc.).

An expectation that fails is reported and diagnosed. The boundary and the tolerance are not changed.
Output: output/oblique-cavity/r2/{gains.csv, scores.csv, pooled.csv, checks.txt}.
"""

import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import oblique_cavity_phase2 as p2  # noqa: E402
import reference_check as ref  # noqa: E402
from case import ROOT  # noqa: E402

OUT = ROOT / "output" / "oblique-cavity" / "r2"
GATED = "reflected_gated_v1"
ARMS = ("legacy", "reflected_v1", GATED)
# (population, base arm, candidate arm, role): which pairs are compared, and why.
PAIRS = (("weak", "legacy", GATED, "E1"), ("clean", "reflected_v1", GATED, "E2"),
         ("taller", "legacy", GATED, "info"), ("taller", "reflected_v1", GATED, "info"))


def gated_fields(name, case, lay):
    OUT.mkdir(parents=True, exist_ok=True)
    cache = OUT / f"{name}.npz"
    wanted = [f"{c}_{GATED}" for c in p2.CANYONS]
    if cache.is_file():
        data = dict(np.load(cache))
        if all(w in data for w in wanted):
            return data
    data, solves = {}, {}
    for canyon in p2.CANYONS:
        plane, flags, diag = p2.solve(case, lay, canyon, GATED)
        data[f"{canyon}_{GATED}"] = plane
        data[f"flag_{canyon}_{GATED}"] = flags
        solves[canyon] = diag
        print(name, canyon, GATED, diag, flush=True)
    data["solves"] = np.array(json.dumps(solves))
    np.savez_compressed(cache, **data)
    return data


def fields(name, case, lay):
    data = dict(np.load(p2.OUT / f"{name}.npz"))
    data.update(gated_fields(name, case, lay))
    return data


def strata_without_tolerance(case, lay, flags):
    keep = p2.WEAK_TOL
    p2.WEAK_TOL = 0.0
    try:
        return p2.strata(case, lay, flags)[0]
    finally:
        p2.WEAK_TOL = keep


def different(coarse, fine):
    return bool(np.isfinite(coarse) and np.isfinite(fine) and np.sign(coarse) == np.sign(fine) != 0
                and abs(fine) >= p2.FLOOR)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    every = ref.cases(json.loads((ROOT / "output" / "case.json").read_text()))
    checks, scores, gains, pool = [], [], [], {}

    case = every[p2.CONTROL]
    lay = ref.layout(case)
    data = fields(p2.CONTROL, case, lay)
    for canyon in p2.CANYONS:
        a, b = data[f"{canyon}_legacy"], data[f"{canyon}_{GATED}"]
        same = np.array_equal(a, b, equal_nan=True) and np.array_equal(data[f"flag_{canyon}_legacy"],
                                                                       data[f"flag_{canyon}_{GATED}"])
        checks.append(f"E3 control {p2.CONTROL} {canyon}: gated == legacy exactly: {same} "
                      f"(max |diff| {float(np.nanmax(np.abs(a - b))):.3g} m/s)")

    for name in p2.CASES:
        case = every[name]
        lay = ref.layout(case)
        meshes = ref.sim_samples(ref.REFERENCE / name, case, lay)
        sizes = list(meshes)
        assert len(sizes) >= 2, name  # all seven are mesh-paired since phase 0d
        roles = dict(zip(sizes[-2:], ("coarse", "fine")))
        data = fields(name, case, lay)
        for canyon in p2.CANYONS:
            flags = data[f"flag_{canyon}_legacy"]
            flags_ok = all(np.array_equal(flags, data[f"flag_{canyon}_{arm}"]) for arm in ARMS[1:])
            code, n, t = p2.strata(case, lay, flags)
            moved = int((code != strata_without_tolerance(case, lay, flags)).sum())
            checks.append(f"E4 {name} {canyon}: points moved by the tolerance {moved}; flags equal {flags_ok}")
            q = {arm: data[f"{canyon}_{arm}"] for arm in ARMS}
            per = {}
            for size, role in roles.items():
                sim = meshes[size]["plane"]
                pops = p2.masks(case, lay, sim, code, flags)
                for pop, use in pops.items():
                    finite = use & np.all([np.isfinite(v).all(-1) for v in q.values()], axis=0)
                    for arm in ARMS:
                        row = p2.metrics(q[arm], sim, finite, lay["tangent"], lay["normal"])
                        per[(role, pop, arm)] = row
                        scores.append(dict(case=name, canyon=canyon, mesh=ref.rc.mesh_label(size), role=role,
                                           population=pop, lee=arm, **row))
                    pool.setdefault((canyon, role, pop), []).append(
                        (q["legacy"][finite], q[GATED][finite], sim[finite]))
            # Phase 2's condition rows (gated against legacy), and the R2 pairs.
            for pop in p2.POPULATIONS:
                for metric in p2.METRICS:
                    g = {role: p2.gain(metric, per.get((role, pop, "legacy"), {}), per.get((role, pop, GATED), {}))
                         for role in ("coarse", "fine")}
                    ok = p2.robust(g["coarse"], g["fine"])
                    gains.append(dict(case=name, canyon=canyon, paired=True, population=pop, height_m="pooled",
                                      metric=metric, base="legacy", candidate=GATED, check="phase2",
                                      n_fine=per.get(("fine", pop, "legacy"), {}).get("n", 0),
                                      gain_coarse=g["coarse"], gain_fine=g["fine"], robust=ok,
                                      outcome=("better" if g["fine"] > 0 else "worse") if ok else "unresolved"))
            for pop, base, cand, label in PAIRS:
                for metric in p2.METRICS:
                    g = {role: p2.gain(metric, per.get((role, pop, base), {}), per.get((role, pop, cand), {}))
                         for role in ("coarse", "fine")}
                    diff = different(g["coarse"], g["fine"])
                    n_fine = per.get(("fine", pop, base), {}).get("n", 0)
                    gains.append(dict(case=name, canyon=canyon, paired=True, population=pop, height_m="pooled",
                                      metric=metric, base=base, candidate=cand, check=label, n_fine=n_fine,
                                      gain_coarse=g["coarse"], gain_fine=g["fine"], robust=diff,
                                      outcome="different" if diff else "same"))

    for label, pop, base in (("E1", "weak", "legacy"), ("E2", "clean", "reflected_v1")):
        for canyon in p2.CANYONS:
            rows = [r for r in gains if r["check"] == label and r["canyon"] == canyon]
            for name in p2.CASES:
                mine = [r for r in rows if r["case"] == name]
                if not mine or mine[0]["n_fine"] < ref.MINIMUM_POINTS:
                    continue
                bad = [f"{r['metric']} {r['gain_coarse']:+.1f}/{r['gain_fine']:+.1f}" for r in mine
                       if r["outcome"] == "different"]
                med = next(r for r in mine if r["metric"] == "median_deg")
                checks.append(f"{label} {pop:5s} {canyon:14s} {name:11s} n={mine[0]['n_fine']:5d} gated vs {base}: "
                              f"median {med['gain_coarse']:+.2f}/{med['gain_fine']:+.2f}; "
                              f"{'robustly different: ' + ', '.join(bad) if bad else 'not robustly different'}")
    for canyon in p2.CANYONS:
        for base in ("legacy", "reflected_v1"):
            for name in p2.CASES:
                r = next((r for r in gains if r["check"] == "info" and r["canyon"] == canyon and r["case"] == name
                          and r["base"] == base and r["metric"] == "median_deg"), None)
                if r and r["n_fine"] >= ref.MINIMUM_POINTS:
                    checks.append(f"info taller {canyon:14s} {name:11s} n={r['n_fine']:5d} gated vs {base}: median "
                                  f"{r['gain_coarse']:+.1f}/{r['gain_fine']:+.1f} ({r['outcome']})")

    pooled = []
    for (canyon, role, pop), parts in sorted(pool.items()):
        dummy = np.array([1.0, 0.0])
        for arm, k in (("legacy", 0), (GATED, 1)):
            q = np.concatenate([p[k] for p in parts])
            sim = np.concatenate([p[2] for p in parts])
            row = p2.metrics(q, sim, np.ones(len(sim), bool), dummy, dummy[::-1])
            row.pop("along_agree_pct", None), row.pop("cross_agree_pct", None)
            # p2.verdict reads the candidate under the name reflected_v1.
            pooled.append(dict(canyon=canyon, role=role, population=pop,
                               lee="reflected_v1" if arm == GATED else arm, arm=arm, **row))
    p2.write(OUT / "scores.csv", scores)
    p2.write(OUT / "gains.csv", gains)
    p2.write(OUT / "pooled.csv", pooled)
    text = "\n".join(checks)
    print(text)
    # Phase 2's four conditions, gated against legacy (information). In p2.verdict's text "reflected" means
    # reflected_gated_v1 here. Its file output is redirected to r2/.
    keep = p2.OUT
    p2.OUT = OUT
    try:
        print("\nPhase 2 conditions, reflected_gated_v1 against legacy (information; 'reflected' = gated):")
        p2.verdict([r for r in gains if r["check"] == "phase2"], pooled, [])
    finally:
        p2.OUT = keep
    (OUT / "checks.txt").write_text(text + "\n")


if __name__ == "__main__":
    main()
