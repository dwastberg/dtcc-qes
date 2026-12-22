"""Phase 3 of OBLIQUE_CAVITY_PLAN.md rev 3: held-out dtcc-sim test of lee_cavity=reflected_gated_v1.

    .venv/bin/python dtcc-sim-comparison/oblique_cavity_phase3.py

Held-out cases (phase 3a, run 2026-12-21/22, never scored against any QES variant before this script):
demo 202.5, 247.5, 337.5 (m12.5 vs m6.25) and street +37.5, +67.5 (m6.25 vs m4.4). All mesh-paired.
Arms: lee_cavity legacy / reflected_v1 / reflected_gated_v1, each on production and on the phase 3 canyon
package, solved here (phase 2's solve(), converged 1 m field after the projection) and cached in
output/oblique-cavity/phase3/{case}.npz.

Before this script, the held-out files were only checked to load, to carry their case's id and mesh size,
and to have stopped as converged. No field of them was looked at.

How the plan's rules are applied (declared here, in the script, before its first run, 2026-12-22):

- Method. Phase 2's mask, strata (section 4, with the 0.01 deg tolerance), metrics and robust rule
  (oblique_cavity_phase2.py), unchanged. Case metrics pool every plane height; per-height rows in scores.csv
  are information. Cross-case pools put each case's coarser mesh into "coarse" and its finer into "fine".
  Cavity points and strata use the canyon setting's legacy flags; all three arms' flags must be identical.
- gain(base -> candidate) is positive when the candidate is better (phase 2's sign convention). Robust: the
  same sign on both meshes (or both pools) and |gain| >= 2 deg on the finer one.
- Candidate pass, reflected_gated_v1 against legacy, each condition on each canyon setting:
  1. No overall harm: in no held-out case is the all-point p90 robustly worse.
  2. Benefit: the pooled cavity-point p90 is robustly better.
  3. Survives the solve: the pooled clean-stratum median gains >= 5 deg on the fine pool, with the same sign
     on the coarse pool (phase 2's condition 4).
  4. No stratum harm: for the weak and the taller-neighbour strata, the median direction error (the metric
     of phase 2's condition 3) is not robustly worse (a) in any held-out case with >= 100 fine-mesh points in
     that stratum and (b) in the pool. A stratum that phase 2's metrics() cannot score on a mesh (< 20
     points) has no gain there, so it cannot be robustly worse.
- Gate test, reflected_gated_v1 against reflected_v1, on the held-out weak stratum, median direction error:
  - n = fine-pool weak points. If n < 300: INCONCLUSIVE (the gate then rests on phase 2 alone).
  - Qualifying cases: those with >= 100 fine-mesh weak points. If n >= 300 but no case qualifies, the
    plan's two-part test cannot be applied: reported as INCONCLUSIVE too (declared here; the plan's text
    does not cover it, and an empty majority must not count as support).
  - GATE NOT SUPPORTED if reflected_v1 is robustly better than gated in the pool AND in more than half of
    the qualifying cases. The choice between the two settings then goes back to the user.
  - Otherwise: GATE STANDS.
  The boundary and the tolerance are not changed on these numbers.
- Information, not gating:
  - reflected_v1 against legacy, with the candidate's four conditions;
  - mechanical checks as in R2: per case, gated vs legacy on the weak stratum and gated vs reflected_v1
    on the clean stratum ("different" = robust rule without the sign, any of phase 2's six metrics);
  - stratum point counts per case and mesh; the dtcc-sim mesh change is not used.

Output: output/oblique-cavity/phase3/{scores.csv, gains.csv, pooled.csv, counts.csv, verdict.txt}.
"""

import json
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import oblique_cavity_phase2 as p2  # noqa: E402
import reference_check as ref  # noqa: E402
from case import ROOT  # noqa: E402

OUT = ROOT / "output" / "oblique-cavity" / "phase3"
HELD = ("demo-202.5", "demo-247.5", "demo-337.5", "street+37.5", "street+67.5")
GATED = "reflected_gated_v1"
ARMS = ("legacy", "reflected_v1", GATED)
STRATUM_FLOOR = 100  # fine-mesh points for a per-case stratum test (plan, phase 3, condition 4)
GATE_POOL_FLOOR = 300  # fine-pool weak points for the gate test to be read
# (label, base arm, candidate arm)
COMPARISONS = (("candidate", "legacy", GATED), ("information", "legacy", "reflected_v1"),
               ("gate", GATED, "reflected_v1"), ("mech_weak", "legacy", GATED),
               ("mech_clean", "reflected_v1", GATED))


def fields(name, case, lay):
    OUT.mkdir(parents=True, exist_ok=True)
    cache = OUT / f"{name}.npz"
    wanted = [f"{c}_{a}" for c in p2.CANYONS for a in ARMS]
    if cache.is_file():
        data = dict(np.load(cache))
        if all(w in data for w in wanted):
            return data
    data, solves = {}, {}
    for canyon in p2.CANYONS:
        for arm in ARMS:
            plane, flags, diag = p2.solve(case, lay, canyon, arm)
            data[f"{canyon}_{arm}"] = plane
            data[f"flag_{canyon}_{arm}"] = flags
            solves[f"{canyon}_{arm}"] = diag
            print(name, canyon, arm, diag, flush=True)
    data["solves"] = np.array(json.dumps(solves))
    np.savez_compressed(cache, **data)
    return data


def different(coarse, fine):
    return bool(np.isfinite(coarse) and np.isfinite(fine) and np.sign(coarse) == np.sign(fine) != 0
                and abs(fine) >= p2.FLOOR)


def pooled_rows(pool):
    rows = []
    dummy = np.array([1.0, 0.0])
    for (canyon, role, pop), parts in sorted(pool.items()):
        sim = np.concatenate([p["sim"] for p in parts])
        for arm in ARMS:
            q = np.concatenate([p[arm] for p in parts])
            row = p2.metrics(q, sim, np.ones(len(sim), bool), dummy, dummy[::-1])
            row.pop("along_agree_pct", None), row.pop("cross_agree_pct", None)
            rows.append(dict(canyon=canyon, role=role, population=pop, arm=arm, **row))
    return rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    every = ref.cases(json.loads((ROOT / "output" / "case.json").read_text()))
    scores, gains, counts, pool, notes = [], [], [], {}, []
    head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                          cwd=HERE).stdout.strip()
    for name in HELD:
        case = every[name]
        lay = ref.layout(case)
        meshes = ref.sim_samples(ref.REFERENCE / name, case, lay)  # coarse first
        sizes = list(meshes)
        assert len(sizes) == 2, (name, sizes)
        roles = dict(zip(sizes, ("coarse", "fine")))
        data = fields(name, case, lay)
        for canyon in p2.CANYONS:
            flags = data[f"flag_{canyon}_legacy"]
            same = all(np.array_equal(flags, data[f"flag_{canyon}_{a}"]) for a in ARMS[1:])
            notes.append(f"flags {name} {canyon}: identical across arms {same}")
            assert same, (name, canyon)
            code, _, _ = p2.strata(case, lay, flags)
            q = {a: data[f"{canyon}_{a}"] for a in ARMS}
            per = {}
            for size, role in roles.items():
                sim = meshes[size]["plane"]
                pops = p2.masks(case, lay, sim, code, flags)
                for pop, use in pops.items():
                    finite = use & np.all([np.isfinite(v).all(-1) for v in q.values()], axis=0)
                    counts.append(dict(case=name, canyon=canyon, mesh=ref.rc.mesh_label(size), role=role,
                                       population=pop, n=int(finite.sum())))
                    for h in [None, *range(len(lay["heights"]))]:
                        sel = finite.copy()
                        if h is not None:
                            sel[np.arange(len(lay["heights"])) != h] = False
                        height = "pooled" if h is None else float(lay["heights"][h])
                        for arm in ARMS:
                            row = p2.metrics(q[arm], sim, sel, lay["tangent"], lay["normal"])
                            if h is None:
                                per[(role, pop, arm)] = row
                            scores.append(dict(case=name, canyon=canyon, mesh=ref.rc.mesh_label(size), role=role,
                                               population=pop, height_m=height, arm=arm, **row))
                    part = {a: q[a][finite] for a in ARMS}
                    part["sim"] = sim[finite]
                    pool.setdefault((canyon, role, pop), []).append(part)
            for label, base, cand in COMPARISONS:
                for pop in p2.POPULATIONS:
                    for metric in p2.METRICS:
                        g = {role: p2.gain(metric, per.get((role, pop, base), {}), per.get((role, pop, cand), {}))
                             for role in ("coarse", "fine")}
                        ok = p2.robust(g["coarse"], g["fine"])
                        gains.append(dict(case=name, canyon=canyon, comparison=label, base=base, candidate=cand,
                                          population=pop, metric=metric,
                                          n_coarse=per.get(("coarse", pop, base), {}).get("n", 0),
                                          n_fine=per.get(("fine", pop, base), {}).get("n", 0),
                                          gain_coarse=g["coarse"], gain_fine=g["fine"], robust=ok,
                                          different=different(g["coarse"], g["fine"]),
                                          outcome=("better" if g["fine"] > 0 else "worse") if ok else "unresolved"))
    pooled = pooled_rows(pool)
    p2.write(OUT / "scores.csv", scores)
    p2.write(OUT / "gains.csv", gains)
    p2.write(OUT / "pooled.csv", pooled)
    p2.write(OUT / "counts.csv", counts)
    verdict(gains, pooled, counts, notes, head)


def pooled_gain(pooled, canyon, pop, base, cand, metric):
    v = {}
    for role in ("coarse", "fine"):
        rows = {r["arm"]: r for r in pooled if (r["canyon"], r["role"], r["population"]) == (canyon, role, pop)}
        v[role] = p2.gain(metric, rows.get(base, {}), rows.get(cand, {}))
        v[role + "_n"] = rows.get(base, {}).get("n", 0)
        v[role + "_base"] = rows.get(base, {}).get(metric, np.nan)
        v[role + "_cand"] = rows.get(cand, {}).get(metric, np.nan)
    v["robust"] = p2.robust(v["coarse"], v["fine"])
    return v


def describe(v, metric):
    return (f"{v['fine_base']:5.1f} -> {v['fine_cand']:5.1f} (fine, n={v['fine_n']}); "
            f"gain coarse {v['coarse']:+5.1f} fine {v['fine']:+5.1f}")


def conditions(lines, gains, pooled, canyon, label, base, cand):
    g = [r for r in gains if r["canyon"] == canyon and r["comparison"] == label]

    def find(case, pop, metric):
        return next(r for r in g if r["case"] == case and r["population"] == pop and r["metric"] == metric)

    allp = [find(c, "all", "p90_deg") for c in HELD]
    c1 = not any(r["outcome"] == "worse" for r in allp)
    lines.append(f"1. all-point p90 robustly worse in {sum(r['outcome'] == 'worse' for r in allp)} of "
                 f"{len(HELD)} cases: {'PASS' if c1 else 'FAIL'}")
    for r in allp:
        lines.append(f"     {r['case']:12s} gain coarse {r['gain_coarse']:+6.1f} fine {r['gain_fine']:+6.1f} "
                     f"{r['outcome']}")
    v = pooled_gain(pooled, canyon, "cavity", base, cand, "p90_deg")
    c2 = v["robust"] and v["fine"] > 0
    lines.append(f"2. pooled cavity p90 {describe(v, 'p90_deg')}: {'PASS' if c2 else 'FAIL'}")
    for c in HELD:
        r = find(c, "cavity", "p90_deg")
        lines.append(f"     {c:12s} cavity p90 gain coarse {r['gain_coarse']:+6.1f} fine {r['gain_fine']:+6.1f} "
                     f"(n={r['n_fine']}) {r['outcome']}")
    v = pooled_gain(pooled, canyon, "clean", base, cand, "median_deg")
    c3 = bool(np.sign(v["coarse"]) == np.sign(v["fine"]) and v["fine"] >= p2.CLEAN_GAIN)
    lines.append(f"3. pooled clean median {describe(v, 'median_deg')} (need >= 5): {'PASS' if c3 else 'FAIL'}")
    c4 = True
    for pop in ("weak", "taller"):
        for c in HELD:
            r = find(c, pop, "median_deg")
            tested = r["n_fine"] >= STRATUM_FLOOR
            harm = tested and r["outcome"] == "worse"
            c4 &= not harm
            lines.append(f"4. {pop:6s} {c:12s} n={r['n_fine']:5d} median gain coarse {r['gain_coarse']:+6.1f} "
                         f"fine {r['gain_fine']:+6.1f}: "
                         f"{('ROBUSTLY WORSE' if harm else 'not robustly worse') if tested else 'below 100, not tested'}")
        v = pooled_gain(pooled, canyon, pop, base, cand, "median_deg")
        harm = v["robust"] and v["fine"] < 0
        c4 &= not harm
        lines.append(f"4. {pop:6s} pooled median {describe(v, 'median_deg')}: "
                     f"{'ROBUSTLY WORSE' if harm else 'not robustly worse'}")
    lines.append(f"4. {'PASS' if c4 else 'FAIL'}")
    return c1 and c2 and c3 and c4


def verdict(gains, pooled, counts, notes, head):
    lines = [f"Phase 3 held-out scoring, HEAD {head}"] + notes
    for canyon in p2.CANYONS:
        lines.append(f"\n==== {canyon} ====")
        lines.append(f"\n-- Candidate: {GATED} against legacy --")
        ok = conditions(lines, gains, pooled, canyon, "candidate", "legacy", GATED)
        lines.append(f"Candidate verdict ({canyon}): {'PASS' if ok else 'FAIL'}")

        lines.append(f"\n-- Gate test: {GATED} against reflected_v1, held-out weak stratum (median) --")
        v = pooled_gain(pooled, canyon, "weak", GATED, "reflected_v1", "median_deg")
        lines.append(f"pooled weak median gated {v['fine_base']:5.1f} -> reflected_v1 {v['fine_cand']:5.1f} "
                     f"(fine, n={v['fine_n']}); reflected_v1 gain coarse {v['coarse']:+5.1f} fine {v['fine']:+5.1f}")
        rows = [r for r in gains if r["canyon"] == canyon and r["comparison"] == "gate" and r["population"] == "weak"
                and r["metric"] == "median_deg"]
        qual = [r for r in rows if r["n_fine"] >= STRATUM_FLOOR]
        for r in rows:
            lines.append(f"     {r['case']:12s} n={r['n_fine']:5d} reflected_v1 gain coarse {r['gain_coarse']:+6.1f} "
                         f"fine {r['gain_fine']:+6.1f} {r['outcome']}"
                         f"{'' if r['n_fine'] >= STRATUM_FLOOR else ' (below 100)'}")
        wins = sum(r["outcome"] == "better" for r in qual)
        pool_win = v["robust"] and v["fine"] > 0
        if v["fine_n"] < GATE_POOL_FLOOR:
            result = f"INCONCLUSIVE (pool n={v['fine_n']} < {GATE_POOL_FLOOR}); the gate rests on phase 2 alone"
        elif not qual:
            result = "INCONCLUSIVE (no case with >= 100 fine weak points)"
        elif pool_win and wins > len(qual) / 2:
            result = "GATE NOT SUPPORTED: the choice goes back to the user"
        else:
            result = "GATE STANDS"
        lines.append(f"reflected_v1 robustly better pooled: {pool_win}; in {wins} of {len(qual)} qualifying cases")
        lines.append(f"Gate test ({canyon}): {result}")

        lines.append("\n-- Information: reflected_v1 against legacy --")
        ok = conditions(lines, gains, pooled, canyon, "information", "legacy", "reflected_v1")
        lines.append(f"reflected_v1 verdict on the candidate's conditions ({canyon}, information): "
                     f"{'PASS' if ok else 'FAIL'}")

        lines.append("\n-- Information: mechanical checks (as R2) --")
        for label, pop, base in (("mech_weak", "weak", "legacy"), ("mech_clean", "clean", "reflected_v1")):
            for c in HELD:
                mine = [r for r in gains if r["canyon"] == canyon and r["comparison"] == label
                        and r["case"] == c and r["population"] == pop]
                if not mine or mine[0]["n_fine"] < ref.MINIMUM_POINTS:
                    continue
                bad = [f"{r['metric']} {r['gain_coarse']:+.1f}/{r['gain_fine']:+.1f}" for r in mine if r["different"]]
                lines.append(f"     {pop:5s} {c:12s} n={mine[0]['n_fine']:5d} gated vs {base}: "
                             f"{'different: ' + ', '.join(bad) if bad else 'not robustly different'}")
    lines.append("\nStratum counts (fine mesh, production):")
    for c in HELD:
        n = {r["population"]: r["n"] for r in counts
             if r["case"] == c and r["canyon"] == "production" and r["role"] == "fine"}
        lines.append(f"     {c:12s} " + " ".join(f"{p}={n.get(p, 0)}" for p in p2.POPULATIONS))
    text = "\n".join(lines)
    (OUT / "verdict.txt").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
