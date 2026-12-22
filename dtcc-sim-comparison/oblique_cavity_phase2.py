"""Phase 2 of OBLIQUE_CAVITY_PLAN.md (rev 2): lee_cavity=reflected_v1 against legacy, scored on dtcc-sim.

    .venv/bin/python dtcc-sim-comparison/oblique_cavity_phase2.py

Arms: lee_cavity legacy / reflected_v1, each on production and on the phase 3 canyon package (signed tangent +
closed loop). Every solve is the converged 1 m QES field after the projection, sampled on the reference plane
grid of each case (reference_check.layout). Street 0 deg is the exact control.

How the plan's rules are applied (declared here, in the script, before the first run of it, 2026-12-21):

- Mask. A point is scored on a dtcc-sim mesh where that mesh's horizontal speed is >= 0.5 m/s and both
  fields are finite. The mask never depends on the QES arm. Cavity points and the strata use the QES flags of
  the canyon setting's legacy run; the flags of the two lee_cavity settings are identical (phase 1).
- Strata (plan section 4). Each cavity point (flag 4) within 12 m of a wall (phase 0's WALL) is assigned to
  its nearest wall among the footprint polygons of buildings taller than the plane. The wall must be a lee
  face (n . d > 0), turned more than 10 deg from the wind, and the nearest point must not be a corner. Then:
  - taller neighbour: another building whose footprint ring is within 30 m of the point is more than 1.5
    times as tall as the face's building;
  - weak: not that, and face angle <= 22.5 deg (+ 0.01 deg from plan rev 3, as the native gate);
  - clean: neither.
  The crossing regime is a point whose dtcc-sim direction (on the mesh being scored) is 45-135 deg off
  the inflow.
- Robust difference. gain = (legacy error - reflected error) for error metrics, and the reverse for
  agreement metrics. It is computed separately on each of the case's two dtcc-sim meshes. It is robust only if
  it has the same sign on both meshes and |gain| >= 2 (deg or pp) on the finer mesh. dtcc-sim's own mesh
  change of the metric is reported as information, not used.
- Case-level metrics pool every plane height of the case; per-height rows are information. Cross-case
  pools (conditions 3 and 4) pool the points of the mesh-paired cases, each case's coarser mesh into the
  "coarse" pool and its finer mesh into the "fine" pool.
- Condition 4 ("the clean median improves by at least 5 deg") needs a fine-pool gain >= 5 deg with the same
  sign in the coarse pool.
- Mesh-paired cases now: demo 225, 270, 292.5 (m12.5 vs m6.25) and street +30, -30 (m6.25 vs m4.4).
  Street +15 and +45 have one mesh until phase 0d; they are reported, fine mesh only, as information.
  Benefit needs 4 of 5 now, and 5 of 7 after phase 0d.

Output: output/oblique-cavity/phase2/{scores.csv, gains.csv, pooled.csv, wall.csv, control.csv}.
"""

import csv
import json
from pathlib import Path
import sys

import numpy as np
import shapely

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import error_attribution as ea  # noqa: E402
import oblique_cavity_check as oc  # noqa: E402
import reference_check as ref  # noqa: E402
import rerun_current as rr  # noqa: E402
from case import ROOT  # noqa: E402
from report import sample_qes  # noqa: E402

OUT = ROOT / "output" / "oblique-cavity" / "phase2"
CASES = ("demo-225", "demo-270", "demo-292.5", "street+30", "street-30", "street+15", "street+45")
CONTROL = "street+0"
CANYONS = ("production", "phase3_package")
LEE = ("legacy", "reflected_v1")
NEIGHBOUR_RADIUS, NEIGHBOUR_RATIO, WEAK = 30.0, 1.5, 22.5
WEAK_TOL = 0.01  # plan rev 3 section 4: <= 22.5 deg reads <= 22.5 + 0.01, the native gate's tolerance
FLOOR, CLEAN_GAIN = 2.0, 5.0
POPULATIONS = ("all", "cavity", "clean", "weak", "taller", "crossing")
# Lower is better for errors, higher for agreement.
METRICS = dict(median_deg=-1, p90_deg=-1, off30_pct=-1, reversed_pct=-1, along_agree_pct=1, cross_agree_pct=1)


def solve(case, lay, canyon, lee):
    from dtcc_qes import wind
    from case import flat_city
    from solvers import qes_profile

    options = dict(resolution=1.0, bounds=tuple(case["domain"]), terrain=case["domain"][2],
                   footprints=wind.Footprints(fallback="tallest"), height_policy="allow_estimated",
                   parameterizations=wind.Parameterizations(**rr.ARMS[canyon], lee_cavity=lee),
                   solver=wind.Solver(raise_on_failure=True))
    with wind.prepare(flat_city(case), qes_profile(case), **options) as model:
        result = model.run(qes_profile(case))
    if not result.diagnostics.converged:
        raise RuntimeError(f"Unconverged {canyon} {lee}")
    plane = sample_qes(ref.qes_volume(result, lay["heights"].max()), lay["x"], lay["y"], lay["heights"], 3)
    gx, gy = result.x + float(result.origin[0]), result.y + float(result.origin[1])
    i = np.abs(gx[None, :] - lay["x"][:, None]).argmin(1)
    j = np.abs(gy[None, :] - lay["y"][:, None]).argmin(1)
    flags = np.stack([np.asarray(result.cell_flags[int(np.argmin(np.abs(result.z - h)))])[np.ix_(j, i)]
                      for h in lay["heights"]])
    return plane, flags, dict(iterations=result.diagnostics.iterations,
                              max_divergence=result.diagnostics.max_divergence)


def fields(name, case, lay):
    OUT.mkdir(parents=True, exist_ok=True)
    cache = OUT / f"{name}.npz"
    wanted = [f"{c}_{l}" for c in CANYONS for l in LEE]
    if cache.is_file():
        data = dict(np.load(cache))
        if all(w in data for w in wanted):
            return data
    data, solves = {}, {}
    for canyon in CANYONS:
        for lee in LEE:
            plane, flags, diag = solve(case, lay, canyon, lee)
            data[f"{canyon}_{lee}"] = plane
            data[f"flag_{canyon}_{lee}"] = flags
            solves[f"{canyon}_{lee}"] = diag
            print(name, canyon, lee, diag, flush=True)
    data["solves"] = np.array(json.dumps(solves))
    np.savez_compressed(cache, **data)
    return data


def walls(case, height):
    """Wall endpoints of buildings taller than height, with the building index of each wall."""
    a, b, owner = [], [], []
    for k, building in enumerate(case["buildings"]):
        if float(building["height"]) <= height:
            continue
        for ring in building["rings"]:
            r = np.asarray(ring, float)
            a.append(r)
            b.append(np.roll(r, -1, axis=0))
            owner.append(np.full(len(r), k))
    return np.concatenate(a), np.concatenate(b), np.concatenate(owner)


def nearest(px, py, a, b, chunk=4096):
    """Distance, outward normal, corner flag and wall index of the nearest wall (as oc.nearest_wall)."""
    p = np.stack([px, py], -1)
    dist, normal = np.full(len(p), np.inf), np.zeros((len(p), 2))
    corner, wall = np.zeros(len(p), bool), np.zeros(len(p), int)
    ab = b - a
    ab2 = np.maximum(np.sum(ab * ab, -1), 1e-12)
    for s in range(0, len(p), chunk):
        q = p[s:s + chunk, None, :]
        t = np.clip(np.sum((q - a) * ab, -1) / ab2, 0.0, 1.0)
        c = a + t[..., None] * ab
        d = np.linalg.norm(q - c, axis=-1)
        k = np.argmin(d, axis=1)
        rows = np.arange(len(k))
        dist[s:s + chunk] = d[rows, k]
        v = q[:, 0, :] - c[rows, k]
        normal[s:s + chunk] = v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-12)
        tk = t[rows, k]
        corner[s:s + chunk] = (tk <= oc.CORNER) | (tk >= 1 - oc.CORNER)
        wall[s:s + chunk] = k
    return dist, normal, corner, wall


def strata(case, lay, flags):
    """Per height: stratum code (0 none, 1 clean, 2 weak, 3 taller), wall normal and tangent (t . d > 0)."""
    d = oc.flow_vector(case)
    xx, yy = np.meshgrid(lay["x"], lay["y"])
    px, py = xx.ravel(), yy.ravel()
    rings = [shapely.LinearRing(np.asarray(bld["rings"][0], float)) for bld in case["buildings"]]
    heights = np.array([float(bld["height"]) for bld in case["buildings"]])
    points = shapely.points(px, py)
    ring_dist = np.stack([shapely.distance(r, points) for r in rings])  # (buildings, points)
    out_code, out_n, out_t = [], [], []
    for h, height in enumerate(lay["heights"].tolist()):
        a, b, owner = walls(case, height)
        dist, n, corner, wall = nearest(px, py, a, b)
        cos_f = n @ d
        face_angle = np.degrees(np.arccos(np.clip(cos_f, -1, 1)))
        member = ((flags[h].ravel() == 4) & (dist <= oc.WALL) & (cos_f > 0) & (face_angle > oc.OBLIQUE) & ~corner)
        building = owner[wall]
        near = ring_dist <= NEIGHBOUR_RADIUS
        near[building, np.arange(len(px))] = False
        tallest = np.where(near, heights[:, None], 0.0).max(0)
        taller = tallest > NEIGHBOUR_RATIO * heights[building]
        code = np.where(~member, 0, np.where(taller, 3, np.where(face_angle <= WEAK + WEAK_TOL, 2, 1)))
        t = np.stack([-n[:, 1], n[:, 0]], -1)
        t *= np.where(t @ d < 0, -1.0, 1.0)[:, None]
        shape = xx.shape
        out_code.append(code.reshape(shape))
        out_n.append(n.reshape(shape + (2,)))
        out_t.append(t.reshape(shape + (2,)))
    return np.stack(out_code), np.stack(out_n), np.stack(out_t)


def angle_error(q, s):
    return np.abs(ea.wrap(ea.angle(q[..., :2]) - ea.angle(s[..., :2])))


def metrics(q, s, use, tangent, normal):
    """Direction metrics of q against s on the points use (any shape)."""
    row = dict(n=int(use.sum()))
    if use.sum() < ref.MINIMUM_POINTS:
        return row
    e = angle_error(q[use], s[use])
    qh, sh = q[use][:, :2], s[use][:, :2]
    row.update(median_deg=float(np.median(e)), p90_deg=float(np.percentile(e, 90)),
               off30_pct=float(100 * np.mean(e > 30)), reversed_pct=float(100 * np.mean(e > 90)),
               speed_ratio=float(np.median(np.linalg.norm(qh, axis=-1) / np.linalg.norm(sh, axis=-1))))
    for label, axis in (("along", tangent), ("cross", normal)):
        b = sh @ axis
        keep = np.abs(b) >= ref.COMPONENT
        if keep.sum() >= ref.MINIMUM_POINTS:
            row[f"{label}_agree_pct"] = float(100 * np.mean(np.sign(qh[keep] @ axis) == np.sign(b[keep])))
    return row


def masks(case, lay, sim, code, flags):
    """Populations on one dtcc-sim mesh: never dependent on the lee_cavity arm."""
    moving = np.isfinite(sim).all(-1) & (np.linalg.norm(np.nan_to_num(sim[..., :2]), axis=-1) >= ref.CALM)
    off = np.abs(ea.wrap(ea.angle(np.nan_to_num(sim[..., :2])) - ea.flow_to(case)))
    return dict(all=moving, cavity=moving & (flags == 4), clean=moving & (code == 1), weak=moving & (code == 2),
                taller=moving & (code == 3), crossing=moving & (off > 45) & (off <= 135))


def wall_shares(v, n, t, use):
    """Share of points whose flow runs along the wall (with or against the wind's along-face sense) or toward it."""
    vt, vn = np.sum(v[..., :2] * t, -1)[use], np.sum(v[..., :2] * n, -1)[use]
    along = np.abs(vt) > np.abs(vn)
    return dict(n=int(use.sum()), along_with_pct=float(100 * np.mean(along & (vt > 0))) if use.any() else np.nan,
                along_against_pct=float(100 * np.mean(along & (vt < 0))) if use.any() else np.nan,
                toward_pct=float(100 * np.mean(~along & (vn < 0))) if use.any() else np.nan,
                away_pct=float(100 * np.mean(~along & (vn > 0))) if use.any() else np.nan)


def gain(metric, legacy, reflected):
    return METRICS[metric] * (reflected.get(metric, np.nan) - legacy.get(metric, np.nan))


def robust(coarse, fine, floor=FLOOR):
    return bool(np.isfinite(coarse) and np.isfinite(fine) and np.sign(coarse) == np.sign(fine) != 0
                and abs(fine) >= floor)


def write(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    every = ref.cases(json.loads((ROOT / "output" / "case.json").read_text()))
    scores, gains, wall_rows, control = [], [], [], []
    pool = {}  # (canyon, mesh role, population) -> list of (legacy q, reflected q, sim) point arrays

    # Exact control: no oblique lee face, so reflected_v1 must reproduce legacy.
    case = every[CONTROL]
    lay = ref.layout(case)
    data = fields(CONTROL, case, lay)
    for canyon in CANYONS:
        a, b = data[f"{canyon}_legacy"], data[f"{canyon}_reflected_v1"]
        fa, fb = data[f"flag_{canyon}_legacy"], data[f"flag_{canyon}_reflected_v1"]
        diff = float(np.nanmax(np.abs(a - b)))
        control.append(dict(case=CONTROL, canyon=canyon, max_abs_diff=diff, flags_equal=bool(np.array_equal(fa, fb)),
                            cavity_points=int((fa == 4).sum())))
        print(f"control {CONTROL} {canyon}: max |reflected - legacy| = {diff:.3g} m/s, flags equal "
              f"{np.array_equal(fa, fb)}", flush=True)

    for name in CASES:
        case = every[name]
        lay = ref.layout(case)
        meshes = ref.sim_samples(ref.REFERENCE / name, case, lay)  # coarse first
        sizes = list(meshes)
        paired = len(sizes) >= 2
        roles = dict(zip(sizes[-2:], ("coarse", "fine"))) if paired else {sizes[-1]: "fine"}
        data = fields(name, case, lay)
        for canyon in CANYONS:
            flags = data[f"flag_{canyon}_legacy"]
            assert np.array_equal(flags, data[f"flag_{canyon}_reflected_v1"]), (name, canyon)
            code, n, t = strata(case, lay, flags)
            ql, qr = data[f"{canyon}_legacy"], data[f"{canyon}_reflected_v1"]
            per_case = {}
            for size, role in roles.items():
                sim = meshes[size]["plane"]
                pops = masks(case, lay, sim, code, flags)
                for pop, use in pops.items():
                    finite = use & np.isfinite(ql).all(-1) & np.isfinite(qr).all(-1)
                    for h in [None, *range(len(lay["heights"]))]:
                        sel = finite.copy()
                        if h is not None:
                            sel[np.arange(len(lay["heights"])) != h] = False
                        height = "pooled" if h is None else float(lay["heights"][h])
                        rl = metrics(ql, sim, sel, lay["tangent"], lay["normal"])
                        rr_ = metrics(qr, sim, sel, lay["tangent"], lay["normal"])
                        for lee, row in (("legacy", rl), ("reflected_v1", rr_)):
                            scores.append(dict(case=name, canyon=canyon, mesh=ref.rc.mesh_label(size), role=role,
                                               population=pop, height_m=height, lee=lee, **row))
                        per_case[(role, pop, height)] = (rl, rr_)
                    if paired:
                        pool.setdefault((canyon, role, pop), []).append((ql[finite], qr[finite], sim[finite]))
                    if pop in ("clean", "weak", "taller") and role == "fine":
                        for h, height in enumerate(lay["heights"].tolist()):
                            sel = finite.copy()
                            sel[np.arange(len(lay["heights"])) != h] = False
                            for label, v in (("dtcc-sim", sim), ("legacy", ql), ("reflected_v1", qr)):
                                wall_rows.append(dict(case=name, canyon=canyon, mesh=ref.rc.mesh_label(size),
                                                      stratum=pop, height_m=height, field=label,
                                                      **wall_shares(v, n, t, sel)))
            for pop in POPULATIONS:
                for height in ["pooled", *lay["heights"].tolist()]:
                    for metric in METRICS:
                        fl, fr = per_case.get(("fine", pop, height), ({}, {}))
                        g_fine = gain(metric, fl, fr)
                        if paired:
                            cl, cr = per_case.get(("coarse", pop, height), ({}, {}))
                            g_coarse = gain(metric, cl, cr)
                        else:
                            g_coarse = np.nan
                        ok = paired and robust(g_coarse, g_fine)
                        gains.append(dict(case=name, canyon=canyon, paired=paired, population=pop, height_m=height,
                                          metric=metric, n_fine=fl.get("n", 0), gain_coarse=g_coarse,
                                          gain_fine=g_fine, robust=ok,
                                          outcome=("better" if g_fine > 0 else "worse") if ok else "unresolved"))
    pooled = []
    for (canyon, role, pop), parts in sorted(pool.items()):
        ql = np.concatenate([p[0] for p in parts])
        qr = np.concatenate([p[1] for p in parts])
        sim = np.concatenate([p[2] for p in parts])
        use = np.ones(len(sim), bool)
        dummy = np.array([1.0, 0.0])
        for lee, q in (("legacy", ql), ("reflected_v1", qr)):
            row = metrics(q, sim, use, dummy, dummy[::-1])
            row.pop("along_agree_pct", None), row.pop("cross_agree_pct", None)
            pooled.append(dict(canyon=canyon, role=role, population=pop, lee=lee, **row))
    write(OUT / "scores.csv", scores)
    write(OUT / "gains.csv", gains)
    write(OUT / "pooled.csv", pooled)
    write(OUT / "wall.csv", wall_rows)
    write(OUT / "control.csv", control)
    verdict(gains, pooled, control)


def verdict(gains, pooled, control):
    lines = []
    for c in control:
        lines.append(f"Control {c['case']} {c['canyon']}: max |diff| {c['max_abs_diff']:.3g} m/s, flags equal "
                     f"{c['flags_equal']}")
    for canyon in CANYONS:
        lines.append(f"\n== {canyon} ==")
        g = [r for r in gains if r["canyon"] == canyon and r["height_m"] == "pooled"]

        def find(case, pop, metric):
            return next(r for r in g if r["case"] == case and r["population"] == pop and r["metric"] == metric)

        paired = [c for c in CASES if find(c, "all", "p90_deg")["paired"]]
        cav = [find(c, "cavity", "p90_deg") for c in paired]
        better = sum(r["outcome"] == "better" for r in cav)
        worse = sum(r["outcome"] == "worse" for r in cav)
        need = int(np.ceil(2 * len(paired) / 3))
        c1 = better >= need and worse == 0
        lines.append(f"1. cavity p90 robustly better in {better} of {len(paired)} (need {need}), worse in {worse}: "
                     f"{'PASS' if c1 else 'FAIL'}")
        for r in cav:
            lines.append(f"     {r['case']:11s} gain coarse {r['gain_coarse']:+6.1f} fine {r['gain_fine']:+6.1f} "
                         f"(n={r['n_fine']}) {r['outcome']}")
        allp = [find(c, "all", "p90_deg") for c in paired]
        c2 = not any(r["outcome"] == "worse" for r in allp)
        lines.append(f"2. all-point p90 robustly worse in {sum(r['outcome'] == 'worse' for r in allp)} cases: "
                     f"{'PASS' if c2 else 'FAIL'}")
        for r in allp:
            lines.append(f"     {r['case']:11s} gain coarse {r['gain_coarse']:+6.1f} fine {r['gain_fine']:+6.1f} {r['outcome']}")

        def pooled_gain(pop, metric="median_deg"):
            v = {}
            for role in ("coarse", "fine"):
                rows = {r["lee"]: r for r in pooled if (r["canyon"], r["role"], r["population"]) == (canyon, role, pop)}
                v[role] = gain(metric, rows.get("legacy", {}), rows.get("reflected_v1", {}))
                v[role + "_n"] = rows.get("legacy", {}).get("n", 0)
                v[role + "_legacy"] = rows.get("legacy", {}).get(metric, np.nan)
                v[role + "_reflected"] = rows.get("reflected_v1", {}).get(metric, np.nan)
            return v

        c3 = True
        for pop in ("weak", "taller"):
            v = pooled_gain(pop)
            harm = robust(v["coarse"], v["fine"]) and v["fine"] < 0
            c3 &= not harm
            lines.append(f"3. {pop:6s} pooled median: legacy {v['fine_legacy']:5.1f} -> reflected {v['fine_reflected']:5.1f} "
                         f"(fine, n={v['fine_n']}); gain coarse {v['coarse']:+5.1f} fine {v['fine']:+5.1f}: "
                         f"{'robustly worse' if harm else 'not robustly worse'}")
        lines.append(f"3. {'PASS' if c3 else 'FAIL'}")
        v = pooled_gain("clean")
        c4 = np.sign(v["coarse"]) == np.sign(v["fine"]) and v["fine"] >= CLEAN_GAIN
        lines.append(f"4. clean pooled median: legacy {v['fine_legacy']:5.1f} -> reflected {v['fine_reflected']:5.1f} "
                     f"(fine, n={v['fine_n']}); gain coarse {v['coarse']:+5.1f} fine {v['fine']:+5.1f} (need >= 5): "
                     f"{'PASS' if c4 else 'FAIL'}")
        lines.append(f"Development verdict ({canyon}, mesh-paired cases only): "
                     f"{'PASS' if c1 and c2 and c3 and c4 else 'FAIL'}")
        for c in CASES:
            if c in paired:
                continue
            r, a = find(c, "cavity", "p90_deg"), find(c, "all", "p90_deg")
            lines.append(f"   information, single mesh {c}: cavity p90 gain {r['gain_fine']:+5.1f} (n={r['n_fine']}), "
                         f"all-point p90 gain {a['gain_fine']:+5.1f}")
    text = "\n".join(lines)
    (OUT / "verdict.txt").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
