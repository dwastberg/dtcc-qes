"""Score the variants of one tag against the AIJ measurements: evaluate.py <tag> [cases]

Variants at each probe (K = speed / reference speed):
  qes     the solved dtcc-qes field (the parent)
  budget  q alone (no dtcc-qes pattern)
  product K_qes * q / U_in(z)
  matched K_qes * (q / U_in(z)) / rbar   <- the predeclared primary variant
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "validation"))
VARIANTS = ("qes", "budget", "product", "matched", "budget_s", "matched_s")


def cache_name(case, state, label, resolution=2.0):
    return f"{case}_{state}_{label}_r{resolution:g}".replace(" ", "").replace(".", "p")


def load(tag, case, state, labels, ids):
    out = {v: [] for v in VARIANTS}
    for label in labels:
        d = np.load(HERE / "out" / tag / f"{cache_name(case, state, label)}.npz")
        assert list(d["probe_ids"]) == list(ids), "probe order differs from the measurements"
        k0 = d["probe_K"]
        out["qes"].append(k0)
        out["budget"].append(d["q"])
        out["product"].append(k0 * d["q"] / d["inflow"])
        out["matched"].append(k0 * d["correction"])
        k = d["k"] if "k" in d else np.zeros_like(k0)
        out["budget_s"].append(np.sqrt(d["q"] ** 2 + 2 * k))
        out["matched_s"].append(np.sqrt((k0 * d["correction"]) ** 2 + 2 * k))
    xyz = d["probe_xyz"]
    return {v: np.column_stack(c) for v, c in out.items()}, xyz


def scores(s, m):
    ok = np.isfinite(s) & np.isfinite(m)
    s, m = s[ok], m[ok]
    e = s - m
    hit = np.mean((np.abs(e) <= 0.25 * np.abs(m)) | (np.abs(e) <= 0.05))
    slope = np.polyfit(s, m, 1)[0] if s.std() > 0 else float("nan")
    return dict(n=int(ok.sum()), q=float(hit), mae=float(np.abs(e).mean()), bias=float(e.mean()),
                R=float(np.corrcoef(s, m)[0, 1]), slope=float(slope), sd=float(s.std()), sd_measured=float(m.std()),
                mean=float(s.mean()), mean_measured=float(m.mean()))


def line(name, sc):
    return (f"  {name:9s} q {sc['q']:.3f}  MAE {sc['mae']:.3f}  bias {sc['bias']:+.3f}  R {sc['R']:.3f}  "
            f"slope {sc['slope']:.2f}  mean {sc['mean']:.3f} (measured {sc['mean_measured']:.3f})  "
            f"sd {sc['sd']:.3f} ({sc['sd_measured']:.3f})")


def tower_site():
    """Plan centroid of the tallest new building of Case E (from the cached solids)."""
    a = np.load(HERE / "cache" / f"{cache_name('E', 'after', 'N')}.npz")
    b = np.load(HERE / "cache" / f"{cache_name('E', 'before', 'N')}.npz")
    dz = np.diff(a["z_faces"])[:, None, None]
    height = ((a["solid"] & ~b["solid"]) * dz).sum(axis=0)
    jj, ii = np.where(height > 0.8 * height.max())
    return np.array([a["x"][ii].mean(), a["y"][jj].mean()]), float(height.max())


def evaluate(tag, cases="DE", quiet=False):
    from aij import tables
    report = {}
    say = (lambda *a: None) if quiet else print
    if "E" in cases:
        fields = {}
        for state in ("before", "after"):
            m = tables.load_results_e(state)
            sim, xyz = load(tag, "E", state, m.labels, m.ids)
            fields[state] = (m.values, sim)
            say(f"Case E {state}")
            for v in VARIANTS:
                report[f"E-{state}-{v}"] = sc = scores(sim[v], m.values)
                say(line(v, sc))
        site, height = tower_site()
        near = np.linalg.norm(xyz[:, :2] - site, axis=1) < 0.5 * height
        dm = fields["after"][0] - fields["before"][0]
        say(f"Case E change when the buildings are added (measured mean {np.nanmean(dm):+.3f}; "
            f"within {0.5 * height:.0f} m of the {height:.0f} m tower, {int(near.sum())} probes: {np.nanmean(dm[near]):+.3f})")
        for v in VARIANTS:
            ds = fields["after"][1][v] - fields["before"][1][v]
            ok = np.isfinite(ds) & np.isfinite(dm)
            clear = ok & (np.abs(dm) > 0.04)
            report[f"E-change-{v}"] = r = dict(
                mean=float(ds[ok].mean()), near=float(np.nanmean(ds[near])), R=float(np.corrcoef(ds[ok], dm[ok])[0, 1]),
                sign=float(np.mean(np.sign(ds[clear]) == np.sign(dm[clear]))), mae=float(np.abs(ds - dm)[ok].mean()),
                before_near_bias=float(np.nanmean((fields["before"][1][v] - fields["before"][0])[near])),
                after_near_bias=float(np.nanmean((fields["after"][1][v] - fields["after"][0])[near])))
            say(f"  {v:9s} mean {r['mean']:+.3f}  near tower {r['near']:+.3f}  R {r['R']:.3f}  sign {r['sign']:.3f}  "
                f"MAE {r['mae']:.3f}  near-tower bias before {r['before_near_bias']:+.3f} after {r['after_near_bias']:+.3f}")
    if "D" in cases:
        t = tables.load_exp_t()
        sim, xyz = load(tag, "D", "-", t.labels, t.ids)
        say("Case D thermistor, all directions")
        for v in VARIANTS:
            report[f"D-{v}"] = sc = scores(sim[v], t.values)
            say(line(v, sc))
        say("Case D mean K by direction (0, 22.5, 45 deg.): measured " +
            " ".join(f"{np.nanmean(t.values[:, i]):.2f}" for i in range(3)))
        for v in VARIANTS:
            means = [float(np.nanmean(np.where(np.isfinite(t.values[:, i]), sim[v][:, i], np.nan))) for i in range(3)]
            hits = [scores(sim[v][:, i], t.values[:, i])["q"] for i in range(3)]
            report[f"D-direction-{v}"] = dict(mean=means, q=hits)
            say(f"  {v:9s} mean " + " ".join(f"{x:.2f}" for x in means) + "   q " + " ".join(f"{x:.2f}" for x in hits))
        fibre = tables.load_exp_s()
        vector = np.where(fibre.measured, fibre.speed_ratio, np.nan)
        say("Case D at 0 deg. against the split-fibre mean-vector speed (33 probes)")
        for v in VARIANTS[:4]:
            report[f"D-vector-{v}"] = sc = scores(sim[v][:, 0], vector)
            say(line(v, sc))
        uh = np.nanmedian(np.linalg.norm(fibre.velocity, axis=1) / fibre.speed_ratio)
        d0 = np.load(HERE / "out" / tag / f"{cache_name('D', '-', t.labels[0])}.npz")
        if "k" in d0:
            root = np.sqrt(2 * fibre.k) / uh
            model = np.sqrt(2 * d0["k"])
            ok = np.isfinite(root)
            report["D-k"] = dict(measured=float(root[ok].mean()), model=float(model[ok].mean()),
                                 R=float(np.corrcoef(root[ok], model[ok])[0, 1]))
            say(f"Case D at 0 deg. sqrt(2k)/U_H at the split-fibre probes: measured {root[ok].mean():.3f}, "
                f"transported {model[ok].mean():.3f}, R {report['D-k']['R']:.2f}")
    if "C" in cases:
        from aij.conventions import C_STATES
        fields = {}
        for state in C_STATES:
            m = tables.load_results_c(state)
            columns = {v: [] for v in VARIANTS}
            for label in m.labels:
                d = np.load(HERE / "out" / tag / f"{cache_name('C', state, label)}.npz")
                lookup = {int(i): n for n, i in enumerate(d["probe_ids"])}
                order = [lookup[int(i)] for i in m.ids]
                k0, q, c, inflow = d["probe_K"][order], d["q"][order], d["correction"][order], d["inflow"][order]
                k = d["k"][order] if "k" in d else np.zeros_like(k0)
                for v, values in dict(qes=k0, budget=q, product=k0 * q / inflow, matched=k0 * c,
                                      budget_s=np.sqrt(q ** 2 + 2 * k), matched_s=np.sqrt((k0 * c) ** 2 + 2 * k)).items():
                    columns[v].append(values)
            sim = {v: np.column_stack(c) for v, c in columns.items()}
            fields[state] = (m.values, sim, m.xyz)
            say(f"Case C {state} (held out), thermistor, 3 directions")
            for v in VARIANTS:
                report[f"C-{state}-{v}"] = sc = scores(sim[v], m.values)
                say(line(v, sc))
        near = np.linalg.norm(fields["1H"][2][:, :2], axis=1) < 15.0 + 10.0 * np.sqrt(2)
        dm = fields["2H"][0] - fields["1H"][0]
        say(f"Case C change 1H -> 2H within 15 m of the centre block ({int(near.sum())} probes): measured {np.nanmean(dm[near]):+.3f}")
        for v in VARIANTS:
            ds = fields["2H"][1][v] - fields["1H"][1][v]
            report[f"C-change-{v}"] = dict(near=float(np.nanmean(ds[near])))
            say(f"  {v:9s} {np.nanmean(ds[near]):+.3f}")
    return report


if __name__ == "__main__":
    tag = sys.argv[1]
    cases = sys.argv[2] if len(sys.argv) > 2 else "DE"
    report = evaluate(tag, cases)
    (HERE / "out" / tag / "scores.json").write_text(json.dumps(report, indent=1))
