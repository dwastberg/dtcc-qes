"""Phases 3 and 5: gate a canyon package on the AIJ cases (SKEWED_VORTEX_PLAN.md, phases 3 and 5).

    PACKAGE_GATE_PHASE=5 .venv/bin/python dtcc-sim-comparison/package_gate.py campaign   # phase 5 arms
    PACKAGE_GATE_PHASE=5b .venv/bin/python dtcc-sim-comparison/package_gate.py campaign  # phase 5b arms
    PACKAGE_GATE_PHASE=cavity .venv/bin/python dtcc-sim-comparison/package_gate.py campaign  # oblique cavity phase 4
    PACKAGE_GATE_PHASE=combo .venv/bin/python dtcc-sim-comparison/package_gate.py campaign   # gated + signed + bound
    PACKAGE_GATE_PHASE=fixes .venv/bin/python dtcc-sim-comparison/package_gate.py campaign   # combo again, after S1/S2

    .venv/bin/python dtcc-sim-comparison/package_gate.py campaign            # every arm, 2 m then 1 m
    .venv/bin/python dtcc-sim-comparison/package_gate.py runs --resolution 2 --arm package
    .venv/bin/python dtcc-sim-comparison/package_gate.py report

The campaign and its gates were declared in the plan ("Campaign declared 2026-12-19") before any
run. Runs use the installed (integrated) build and the converged settings of phases 1 and 2
(velocity stop, grid relaxation, 20,000-iteration cap) on the current default model, A-E with all
16 E directions in both states, at 2 m and 1 m.

Arms are applied by patching the run inputs (``arm_inputs``), so every arm keeps the campaign's
spec and key; records carry the arm and are stored under output/package-gate/runs/<arm>/<case>.
Each (resolution, arm) runs in its own process (``campaign``), so memory is returned between them.

``report`` writes report.md and CSVs: the gate table of every arm against production, the
verdicts, Case D per angle and per split-fibre probe (direction and component signs), held-out C
per height, rows bitwise identical to production, and run time and memory.
"""

import argparse
import csv
from dataclasses import replace
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
VALIDATION = ROOT / "validation"
PHASE = os.environ.get("PACKAGE_GATE_PHASE", "3")
CONTROL = "production"
PHASES = {
    # Phase 3 (declared 2026-12-19): the signed tangent and the closed loop.
    "3": dict(out=HERE / "output" / "package-gate", arms={
        "production": (),
        "package": (("along_street_projection", "signed"), ("canyon_vortex", "closed_loop_v1")),
        "signed": (("along_street_projection", "signed"),),
        "closed": (("canyon_vortex", "closed_loop_v1"),),
    }),
    # Phase 5 (declared 2026-12-19): the street-axis search and the along-street profile.
    "5": dict(out=HERE / "output" / "phase5-gate", arms={
        "production": (),
        "package": (("canyon_search", "street_axis_v1"), ("along_street_profile", "mw_v1")),
        "search": (("canyon_search", "street_axis_v1"),),
        "profile": (("along_street_profile", "mw_v1"),),
    }),
    # Phase 5b (declared 2026-12-20): the along-street profile as an upper bound on the existing field.
    "5b": dict(out=HERE / "output" / "phase5b-gate", arms={
        "production": (),
        "bound": (("canyon_search", "street_axis_v1"), ("along_street_profile", "mw_cap_v1")),
    }),
    # Phase 5c (declared 2026-12-20): the signed tangent with the phase 5b bound.
    "5c": dict(out=HERE / "output" / "phase5c-gate", arms={
        "production": (),
        "signed_bound": (("along_street_projection", "signed"), ("canyon_search", "street_axis_v1"),
                         ("along_street_profile", "mw_cap_v1")),
        "signed": (("along_street_projection", "signed"),),
    }),
    # Oblique cavity phase 4 (OBLIQUE_CAVITY_PLAN.md rev 3, declared 2026-12-22): both lee_cavity settings.
    "cavity": dict(out=HERE / "output" / "cavity-gate", arms={
        "production": (),
        "gated": (("lee_cavity", "reflected_gated_v1"),),
        "reflected": (("lee_cavity", "reflected_v1"),),
    }),
    # Option 5 against option 2 (CANYON_CAVITY_OPTIONS.md, declared 2026-12-22): production is now the default
    # package with the gated cavity; the candidate adds the signed tangent and the bound.
    "combo": dict(out=HERE / "output" / "combo-gate", base=dict(lee_cavity="reflected_gated_v1"), arms={
        "production": (),
        "signed_bound": (("along_street_projection", "signed"), ("canyon_search", "street_axis_v1"),
                         ("along_street_profile", "mw_cap_v1")),
    }),
    # The combo campaign again after the bound clamp and the courtyard fix (CANYON_CAVITY_OPTIONS.md, declared
    # 2026-12-22). The default package now carries option 5, so the control sets the legacy canyon explicitly.
    "fixes": dict(out=HERE / "output" / "fixes-gate", base=dict(lee_cavity="reflected_gated_v1"), arms={
        "production": (("along_street_projection", "legacy"), ("canyon_search", "legacy"),
                       ("along_street_profile", "legacy")),
        "signed_bound": (("along_street_projection", "signed"), ("canyon_search", "street_axis_v1"),
                         ("along_street_profile", "mw_cap_v1")),
    }),
}
OUT = PHASES[PHASE]["out"]
RUNS = OUT / "runs"
ARMS = PHASES[PHASE]["arms"]
CANYON_SETTINGS = dict(along_street_projection="legacy", canyon_vortex="legacy", canyon_search="legacy",
                       along_street_profile="legacy", lee_cavity="legacy") | PHASES[PHASE].get("base", {})
RESOLUTIONS = (2.0, 1.0)
MEAN_SCORES = ("q", "r", "abs_bias")
TAIL_SCORES = ("tail_bias", "slow_share")
NARROW = (1, 2, 3, 4, 75, 76, 77, 78)  # Case D probes in the 10 m streets between block rows
DIRECTION_HIT = 30.0  # degrees, split-fibre direction hit
CLEAR = 0.05  # |measured component| / U_H for a sign to count


def setup():
    sys.path.insert(0, str(VALIDATION))


def specs(resolution):
    import run_full_validation as full
    every = full.specs(resolution, False, full.PRODUCT, full.PRODUCT_GRADIENT)
    return [replace(s, stop="velocity", relaxation="grid", max_iterations=20000) for s in every]


def arm_inputs(runner, arm):
    """Apply the arm to the run inputs; the spec (and its key) stays the campaign's own."""
    original = runner.inputs

    def inputs(spec):
        out = original(spec)
        run = dict(out["run"])
        run["parameterizations"] = replace(run["parameterizations"], **dict(ARMS[arm]))
        return dict(out, run=run)
    return original, inputs


def verify(record, spec, arm, fingerprint):
    """Same identity checks for a fresh run and a cache hit, with the arm's settings in effect."""
    import run_full_validation as full
    if record is None or record.get("arm") != arm:
        raise ValueError(f"{spec.name} {arm}: missing record or another arm's record")
    if any(record.get(k) != v for k, v in (("key", spec.key), ("spec", spec.to_dict()),
                                            ("fingerprint", fingerprint))):
        raise ValueError(f"{spec.name} {arm}: incorrect key, spec or fingerprint")
    model = record["provenance"]["model"]
    effective = model["parameterizations"]
    if model.get("wake_flag") != 2 or effective.get("wake") != 2:
        raise ValueError(f"{spec.name} {arm}: expected effective wake=2")
    wanted = replace(spec.parameterization_spec(), **dict(ARMS[arm])).to_dict()
    for name, value in wanted.items():
        if name == "schema_version":
            continue
        if name not in effective and value == CANYON_SETTINGS.get(name):
            continue  # recorded before the setting existed: it was legacy
        got = effective.get(name)
        same = got == value if isinstance(value, (str, bool, int)) or value is None else full._same(got, value)
        if name not in effective or not same:
            raise ValueError(f"{spec.name} {arm}: effective {name} {got!r}, expected {value!r}")
    if "span-8m" not in str(record["provenance"].get("turbulence_numerics")) or "k" not in record["probes"]:
        raise ValueError(f"{spec.name} {arm}: expected fixed_8m turbulence with k")
    expected = {**CANYON_SETTINGS, **dict(ARMS[arm])}
    for name, value in expected.items():
        if record["provenance"]["model"]["parameterizations"].get(name, "legacy") != value:
            raise ValueError(f"{spec.name} {arm}: {name} not {value!r}")
    if not record["diagnostics"]["converged"]:
        raise ValueError(f"{spec.name} {arm}: not converged")


def runs(args):
    setup()
    from aij import runner
    fingerprint = runner.fingerprint()
    original, patched = arm_inputs(runner, args.arm)
    runner.inputs = patched
    group = specs(args.resolution)
    try:
        for n, spec in enumerate(group, 1):
            directory = RUNS / args.arm / spec.case
            record = runner.load(directory, spec.key)
            if record is not None and record.get("fingerprint") == fingerprint:
                verify(record, spec, args.arm, fingerprint)
                continue
            record, arrays = runner.run(spec)
            record["arm"] = args.arm
            runner.write(record, arrays, directory)
            print(f"{args.resolution:g} m {args.arm} {n}/{len(group)} {spec.case} {spec.state} {spec.label}: "
                  f"converged {record['diagnostics']['converged']}, "
                  f"{record['diagnostics'].get('iterations')} it, {record['wall_seconds']:.1f} s, "
                  f"{record['peak_rss_bytes'] / 2**30:.2f} GiB", flush=True)
            verify(runner._clean(record), spec, args.arm, fingerprint)
    finally:
        runner.inputs = original


def campaign(_args):
    for resolution in RESOLUTIONS:
        for arm in ARMS:
            command = [sys.executable, str(Path(__file__).resolve()), "runs",
                       "--resolution", f"{resolution:g}", "--arm", arm]
            subprocess.run(command, check=True)
    print("campaign complete", flush=True)


# ---------------------------------------------------------------- report

def load(resolution, arm, fingerprint):
    from aij import runner
    out = {}
    for spec in specs(resolution):
        record = runner.load(RUNS / arm / spec.case, spec.key)
        verify(record, spec, arm, fingerprint)
        out[spec.case, spec.state, spec.label] = record
    return out


def rows(records):
    import run_full_validation as full
    return {row.name: row for group in full.comparisons(records).values() for row in group}


def gated(row):
    """(kind, scores) for a gated row, or None. Kind: mean, turbulence."""
    if row.quantity == "K":
        return "mean"
    if row.quantity == "K_scalar" and row.case in ("C", "D", "E"):
        return "turbulence"
    if row.quantity == "k" and row.case in ("A", "B"):
        return "turbulence"
    return None


def tailed(row):
    return row.case in ("D", "E") and row.instrument == "thermistor" and row.quantity in ("K", "K_scalar")


def fmt(change):
    from aij import gates
    return gates.describe(change)


def split_fibre(records):
    """Per probe at Case D 0°: angle error, direction hit, measured and simulated u, v / U_H."""
    from aij import compare, tables
    extras = compare.split_fibre_extras(records)
    exp_s = tables.load_exp_s()
    m = exp_s.measured
    record = records["D", "-", "0 deg."]
    velocity = np.array(record["probes"]["velocity"], dtype=np.float64)[m, :2] / record["profile"]["reference_speed"]
    measured = exp_s.velocity[m, :2] / tables.U_H
    ids = np.asarray(exp_s.ids)[m]
    return ids, np.asarray(extras["angle_error"]["values"]), velocity, measured


def report(args):
    setup()
    import edge_diffusion_comparison as edc
    import run_full_validation as full
    from aij import gates, runner
    fingerprint = runner.fingerprint()
    resolutions = tuple(args.resolutions)
    lines = [f"# Phase {PHASE} AIJ package gate\n\nCode fingerprint `{fingerprint}`. Control: {CONTROL}. "
             f"Revised gates (aij/gates.py), margins {gates.MARGINS}.\n"]
    gate_rows, verdict_rows, cost_rows, probe_rows, angle_rows, c_rows, identical = [], [], [], [], [], [], []
    narrow_rows, e_rows = [], []
    verdicts = {arm: dict(harm=[], flagged=[], unresolvable=0, benefit={}, operator={}, bias_view={}) for arm in ARMS if arm != CONTROL}
    for resolution in resolutions:
        records = {arm: load(resolution, arm, fingerprint) for arm in ARMS}
        compared = {arm: rows(r) for arm, r in records.items()}
        base_rows = compared[CONTROL]
        # cost
        for arm, group in records.items():
            for (case, state, label), r in group.items():
                cost_rows.append(dict(resolution=resolution, arm=arm, case=case, state=state, label=label,
                                      iterations=r["diagnostics"].get("iterations"),
                                      seconds=round(r["wall_seconds"], 3), peak_gib=round(r["peak_rss_bytes"] / 2**30, 3)))
        # gates
        for arm in ARMS:
            if arm == CONTROL:
                continue
            development, bias_pairs = [], []
            for name, base in sorted(base_rows.items()):
                row = compared[arm][name]
                edc.matched(base, row)
                if np.array_equal(base.simulated, row.simulated, equal_nan=True):
                    identical.append(dict(resolution=resolution, arm=arm, comparison=name))
                kind = gated(base)
                if kind is None:
                    continue
                view_base, view_row = gates.instrument_view(base), gates.instrument_view(row)
                scores = MEAN_SCORES + (TAIL_SCORES if tailed(base) else ())
                changes = gates.paired_changes(view_base, view_row, scores)
                if "abs_bias" in scores:
                    bias_pairs.append((f"{resolution:g} m {view_base.name}", view_base, view_row))
                held_out = base.case in full.HELD_OUT
                for score, c in changes.items():
                    gate_rows.append(dict(resolution=resolution, arm=arm, comparison=view_base.name, kind=kind,
                                          held_out=held_out, score=score, point=c.point, low=c.low, high=c.high,
                                          resolvable=c.resolvable, harm=c.harm, significant=gates.significant(c)))
                    if c.harm:
                        verdicts[arm]["harm"].append(f"{resolution:g} m {view_base.name} {score}")
                    elif not c.resolvable:
                        verdicts[arm]["unresolvable"] += 1
                        if gates.significant(c):
                            verdicts[arm]["flagged"].append(f"{resolution:g} m {view_base.name} {score}")
                if kind == "mean" and base.case in full.DEVELOPMENT and base.instrument == "thermistor":
                    development.append((view_base, view_row))
            assert len(development) == 3, [b.name for b, _ in development]
            b = gates.benefit(development)
            verdicts[arm]["benefit"][resolution] = b
            check = gates.operator_check(
                base_rows, compared[arm], [v.name.split("_instrument")[0] for v, _ in development],
                scores=lambda row: MEAN_SCORES + (TAIL_SCORES if tailed(row) else ()))
            verdicts[arm]["operator"][resolution] = check
            verdicts[arm]["bias_view"][resolution] = gates.bias_view_check(bias_pairs, development)
            verdict_rows.append(dict(resolution=resolution, arm=arm, dq=b["q"].point, dq_low=b["q"].low,
                                     dq_high=b["q"].high, dbias=b["abs_bias"].point, dbias_low=b["abs_bias"].low,
                                     dbias_high=b["abs_bias"].high, passes=b["passes"]))
        # Case D per angle (thermistor hits through the instrument) and split fibre per probe
        for arm in ARMS:
            view = gates.instrument_view(compared[arm]["D-thermistor-K"])
            for j, label in enumerate(view.labels):
                s, m = view.simulated[:, j], view.measured[:, j]
                ok = np.isfinite(s) & np.isfinite(m)
                hits = np.abs(s[ok] - m[ok]) <= np.maximum(0.25 * np.abs(m[ok]), 0.05)
                angle_rows.append(dict(resolution=resolution, arm=arm, angle=label, n=int(ok.sum()),
                                       hits=int(hits.sum()), r=float(np.corrcoef(s[ok], m[ok])[0, 1]),
                                       bias=float(np.mean(s[ok] - m[ok]))))
            # The 8 narrow-street probes (CASE_D45_EXCESS_DIAGNOSIS.md), through the floor and as mean speed
            raw = compared[arm]["D-thermistor-K"]
            index = [list(np.asarray(raw.ids)).index(p) for p in NARROW]
            for j, label in enumerate(raw.labels):
                m = raw.measured[index, j]
                entry = dict(resolution=resolution, arm=arm, angle=label, measured=float(np.mean(m)))
                for name, c in (("floor", view), ("mean_speed", raw)):
                    s = c.simulated[index, j]
                    entry[f"{name}_mean"] = float(np.mean(s))
                    entry[f"{name}_hits"] = int(np.sum(np.abs(s - m) <= np.maximum(0.25 * np.abs(m), 0.05)))
                narrow_rows.append(entry)
            # Case E per direction, through the floor
            for state in ("before", "after"):
                e = gates.instrument_view(compared[arm][f"E-{state}-thermistor-K"])
                for j, label in enumerate(e.labels):
                    s, m = e.simulated[:, j], e.measured[:, j]
                    ok = np.isfinite(s) & np.isfinite(m)
                    e_rows.append(dict(resolution=resolution, arm=arm, state=state, direction=label, n=int(ok.sum()),
                                       hits=int(np.sum(np.abs(s[ok] - m[ok]) <= np.maximum(0.25 * np.abs(m[ok]), 0.05))),
                                       bias=float(np.mean(s[ok] - m[ok]))))
            sf = compared[arm]["D-split_fibre"]
            ids, angle, sim_uv, meas_uv = split_fibre(records[arm])
            speed_s, speed_m = sf.simulated[:, 0], sf.measured[:, 0]
            speed_ids = list(np.asarray(sf.ids))
            for n, probe in enumerate(ids):
                k = speed_ids.index(probe)
                row = dict(resolution=resolution, arm=arm, probe=int(probe), angle_error=float(angle[n]),
                           direction_hit=bool(angle[n] <= DIRECTION_HIT),
                           speed_measured=float(speed_m[k]), speed_simulated=float(speed_s[k]),
                           speed_hit=bool(abs(speed_s[k] - speed_m[k]) <= max(0.25 * abs(speed_m[k]), 0.05)))
                for c, axis in enumerate("uv"):
                    row[f"{axis}_measured"], row[f"{axis}_simulated"] = float(meas_uv[n, c]), float(sim_uv[n, c])
                    clear = abs(meas_uv[n, c]) >= CLEAR
                    row[f"{axis}_sign"] = (bool(np.sign(meas_uv[n, c]) == np.sign(sim_uv[n, c])) if clear else None)
                probe_rows.append(row)
            for name, row in sorted(compared[arm].items()):
                if row.case == "C" and row.quantity == "K":
                    s = row.scores()
                    c_rows.append(dict(resolution=resolution, arm=arm, comparison=name, q=s["hit_rate"], r=s["r"],
                                       bias=s["bias"], n=int((np.isfinite(row.simulated) & np.isfinite(row.measured)).sum())))
    write_csv("gates.csv", gate_rows)
    write_csv("benefit.csv", verdict_rows)
    write_csv("cost.csv", cost_rows)
    write_csv("d-split-fibre.csv", probe_rows)
    write_csv("d-angles.csv", angle_rows)
    write_csv("d-narrow-streets.csv", narrow_rows)
    write_csv("e-directions.csv", e_rows)
    write_csv("c-heights.csv", c_rows)
    write_csv("identical.csv", identical)

    # report.md
    for arm, v in verdicts.items():
        benefit = v["benefit"]
        passes = not v["harm"] and all(benefit[r]["passes"] for r in RESOLUTIONS) if set(resolutions) == set(RESOLUTIONS) else None
        lines.append(f"## {arm}: {'INCOMPLETE' if passes is None else 'PASS' if passes else 'FAIL'}\n")
        lines.append(f"- Harm: {len(v['harm'])}" + "".join(f"\n  - {h}" for h in v["harm"]))
        lines.append(f"- Not resolvable: {v['unresolvable']}; significant beyond the margin: {len(v['flagged'])}"
                     + "".join(f"\n  - {h}" for h in v["flagged"]))
        for r in resolutions:
            b = benefit[r]
            lines.append(f"- Benefit {r:g} m: mean Δq {fmt(b['q'])}, mean Δ|bias| {fmt(b['abs_bias'])} -> "
                         f"{'PASS' if b['passes'] else 'FAIL'}")
            check = v["operator"][r]
            t = check.benefit["turbulence"]
            lines.append(f"- Operator check {r:g} m: {'OPERATOR-DEPENDENT, refer with both views' if check.dependent else 'consistent'}; "
                         f"benefit on √(|U|² + 2k) Δq {fmt(t['q'])} -> {'PASS' if t['passes'] else 'FAIL'}"
                         + "".join(f"\n  - {name} {score}: floor {fmt(a)}, √(|U|² + 2k) {fmt(c)}"
                                   for name, score, a, c in check.flips))
            bias_view = v["bias_view"][r]
            pooled = bias_view.benefit["pooled"]
            lines.append(f"- Bias views {r:g} m (|bias| per direction gated, pooled second): "
                         f"{'BIAS-VIEW-DEPENDENT, refer with both views' if bias_view.dependent else 'consistent'}; "
                         f"benefit with pooled |bias| Δ|bias| {fmt(pooled['abs_bias'])} -> {'PASS' if pooled['passes'] else 'FAIL'}"
                         + "".join(f"\n  - {name} |bias|: per direction {fmt(a)}, pooled {fmt(c)}"
                                   for name, a, c in bias_view.flips))
        lines.append("")
    lines.append("## Gate table\n\n| Spacing | Arm | Comparison | Kind | Score | Change [95 %] | State |\n|---|---|---|---|---|---|---|")
    for g in gate_rows:
        state = "HARM" if g["harm"] else ("n/r*" if g["significant"] else "n/r") if not g["resolvable"] else "ok"
        lines.append(f"| {g['resolution']:g} | {g['arm']} | {g['comparison']}{' (held out)' if g['held_out'] else ''} | "
                     f"{g['kind']} | {g['score']} | {g['point']:+.3f} [{g['low']:+.3f}, {g['high']:+.3f}] | {state} |")
    lines.append("\n## Case D thermistor per angle (instrument view)\n\n| Spacing | Arm | Angle | Hits | R | Bias |\n|---|---|---|---|---|---|")
    for a in angle_rows:
        lines.append(f"| {a['resolution']:g} | {a['arm']} | {a['angle']} | {a['hits']}/{a['n']} | {a['r']:.3f} | {a['bias']:+.3f} |")
    lines.append("\n## Case D 0° split fibre\n\n| Spacing | Arm | Direction hits | Speed hits | u sign | v sign |\n|---|---|---|---|---|---|")
    for resolution in resolutions:
        for arm in ARMS:
            p = [r for r in probe_rows if r["resolution"] == resolution and r["arm"] == arm]
            u = [r["u_sign"] for r in p if r["u_sign"] is not None]
            v = [r["v_sign"] for r in p if r["v_sign"] is not None]
            lines.append(f"| {resolution:g} | {arm} | {sum(r['direction_hit'] for r in p)}/{len(p)} | "
                         f"{sum(r['speed_hit'] for r in p)}/{len(p)} | {sum(u)}/{len(u)} | {sum(v)}/{len(v)} |")
    lines.append("\n## Case D, the 8 narrow-street probes (1-4, 75-78)\n\n| Spacing | Arm | Angle | Measured | Floor view (hits) | Mean speed (hits) |\n|---|---|---|---|---|---|")
    for a in narrow_rows:
        lines.append(f"| {a['resolution']:g} | {a['arm']} | {a['angle']} | {a['measured']:.3f} | "
                     f"{a['floor_mean']:.3f} ({a['floor_hits']}) | {a['mean_speed_mean']:.3f} ({a['mean_speed_hits']}) |")
    lines.append("\n## Case E hits per direction (floor view), summed over directions\n\n| Spacing | Arm | State | Hits | Mean bias |\n|---|---|---|---|---|")
    for resolution in resolutions:
        for arm in ARMS:
            for state in ("before", "after"):
                rows_ = [e for e in e_rows if e["resolution"] == resolution and e["arm"] == arm and e["state"] == state]
                lines.append(f"| {resolution:g} | {arm} | {state} | {sum(e['hits'] for e in rows_)}/{sum(e['n'] for e in rows_)} | "
                             f"{np.mean([e['bias'] for e in rows_]):+.3f} |")
    lines.append("\n## Held-out C, mean-vector speed\n\n| Spacing | Arm | Comparison | q | R | Bias |\n|---|---|---|---|---|---|")
    for c in c_rows:
        lines.append(f"| {c['resolution']:g} | {c['arm']} | {c['comparison']} | {c['q']:.3f} | {c['r']:.3f} | {c['bias']:+.3f} |")
    lines.append("\n## Comparisons bitwise identical to production\n")
    for resolution in resolutions:
        for arm in ARMS:
            if arm != CONTROL:
                names = [i["comparison"] for i in identical if i["resolution"] == resolution and i["arm"] == arm]
                lines.append(f"- {resolution:g} m {arm}: {len(names)}: {', '.join(names)}")
    lines.append("\n## Cost per arm\n\n| Spacing | Arm | Runs | Total s | Median it | Max peak GiB |\n|---|---|---|---|---|---|")
    for resolution in resolutions:
        for arm in ARMS:
            c = [r for r in cost_rows if r["resolution"] == resolution and r["arm"] == arm]
            lines.append(f"| {resolution:g} | {arm} | {len(c)} | {sum(r['seconds'] for r in c):.0f} | "
                         f"{np.median([r['iterations'] for r in c]):.0f} | {max(r['peak_gib'] for r in c):.2f} |")
    (OUT / "report.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[: 6 * len(verdicts) + 2]))


def write_csv(name, rows):
    if not rows:
        return
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / name, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    one = sub.add_parser("runs")
    one.add_argument("--resolution", type=float, required=True, choices=RESOLUTIONS)
    one.add_argument("--arm", required=True, choices=tuple(ARMS))
    sub.add_parser("campaign")
    rep = sub.add_parser("report")
    rep.add_argument("--resolutions", type=float, nargs="+", default=list(RESOLUTIONS), choices=RESOLUTIONS)
    args = parser.parse_args()
    dict(runs=runs, campaign=campaign, report=report)[args.command](args)


if __name__ == "__main__":
    main()
