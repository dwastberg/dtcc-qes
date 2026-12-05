"""Compare AIJ campaign arms (edge diffusion, canyon fade, tall zone, the default package) with the control.

Gates: by default the revised gates adopted 2026-12-04 (``aij/gates.py``, CASE_D_PLAN.md section 11): a
paired bootstrap over probes; harm only where the 95 % interval excludes zero in the harmful direction
and the change exceeds the practical margin; thermistor rows judged as a thermistor reads (H(|U|)); A, B
and C gated for harm only, D and E for harm and, for a default, a joint benefit. ``--declared-gates``
reproduces the per-row rules below, which the campaigns before 2026-12-04 declared and used.

Earlier campaigns' arms and gates were declared in WAKE_EDGE_FIX_INVESTIGATION.md (G5) before any run.

Arms and gates were declared in WAKE_EDGE_FIX_INVESTIGATION.md (G5) before any run. Run
run_full_validation.py --fast for each arm first, with --output-root OUTPUT/<arm> and the arm's
--parameterization settings (``--commands`` prints them). Then:

    python validation/edge_diffusion_comparison.py --stage fast
    python validation/edge_diffusion_comparison.py --stage grid --solve   # A and B at 2 m and 1 m (V1)
    python validation/edge_diffusion_comparison.py --stage tail --solve   # D, all 16 E directions (V3)

Declared gates (--declared-gates), on the primary arms only (sensitivities are reported, never gated):
  V1 held-out A and B, K: q and R may each fall by at most 0.01, at 2 m and at 1 m.
  V2 development D and E (fast screen): at most 0.01 loss in q, R or FAC2, and at most 0.01 growth in
     |bias|, |FB| or |slope - 1|, on every headline row.
  V3 development tail (D, E with every direction): on the windiest 10 % of measured K, neither the mean
     relative underprediction nor the share more than 20 % too slow may grow.
Case C is held out and only reported. Arms are never chosen on A, B or C.
"""

import argparse
from pathlib import Path

import numpy as np

import run_full_validation as full
from aij import campaigns, compare, gates, runner
from aij.execution import execute

CONTROL = "control"
ARMS = {
    CONTROL: {},
    "0.072": dict(edge_diffusion=.072),
    "0.072-keep": dict(edge_diffusion=.072, edge_diffusion_keep_far_wake=True),
    "0.036": dict(edge_diffusion=.036),
    "0.144": dict(edge_diffusion=.144),
    "0.144-keep": dict(edge_diffusion=.144, edge_diffusion_keep_far_wake=True),
    "0.072-floor": dict(edge_diffusion=.072, edge_diffusion_floor=.5),
    "fade": dict(canyon_end_fade=True),
    "fade-keep": dict(canyon_end_fade=True, edge_diffusion=.072, edge_diffusion_keep_far_wake=True),
    "tall": dict(tall_buildings=1),
    "package": dict(tall_buildings=1, district_background=True, edge_diffusion=.072,
                    edge_diffusion_keep_far_wake=True, canyon_end_fade=True),
    # CASE_D_PLAN.md section 12: the reduced packages (tall zone referenced to the approach flow)
    "PA": dict(tall_buildings=1, edge_diffusion=.072, edge_diffusion_keep_far_wake=True),
    "PB": dict(tall_buildings=1, district_background=True, edge_diffusion=.072, edge_diffusion_keep_far_wake=True),
}
PRIMARY = ("0.072", "0.072-keep")
SCORE_KEYS = ("hit_rate", "r", "fac2", "bias", "fb", "slope")
TITLES = dict(hit_rate="q", r="R", fac2="FAC2", bias="bias", fb="FB", slope="slope")
GRID = (2., 1.)


def options(arm):
    return dict(parameterizations={**full.BASE_PARAMETERIZATIONS, **ARMS[arm]})


def select(stage, arm):
    if stage == "grid":
        return {r: campaigns.ab_baseline(r, **options(arm)) for r in GRID}
    if stage == "tail":
        return {2.: campaigns.baseline(2., **options(arm))}
    if stage == "full-tail":
        return {r: full.specs(r, fast=False, parameterizations=ARMS[arm]) for r in full.RESOLUTIONS}
    fast = stage == "fast"
    return {r: full.specs(r, fast=fast, parameterizations=ARMS[arm])
            for r in (full.FAST_RESOLUTIONS if fast else full.RESOLUTIONS)}


def matched(base, candidate):
    """Require identical observations, directions, measurement values and finite-pair masks."""
    if (base.labels != candidate.labels or base.name != candidate.name
            or not np.array_equal(base.ids, candidate.ids)
            or not np.array_equal(base.directions, candidate.directions)
            or not np.array_equal(base.measured, candidate.measured, equal_nan=True)):
        raise ValueError(f"Unmatched comparison for {base.name}")
    mask = np.isfinite(base.measured) & np.isfinite(base.simulated)
    if not np.any(mask) or not np.array_equal(mask, np.isfinite(candidate.measured) & np.isfinite(candidate.simulated)):
        raise ValueError(f"Unequal or empty probe coverage for {base.name}")
    return mask


def score_losses(base, candidate, keys):
    bad = []
    for key in keys:
        old, new = base[key], candidate[key]
        if key in ("bias", "fb", "slope"):
            target = 1 if key == "slope" else 0
            loss = abs(new - target) - abs(old - target)
        else:
            loss = old - new
        if not np.isfinite(loss):
            raise ValueError(f"Undefined {key} comparison")
        if loss > .01 + 1e-12:
            bad.append(TITLES[key])
    return bad


def tail(comparison, valid):
    measured = comparison.measured[valid]
    simulated = comparison.simulated[valid]
    windy = measured >= np.percentile(measured, 90)
    return (int(windy.sum()), simulated[windy].mean() / measured[windy].mean() - 1,
            (simulated[windy] < .8 * measured[windy]).mean())


def rows(stage, plan, fingerprint):
    out = {}
    for resolution, group in plan.items():
        records = full.load(group, fingerprint)
        if stage == "grid":
            comparisons = [row for case in ("A", "B") for row in compare.isolated(records, case)]
        elif stage in ("tail", "full-tail"):
            comparisons = compare.case_d(records) + compare.case_e_comparisons(records)
        else:
            comparisons = [row for group in full.comparisons(records).values() for row in group]
        for row in comparisons:
            if stage == "tail" and (row.instrument != "thermistor" or row.quantity != "K"):
                continue
            if stage == "full-tail" and (row.instrument != "thermistor" or row.quantity not in ("K", "K_scalar")):
                continue
            if row.case in ("A", "B") and row.quantity != "K":
                continue
            out[resolution, row.name] = row
    return out


TAIL_TOLERANCE = False  # --tail-tolerance: allow max(1/n, 0.01), declared for campaigns after the first


def table(stage, arms, variants, primary=PRIMARY):
    baseline = variants[CONTROL]
    if any(set(group) != set(baseline) for group in variants.values()):
        raise ValueError("Unmatched cases, resolutions, states or quantities")
    failed = {arm: [] for arm in primary if arm in arms}
    lines = []
    for cases, block in ((full.HELD_OUT, "Held out"), (full.DEVELOPMENT, "Development")):
        selected = [(key, row) for key, row in baseline.items() if row.case in cases]
        if not selected:
            continue
        lines += [f"### {block}", ""]
        tail_stage = stage in ("tail", "full-tail")
        columns = (["Tail n", "Relative bias", "Share >20% slow"] if tail_stage else
                   [TITLES[k] for k in (SCORE_KEYS[:2] if cases == full.HELD_OUT else SCORE_KEYS)])
        headings = ["Spacing (m)", "Comparison", "Arm", "Pairs", *columns, "Gate"]
        lines += ["| " + " | ".join(headings) + " |", "|" + "---|" * len(headings)]
        for (resolution, name), base in selected:
            for arm in arms:
                row = variants[arm][resolution, name]
                valid = matched(base, row)
                losses = []
                gated = arm in primary and row.case != "C"
                if tail_stage:
                    n, bias, share = tail(row, valid)
                    _, old_bias, old_share = tail(base, valid)
                    allowance = max(1 / n, .01) if TAIL_TOLERANCE else 0.
                    if gated and min(0., bias) < min(0., old_bias) - allowance:
                        losses.append("mean")
                    if gated and share > old_share + allowance:
                        losses.append("slow share")
                    values = [str(n), f"{bias:.5f}", f"{share:.5f}"]
                else:
                    keys = SCORE_KEYS[:2] if row.case in full.HELD_OUT else SCORE_KEYS
                    actual = row.scores()
                    if gated:
                        losses = score_losses(base.scores(), actual, keys)
                    values = [f"{actual[k]:.5f}" for k in keys]
                status = ("FAIL " + ", ".join(losses) if losses else "PASS") if gated else "—"
                if gated and losses:
                    failed[arm].append((resolution, name, losses))
                fields = [f"{resolution:g}", name, arm, str(valid.sum()), *values, status]
                lines.append("| " + " | ".join(fields) + " |")
        lines.append("")
    return lines, failed


def table_revised(stage, arms, variants, primary=PRIMARY):
    """The revised gates (aij/gates.py) on the primary arms; every other arm is reported the same way."""
    baseline = variants[CONTROL]
    tail_stage = stage in ("tail", "full-tail")
    scores = ("tail_bias", "slow_share") if tail_stage else ("q", "r", "abs_bias")
    lines, verdicts = [], {arm: dict(harm=[], unresolvable=[]) for arm in arms if arm != CONTROL}
    headings = ["Spacing (m)", "Comparison", "Arm", "Pairs", *[f"Δ{name}" for name in scores], "Mean K (reported)"]
    lines += ["| " + " | ".join(headings) + " |", "|" + "---|" * len(headings)]
    development = {arm: {} for arm in arms if arm != CONTROL}
    for (resolution, name), base in sorted(baseline.items()):
        if base.quantity != "K":
            continue  # K_scalar and K_operator rows: the instrument view of K is the gated row
        for arm in arms:
            if arm == CONTROL:
                continue
            row = variants[arm][resolution, name]
            matched(base, row)
            view_base, view_row = gates.instrument_view(base), gates.instrument_view(row)
            changes = gates.paired_changes(view_base, view_row, scores)
            raw = "" if view_base is base else " ".join(
                f"{k} {v.point:+.3f}" for k, v in gates.paired_changes(base, row, scores, resamples=200).items())
            valid = np.isfinite(base.measured) & np.isfinite(base.simulated)
            lines.append(f"| {resolution:g} | {view_base.name} | {arm} | {int(valid.sum())} | "
                         + " | ".join(gates.describe(changes[k]) for k in scores) + f" | {raw} |")
            if arm in primary:
                verdicts[arm]["harm"] += [(resolution, name, k) for k, c in changes.items() if c.harm]
                verdicts[arm]["unresolvable"] += [(resolution, name, k) for k, c in changes.items() if not c.resolvable]
                verdicts[arm].setdefault("flagged", [])
                verdicts[arm]["flagged"] += [(resolution, name, k) for k, c in changes.items()
                                             if not c.resolvable and gates.significant(c)]
            if not tail_stage and base.case in full.DEVELOPMENT and base.instrument == "thermistor":
                development[arm].setdefault(resolution, []).append((view_base, view_row))
    lines.append("")
    for arm, verdict in verdicts.items():
        if arm not in primary:
            continue
        lines.append(f"Primary {arm}: harm on {len(verdict['harm'])} scores"
                     + "".join(f"\n  {r:g} m {name}: {score}" for r, name, score in verdict["harm"]))
        lines.append(f"  not resolvable (reported only): {len(verdict['unresolvable'])}; of these significant beyond "
                     f"the margin: {len(verdict.get('flagged', []))}"
                     + "".join(f"\n    {r:g} m {name}: {score}" for r, name, score in verdict.get("flagged", [])))
        for resolution, pairs in sorted(development[arm].items()):
            b = gates.benefit(pairs)
            q = b["q"]
            lines.append(f"  benefit at {resolution:g} m over {len(pairs)} development rows: mean Δq {q.point:+.3f} "
                         f"[{q.low:+.3f},{q.high:+.3f}] ({'above zero' if q.low > 0 else 'not above zero'}), mean Δ|bias| "
                         f"{gates.describe(b['abs_bias'])} -> {'PASS' if b['passes'] else 'FAIL'}")
    return lines, verdicts


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-root", type=Path, default=full.VALIDATION / "output" / "edge-diffusion")
    parser.add_argument("--stage", choices=("fast", "full", "tail", "grid", "full-tail"))
    parser.add_argument("--arms", nargs="+", choices=tuple(ARMS), help="arms to compare (control is always included)")
    parser.add_argument("--primary", nargs="+", choices=tuple(ARMS), help="gated arms (default: 0.072 and 0.072-keep)")
    parser.add_argument("--tail-tolerance", action="store_true", help="V3 allows max(1/n, 0.01) (declared gates only)")
    parser.add_argument("--declared-gates", action="store_true",
                        help="the per-row rules of the campaigns before 2026-12-04 instead of the revised gates")
    parser.add_argument("--solve", action="store_true", help="execute missing grid or tail runs")
    parser.add_argument("--commands", action="store_true", help="print the run_full_validation.py command per arm")
    args = parser.parse_args()
    if args.commands:
        for arm, settings in ARMS.items():
            extra = " ".join(f"--parameterization {name}={str(value).lower() if isinstance(value, bool) else value}"
                             for name, value in settings.items())
            print(f"python validation/run_full_validation.py --fast --reference-model --output-root {args.output_root / arm} "
                  f"{extra}".rstrip())
        return
    if args.stage is None:
        parser.error("--stage is required")
    global TAIL_TOLERANCE
    TAIL_TOLERANCE = args.tail_tolerance
    if args.solve and args.stage not in ("tail", "grid"):
        parser.error("use run_full_validation.py to execute the fast and full campaigns")
    arms = (CONTROL, *[a for a in (args.arms or ARMS) if a != CONTROL])
    primary = tuple(args.primary or PRIMARY)
    fingerprint = runner.fingerprint()
    plans = {arm: select(args.stage, arm) for arm in arms}
    if args.solve:
        for resolution in plans[CONTROL]:
            for arm, plan in plans.items():
                failed = execute(plan[resolution], args.output_root / arm / "runs", jobs=1)
                if failed:
                    raise SystemExit(f"Failed supplemental runs: {', '.join(s.name for s in failed)}")
    variants = {}
    for arm, plan in plans.items():
        full.RUNS = args.output_root / arm / "runs"
        variants[arm] = rows(args.stage, plan, fingerprint)
    if not args.declared_gates:
        lines, _ = table_revised(args.stage, arms, variants, primary)
        print(f"## AIJ {args.stage} comparison (revised gates, aij/gates.py)\n\nCode fingerprint `{fingerprint}`.\n")
        print("\n".join(lines))
        return
    lines, failed = table(args.stage, arms, variants, primary)
    print(f"## AIJ {args.stage} comparison\n\nCode fingerprint `{fingerprint}`.\n")
    print("\n".join(lines))
    for arm, losses in failed.items():
        print(f"Primary {arm}: {len(losses)} comparisons failing a criterion"
              + "".join(f"\n  {r:g} m {name}: {', '.join(l)}" for r, name, l in losses))


if __name__ == "__main__":
    main()
