"""Score QES-Turb's horizontal gradient, local against fixed_8m, on the AIJ cases.

Declared in WAKE_EDGE_FIX_INVESTIGATION.md ("Step 3") before any run. Run both arms first:

    python validation/run_full_validation.py --fast --reference-model --output-root OUTPUT/local
    python validation/run_full_validation.py --fast --reference-model --output-root OUTPUT/fixed_8m --horizontal-gradient fixed_8m
    python validation/gradient_comparison.py --stage fast
    python validation/gradient_comparison.py --stage tail --solve

Section 13 of CASE_D_PLAN.md (the combined check) compares other arms the same way:

    python validation/gradient_comparison.py --stage full --base local --candidate PB-T8 --mean-reference PB

``--mean-reference`` names the arm whose mean-speed comparisons the candidate must match bitwise (by
default the base: fixed_8m changes only the turbulence).

Gates: by default the revised gates (aij/gates.py, CASE_D_PLAN.md section 11) on the turbulence-inclusive
rows (k, K_scalar), which are already what a scalar instrument reads; ``--declared-gates`` gives the T1-T3
rules below, declared for the first campaign.

fixed_8m changes only the turbulence, so every mean-speed comparison (A/B U, W, |U|; C; D and E K) must
be bitwise identical between the arms (M). Gates on fixed_8m:
  T1 held-out A and B k/U_H^2: q and R may each fall by at most 0.01.
  T2 development D and E turbulence-inclusive speed (D thermistor √(|U|²+2k), E before/after
     √(|U|²+2k)): at most 0.01 loss in q, R or FAC2 and at most 0.01 growth in |bias|, |FB|, |slope - 1|.
  T3 the same rows on the windiest 10 % with every direction: the mean relative underprediction and the
     share more than 20 % too slow may each worsen by at most one observation's worth (1/n) or 0.01.
"""

import argparse
from pathlib import Path

import numpy as np

import edge_diffusion_comparison as edc
import run_full_validation as full
from aij import campaigns, compare, gates, runner
from aij.execution import execute

# arm: (parameterizations on top of the base ones, horizontal gradient); each arm's runs are in OUTPUT/<arm>/runs
ARMS = {
    "local": ({}, "local"),
    "fixed_8m": ({}, "fixed_8m"),
    "PB": (edc.ARMS["PB"], "local"),
    "PB-T8": (edc.ARMS["PB"], "fixed_8m"),
}
TURBULENT = ("k", "K_scalar")


def select(stage, arm):
    settings, gradient = ARMS[arm]
    options = dict(parameterizations={**full.BASE_PARAMETERIZATIONS, **settings}, horizontal_gradient=gradient)
    if stage == "tail":
        return {2.: campaigns.baseline(2., **options)}
    if stage in ("full", "full-tail"):
        return {r: full.specs(r, fast=False, parameterizations=settings, horizontal_gradient=gradient)
                for r in full.RESOLUTIONS}
    return {2.: full.specs(2., fast=True, parameterizations=settings, horizontal_gradient=gradient)}


def rows(stage, plan, fingerprint):
    out = {}
    for resolution, group in plan.items():
        records = full.load(group, fingerprint)
        if stage in ("tail", "full-tail"):
            comparisons = compare.case_d(records) + compare.case_e_comparisons(records)
            comparisons = [r for r in comparisons if r.instrument == "thermistor" and r.quantity == "K_scalar"]
        else:
            comparisons = [row for group in full.comparisons(records).values() for row in group]
        for row in comparisons:
            out[resolution, row.name] = row
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-root", type=Path, default=full.VALIDATION / "output" / "gradient")
    parser.add_argument("--stage", choices=("fast", "tail", "full", "full-tail"), required=True)
    parser.add_argument("--solve", action="store_true", help="execute missing tail runs")
    parser.add_argument("--declared-gates", action="store_true", help="the T1-T3 rules of the first campaign")
    parser.add_argument("--base", choices=tuple(ARMS), default="local")
    parser.add_argument("--candidate", choices=tuple(ARMS), default="fixed_8m")
    parser.add_argument("--mean-reference", choices=tuple(ARMS),
                        help="arm whose mean-speed comparisons the candidate must match bitwise (default: the base)")
    args = parser.parse_args()
    if args.declared_gates and (args.base, args.candidate) != ("local", "fixed_8m"):
        parser.error("--declared-gates applies to local against fixed_8m only")
    reference = args.mean_reference or args.base
    fingerprint = runner.fingerprint()
    plans = {arm: select(args.stage, arm) for arm in dict.fromkeys((args.base, args.candidate, reference))}
    if args.solve:
        for arm, plan in plans.items():
            failed = execute(plan[2.], args.output_root / arm / "runs", jobs=1)
            if failed:
                raise SystemExit(f"Failed runs: {', '.join(s.name for s in failed)}")
    variants = {}
    for arm, plan in plans.items():
        full.RUNS = args.output_root / arm / "runs"
        variants[arm] = rows(args.stage, plan, fingerprint)
    base, new, mean_base = variants[args.base], variants[args.candidate], variants[reference]
    if set(base) != set(new) or set(mean_base) != set(new):
        raise ValueError("Unmatched comparisons")
    print(f"## AIJ {args.stage}: {args.base} vs {args.candidate} (mean speeds against {reference})\n\n"
          f"Code fingerprint `{fingerprint}`.\n")
    if not args.declared_gates:
        tail_stage = args.stage in ("tail", "full-tail")
        scores = ("tail_bias", "slow_share") if tail_stage else ("q", "r", "abs_bias")
        harm, changed, development = [], [], {}
        print("| Spacing (m) | Comparison | Pairs | " + " | ".join(f"Δ{s}" for s in scores) + " |\n|" + "---|" * (len(scores) + 3))
        for key in sorted(base):
            b, n = base[key], new[key]
            edc.matched(b, n)
            if n.quantity not in TURBULENT:
                if not np.array_equal(mean_base[key].simulated, n.simulated, equal_nan=True):
                    changed.append(f"{key[0]:g} m {key[1]}")
                continue
            c = gates.paired_changes(b, n, scores)
            print(f"| {key[0]:g} | {key[1]} | {int((np.isfinite(b.measured) & np.isfinite(b.simulated)).sum())} | "
                  + " | ".join(gates.describe(c[s]) for s in scores) + " |")
            harm += [f"{key[0]:g} m {key[1]}: {s}" for s in scores if c[s].harm]
            if not tail_stage and n.case in full.DEVELOPMENT and n.instrument == "thermistor" and n.quantity == "K_scalar":
                development.setdefault(key[0], []).append((b, n))
        print(f"\nM: mean-speed comparisons differing from {reference}: {len(changed)}" + "".join(f"\n  {c}" for c in changed[:20]))
        print(f"Harm: {len(harm)}" + "".join(f"\n  {h}" for h in harm))
        for resolution, pairs in sorted(development.items()):
            b = gates.benefit(pairs)
            print(f"Benefit at {resolution:g} m over {len(pairs)} development K_scalar rows: mean Δq {b['q'].point:+.3f} "
                  f"[{b['q'].low:+.3f},{b['q'].high:+.3f}], mean Δ|bias| {gates.describe(b['abs_bias'])} -> "
                  f"{'PASS' if b['passes'] else 'FAIL'}")
        return
    failed, mean_changed = [], []
    headings = ["Comparison", "Pairs", "Arm", "q", "R", "FAC2", "bias", "FB", "slope", "Gate"]
    lines = ["| " + " | ".join(headings) + " |", "|" + "---|" * len(headings)]
    for key in sorted(base):
        b, n = base[key], new[key]
        valid = edc.matched(b, n)
        turbulent = n.quantity in TURBULENT
        if not turbulent and not np.array_equal(b.simulated, n.simulated, equal_nan=True):
            mean_changed.append(key[1])
        if args.stage == "tail":
            count, bias, share = edc.tail(n, valid)
            _, old_bias, old_share = edc.tail(b, valid)
            allowance = max(1 / count, .01)
            losses = (["mean"] if min(0., bias) < min(0., old_bias) - allowance else []) + (
                ["slow share"] if share > old_share + allowance else [])
            lines.append(f"| {key[1]} | {valid.sum()} | windy n {count} | relative bias {old_bias:+.5f} → {bias:+.5f} | "
                         f"share >20% slow {old_share:.5f} → {share:.5f} | | | | | "
                         f"{'FAIL ' + ', '.join(losses) if losses else 'PASS'} |")
            if losses:
                failed.append((key[1], losses))
            continue
        gated = turbulent and n.case != "C"
        keys = edc.SCORE_KEYS[:2] if n.case in full.HELD_OUT else edc.SCORE_KEYS
        losses = edc.score_losses(b.scores(), n.scores(), keys) if gated else []
        if gated and losses:
            failed.append((key[1], losses))
        for arm, row in (("local", b), ("fixed_8m", n)):
            s = row.scores()
            status = "" if arm == "local" else ("FAIL " + ", ".join(losses) if losses else "PASS") if gated else "—"
            lines.append(f"| {key[1]} | {valid.sum()} | {arm} | " + " | ".join(f"{s[k]:.5f}" for k in edc.SCORE_KEYS)
                         + f" | {status} |")
    print("\n".join(lines))
    print(f"\nM: mean-speed comparisons that changed: {len(mean_changed)}" + (f" ({', '.join(mean_changed)})" if mean_changed else ""))
    print(f"Gated comparisons failing: {len(failed)}" + "".join(f"\n  {name}: {', '.join(l)}" for name, l in failed))


if __name__ == "__main__":
    main()
