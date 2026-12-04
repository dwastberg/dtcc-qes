"""Score QES-Turb's horizontal gradient, local against fixed_8m, on the AIJ cases.

Declared in WAKE_EDGE_FIX_INVESTIGATION.md ("Step 3") before any run. Run both arms first:

    python validation/run_full_validation.py --fast --output-root OUTPUT/local
    python validation/run_full_validation.py --fast --output-root OUTPUT/fixed_8m --horizontal-gradient fixed_8m
    python validation/gradient_comparison.py --stage fast
    python validation/gradient_comparison.py --stage tail --solve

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
from aij import campaigns, compare, runner
from aij.execution import execute

ARMS = ("local", "fixed_8m")
TURBULENT = ("k", "K_scalar")


def select(stage, arm):
    options = dict(parameterizations=dict(full.BASE_PARAMETERIZATIONS), horizontal_gradient=arm)
    if stage == "tail":
        return {2.: campaigns.baseline(2., **options)}
    return {2.: full.specs(2., fast=True, horizontal_gradient=arm)}


def rows(stage, plan, fingerprint):
    out = {}
    for resolution, group in plan.items():
        records = full.load(group, fingerprint)
        if stage == "tail":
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
    parser.add_argument("--stage", choices=("fast", "tail"), required=True)
    parser.add_argument("--solve", action="store_true", help="execute missing tail runs")
    args = parser.parse_args()
    fingerprint = runner.fingerprint()
    plans = {arm: select(args.stage, arm) for arm in ARMS}
    if args.solve:
        for arm, plan in plans.items():
            failed = execute(plan[2.], args.output_root / arm / "runs", jobs=1)
            if failed:
                raise SystemExit(f"Failed runs: {', '.join(s.name for s in failed)}")
    variants = {}
    for arm, plan in plans.items():
        full.RUNS = args.output_root / arm / "runs"
        variants[arm] = rows(args.stage, plan, fingerprint)
    base, new = variants["local"], variants["fixed_8m"]
    if set(base) != set(new):
        raise ValueError("Unmatched comparisons")
    print(f"## AIJ {args.stage}: local vs fixed_8m\n\nCode fingerprint `{fingerprint}`.\n")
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
