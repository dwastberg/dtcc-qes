"""Compare the wake-blend gate campaigns against the control on identical probes.

Run run_full_validation.py for each coefficient first. Use --stage fast to assess
the screen before deciding whether to run --stage full. The tail and grid stages
support --solve to fill their supplemental cache entries. Print Markdown tables,
using full-precision scores for the primary decisions.
"""

import argparse
from pathlib import Path

import numpy as np

import run_full_validation as full
from aij import campaigns, compare, runner
from aij.execution import execute

COEFFICIENTS = (0., .072, .036, .144, .2)
PRIMARY = .072
SCORE_KEYS = ("hit_rate", "r", "fac2", "bias", "fb", "slope")
TITLES = dict(hit_rate="q", r="R", fac2="FAC2", bias="bias", fb="FB", slope="slope")


def select(stage, c):
    options = dict(parameterizations=dict(wake=2, wake_blend=c))
    if stage == "grid":
        return {r: campaigns.ab_baseline(r, **options) for r in (4., 2., 1., .5)}
    if stage == "tail":
        return {2.: campaigns.baseline(2., **options)}
    fast = stage == "fast"
    return {r: full.specs(r, fast=fast, wake_blend=c)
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


def rows(stage, specs, fingerprint):
    out = {}
    for resolution, group in specs.items():
        records = full.load(group, fingerprint)
        if stage == "grid":
            comparisons = [row for case in ("A", "B") for row in compare.isolated(records, case)]
        elif stage == "tail":
            comparisons = compare.case_d(records) + compare.case_e_comparisons(records)
        else:
            comparisons = [row for group in full.comparisons(records).values() for row in group]
        for row in comparisons:
            if stage == "tail" and (row.instrument != "thermistor" or row.quantity != "K"):
                continue
            if row.case in ("A", "B") and row.quantity != "K":
                continue
            out[resolution, row.name] = row
    return out


def table(stage, coefficients, variants):
    baseline = variants[0.]
    if any(set(group) != set(baseline) for group in variants.values()):
        raise ValueError("Unmatched cases, resolutions, states or quantities")
    failed = []
    lines = []
    for cases, block in ((full.HELD_OUT, "Held out"), (full.DEVELOPMENT, "Development")):
        selected = [(key, row) for key, row in baseline.items() if row.case in cases]
        if not selected:
            continue
        lines += [f"### {block}", ""]
        columns = (["Tail n", "Relative bias", "Share >20% slow"] if stage == "tail" else
                   [TITLES[k] for k in (SCORE_KEYS[:2] if cases == full.HELD_OUT else SCORE_KEYS)])
        headings = ["Spacing (m)", "Comparison", "c", "Pairs", *columns, "Primary criterion"]
        lines += ["| " + " | ".join(headings) + " |", "|" + "---|" * len(headings)]
        for (resolution, name), base in selected:
            for c in coefficients:
                row = variants[c][resolution, name]
                valid = matched(base, row)
                losses = []
                gated = (c == PRIMARY and row.case != "C"
                         and (stage != "grid" or resolution in full.RESOLUTIONS))
                if stage == "tail":
                    n, bias, share = tail(row, valid)
                    _, old_bias, old_share = tail(base, valid)
                    if min(0., bias) < min(0., old_bias):
                        losses.append("mean")
                    if share > old_share:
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
                    failed.append((resolution, name, losses))
                fields = [f"{resolution:g}", name, f"{c:g}", str(valid.sum()), *values, status]
                lines.append("| " + " | ".join(fields) + " |")
        lines.append("")
    return lines, failed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", type=Path, default=full.VALIDATION / "output" / "wake-blend")
    parser.add_argument("--stage", choices=("fast", "full", "tail", "grid"), required=True)
    parser.add_argument("--solve", action="store_true", help="execute missing supplemental grid or tail runs")
    parser.add_argument("--primary-only", action="store_true", help="compare the control and primary treatment")
    args = parser.parse_args()
    if args.solve and args.stage not in ("tail", "grid"):
        parser.error("use run_full_validation.py to execute the fast and full campaigns")
    coefficients = COEFFICIENTS[:2] if args.primary_only or args.stage == "grid" else COEFFICIENTS
    fingerprint = runner.fingerprint()
    plans = {c: select(args.stage, c) for c in coefficients}
    if args.solve:
        # Finish each matched spacing before starting the finer, more costly grid.
        for resolution in plans[0.]:
            for c, plan in plans.items():
                directory = args.output_root / f"{c:g}" / "runs"
                failed = execute(plan[resolution], directory, jobs=1)
                if failed:
                    raise SystemExit(f"Failed supplemental runs: {', '.join(s.name for s in failed)}")
    variants = {}
    for c, plan in plans.items():
        full.RUNS = args.output_root / f"{c:g}" / "runs"
        variants[c] = rows(args.stage, plan, fingerprint)
    lines, failed = table(args.stage, coefficients, variants)
    print(f"## AIJ {args.stage} comparison\n\nCode fingerprint `{fingerprint}`.\n")
    print("\n".join(lines))
    print(f"Primary comparisons failing a criterion: {len(failed)}.")


if __name__ == "__main__":
    main()
