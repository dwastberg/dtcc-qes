"""Compare the SOR and MGCG solvers on the AIJ cases: with each other and with the measurements.

Both arms run the shipped model (run_full_validation.PRODUCT, fixed_8m gradient) on all 92 baseline
configurations at 2 m and 1 m, with the baseline's fixed solver work (2000 / 6000 sweeps toward a
1.2e-7 multiplier tolerance, which SOR never reaches and MGCG ends at its arithmetic floor). Only the
solver method differs, so every difference is solver error, not model error.

    python validation/run_full_validation.py --output-root validation/output/solver-method/sor
    python validation/run_full_validation.py --method mgcg --output-root validation/output/solver-method/mgcg
    python validation/solver_method_comparison.py

Sections:
  1. Solver work: sweeps, termination, divergence and time per arm.
  2. Agreement between arms: per-probe |ΔK| (K = speed / reference speed) per case and spacing, beside
     the 2 m -> 1 m change of the SOR arm as the scale of the discretisation error.
  3. Scores against the measurements for each arm (thermistor rows through H(|U|), as gated).
  4. The revised paired-bootstrap gates (aij/gates.py) with MGCG as the candidate against SOR.
"""

import argparse
import statistics
from pathlib import Path

import numpy as np

import edge_diffusion_comparison as edc
import run_full_validation as full
from aij import gates, runner

ROOT = full.VALIDATION / "output" / "solver-method"
METHODS = ("sor", "mgcg")


def plans(method):
    return {r: full.specs(r, fast=False, parameterizations=full.PRODUCT,
                          horizontal_gradient=full.PRODUCT_GRADIENT, method=method) for r in full.RESOLUTIONS}


def load(root, method, fingerprint):
    full.RUNS = root / method / "runs"
    return {r: full.load(specs, fingerprint) for r, specs in plans(method).items()}


def _k(record):
    return np.asarray([np.nan if v is None else v for v in record["probes"]["K"]], float)


def work_lines(records):
    lines = ["## 1. Solver work", "",
             "| Spacing (m) | Method | Runs | Sweeps (median) | Terminations | Max divergence (median, s⁻¹) "
             "| Sweep time (s, sum) | Wall (s, sum) |", "|---|---|---|---|---|---|---|---|"]
    for r in full.RESOLUTIONS:
        for m in METHODS:
            recs = list(records[m][r].values())
            ends = {}
            for rec in recs:
                reason = rec["qualification"]["solver"]["termination_reason"]
                ends[reason] = ends.get(reason, 0) + 1
            lines.append(f"| {r:g} | {m} | {len(recs)} | {statistics.median(x['diagnostics']['iterations'] for x in recs):.0f} | "
                         + ", ".join(f"{k} {v}" for k, v in sorted(ends.items()))
                         + f" | {statistics.median(x['diagnostics']['max_divergence'] for x in recs):.2e} | "
                         f"{sum(x['timings']['native']['sweeps_seconds'] for x in recs):.0f} | "
                         f"{sum(x['wall_seconds'] for x in recs):.0f} |")
    return lines + [""]


def _agreement(a, b):
    d = np.abs(a - b)
    d = d[np.isfinite(d)]
    return d


def agreement_lines(records):
    lines = ["## 2. Agreement between the arms (per probe, K)", "",
             "|ΔK| between MGCG and SOR at the same spacing, beside the SOR change from 2 m to 1 m "
             "(the discretisation scale). K is speed over the reference speed.", "",
             "| Case | Probes | MGCG–SOR 2 m: mean / p95 / max | MGCG–SOR 1 m: mean / p95 / max | "
             "share > 0.01 (1 m) | SOR 2 m→1 m: mean / p95 / max |", "|---|---|---|---|---|---|"]
    fine, coarse = min(full.RESOLUTIONS), max(full.RESOLUTIONS)
    for case in full.CASES:
        per = {}
        for r in full.RESOLUTIONS:
            keys = [k for k in records["sor"][r] if k[0] == case]
            per[r] = np.concatenate([_agreement(_k(records["mgcg"][r][k]), _k(records["sor"][r][k])) for k in keys]) \
                if keys else np.array([])
        keys = [k for k in records["sor"][fine] if k[0] == case and k in records["sor"][coarse]]
        grid = np.concatenate([_agreement(_k(records["sor"][fine][k]), _k(records["sor"][coarse][k])) for k in keys
                               if len(_k(records["sor"][fine][k])) == len(_k(records["sor"][coarse][k]))]) \
            if keys else np.array([])

        def triple(d):
            return "—" if d.size == 0 else f"{d.mean():.4f} / {np.percentile(d, 95):.4f} / {d.max():.4f}"
        share = "—" if per[fine].size == 0 else f"{(per[fine] > 0.01).mean():.3f}"
        lines.append(f"| {case} | {per[fine].size} | {triple(per[coarse])} | {triple(per[fine])} | {share} | {triple(grid)} |")
    return lines + [""]


def score_lines(variants):
    lines = ["## 3. Scores against the measurements", "",
             "Thermistor K rows through H(|U|) (gates.instrument_view); other rows as stored.", "",
             "| Spacing (m) | Comparison | Pairs | q SOR | q MGCG | R SOR | R MGCG | bias SOR | bias MGCG |",
             "|---|---|---|---|---|---|---|---|---|"]
    base, cand = variants[edc.CONTROL], variants["mgcg"]
    for key in sorted(base):
        row_b, row_c = base[key], cand[key]
        if row_b.quantity != "K":
            continue
        valid = edc.matched(row_b, row_c)
        sb, sc = gates.instrument_view(row_b).scores(), gates.instrument_view(row_c).scores()
        lines.append(f"| {key[0]:g} | {gates.instrument_view(row_b).name} | {int(valid.sum())} | "
                     f"{sb['hit_rate']:.3f} | {sc['hit_rate']:.3f} | {sb['r']:.3f} | {sc['r']:.3f} | "
                     f"{sb['bias']:+.3f} | {sc['bias']:+.3f} |")
    return lines + [""]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-root", type=Path, default=ROOT)
    parser.add_argument("--write", type=Path, help="also write the report to this markdown file")
    args = parser.parse_args()
    fingerprint = runner.fingerprint()
    records = {m: load(args.output_root, m, fingerprint) for m in METHODS}
    variants = {}
    for arm, method in ((edc.CONTROL, "sor"), ("mgcg", "mgcg")):
        full.RUNS = args.output_root / method / "runs"
        variants[arm] = edc.rows("full", plans(method), fingerprint)
    gate_lines, verdicts = edc.table_revised("full", (edc.CONTROL, "mgcg"), variants, primary=("mgcg",))
    lines = [f"# AIJ: SOR vs MGCG (shipped model)", "", f"Code fingerprint `{fingerprint}`.", ""]
    lines += work_lines(records) + agreement_lines(records) + score_lines(variants)
    lines += ["## 4. Revised gates, MGCG against SOR", ""] + gate_lines
    text = "\n".join(lines)
    print(text)
    if args.write:
        args.write.write_text(text + "\n")


if __name__ == "__main__":
    main()
