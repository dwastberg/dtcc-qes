"""Where Case D is too slow: thermistor error by direction, distance to the tower, upwind fetch and speed.

    python validation/case_d_diagnosis.py --runs OUTPUT/<arm>/runs [--resolution 2 1] [--parameterization NAME=VALUE ...]

Diagnostic only (no gates). The tower (25 x 25 x 100 m) stands at the origin among 40 x 40 x 10 m blocks.
Rows marked "mirrored copy" in the workbook are not measured and are left out.
"""

import argparse
from pathlib import Path

import numpy as np

import run_full_validation as full
from aij import compare, runner, tables

RINGS = (0., 25., 50., 100., 1e9)
RING_NAMES = ("<25 m", "25-50 m", "50-100 m", ">100 m")


def rows(records, quantity):
    comparison = next(c for c in compare.case_d(records) if c.name == f"D-thermistor-{quantity}")
    points = tables.load_points_d()
    xy = {int(i): p[:2] for i, p in zip(points.ids, points.xyz)}
    radius = np.array([np.hypot(*xy[int(i)]) for i in comparison.ids])
    mirrored = np.asarray(comparison.strata["mirror"]) == "mirrored copy"
    return comparison, radius, mirrored


def describe(comparison, radius, mirrored, label):
    s, m = comparison.simulated, comparison.measured
    valid = np.isfinite(s) & np.isfinite(m) & ~mirrored
    print(f"\n{label}: {int(valid.sum())} measured pairs; mean measured {np.nanmean(np.where(valid, m, np.nan)):.3f}, "
          f"simulated {np.nanmean(np.where(valid, s, np.nan)):.3f}")
    head = "distance to tower   " + "".join(f"{d:>22}" for d in comparison.labels) + f"{'all':>22}"
    print(head)
    for lo, hi, name in zip(RINGS[:-1], RINGS[1:], RING_NAMES):
        cells = []
        for j in list(range(len(comparison.labels))) + [None]:
            ring = (radius[:, None] >= lo) & (radius[:, None] < hi) & valid
            if j is not None:
                ring = ring & (np.arange(s.shape[1]) == j)[None, :]
            n = int(ring.sum())
            if n == 0:
                cells.append(f"{'-':>22}")
                continue
            bias = float(np.mean(s[ring] - m[ring]))
            hit = float(np.mean((np.abs(s[ring] - m[ring]) <= .25 * np.abs(m[ring])) | (np.abs(s[ring] - m[ring]) <= .05)))
            cells.append(f"{f'n{n} b{bias:+.2f} q{hit:.2f}':>22}")
        print(f"{name:<20}" + "".join(cells))
    fetch = comparison.covariates.get("fetch")
    if fetch is not None:
        print("upwind fetch        " + "".join(f"{c:>16}" for c in compare.FETCH_CLASSES))
        f = np.asarray(fetch, dtype=float)
        bins = np.digitize(f, compare.FETCH_BINS)
        cells = []
        for b in range(len(compare.FETCH_CLASSES)):
            sel = (bins == b) & valid
            cells.append(f"{f'n{int(sel.sum())} b{np.mean(s[sel] - m[sel]):+.2f}' if sel.any() else '-':>16}")
        print(f"{'bias':<20}" + "".join(cells))
    thirds = np.nanpercentile(np.where(valid, m, np.nan), [33.3, 66.7])
    for lo, hi, name in ((-np.inf, thirds[0], "slowest third"), (thirds[0], thirds[1], "middle third"), (thirds[1], np.inf, "windiest third")):
        sel = valid & (m >= lo) & (m < hi)
        print(f"  measured {name:15s}: n {int(sel.sum())}, bias {np.mean(s[sel] - m[sel]):+.3f}, mean ratio {np.mean(s[sel] / m[sel]):.3f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--resolution", type=float, nargs="+", default=[2.])
    parser.add_argument("--parameterization", type=full.parameterization, action="append", default=[])
    parser.add_argument("--horizontal-gradient", default="local")
    parser.add_argument("--verify", action="store_true",
                        help="require records of the current code fingerprint (default: read any stored record)")
    args = parser.parse_args()
    full.RUNS = args.runs
    fingerprint = runner.fingerprint()
    for resolution in args.resolution:
        specs = [s for s in full.specs(resolution, False, dict(args.parameterization), args.horizontal_gradient) if s.case == "D"]
        records = full.load(specs, fingerprint) if args.verify else {
            (spec.case, spec.state, spec.label): runner.load(args.runs / spec.case, spec.key) for spec in specs}
        for quantity in ("K", "K_scalar"):
            describe(*rows(records, quantity), f"Case D thermistor {quantity}, {resolution:g} m")


if __name__ == "__main__":
    main()
