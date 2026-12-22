"""Phase 4 of OBLIQUE_CAVITY_PLAN.md rev 3 (information): AIJ D and E on the probe-directions each arm changes.

    PACKAGE_GATE_PHASE=cavity .venv/bin/python dtcc-sim-comparison/oblique_cavity_phase4_changed.py

Reads the phase 4 campaign records (package_gate.py, phase key "cavity"). For the thermistor K comparisons of
D and of E before and after, in the gates' instrument view, a probe-direction counts as changed by an arm when
its simulated value differs from production's by more than THRESHOLD (env PHASE4_THRESHOLD, default 1e-6).
At 1e-6 nearly every E cell counts, because the projection spreads small changes everywhere; a second run
at 0.05 (the hit test's absolute floor, chosen after seeing that, so post hoc) counts material changes.
For the changed cells the script reports the count, the hits (|s - m| <= max(0.25 |m|, 0.05), as package_gate's per-angle table) of production and of
the arm, and the mean |error| of each. It also counts the cells where gated and reflected differ from each other.
Not a gate: the gates are package_gate.py's report.
Output: output/cavity-gate/changed-<threshold>.csv.
"""

import csv
import os
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("PACKAGE_GATE_PHASE", "cavity")
import package_gate as pg  # noqa: E402

THRESHOLD = float(os.environ.get("PHASE4_THRESHOLD", "1e-6"))
COMPARISONS = ("D-thermistor-K", "E-before-thermistor-K", "E-after-thermistor-K")


def hits(s, m):
    return np.abs(s - m) <= np.maximum(0.25 * np.abs(m), 0.05)


def main():
    pg.setup()
    from aij import gates, runner
    fingerprint = runner.fingerprint()
    out = []
    for resolution in pg.RESOLUTIONS:
        views = {}
        for arm in pg.ARMS:
            compared = pg.rows(pg.load(resolution, arm, fingerprint))
            views[arm] = {c: gates.instrument_view(compared[c]) for c in COMPARISONS}
        for c in COMPARISONS:
            base = views[pg.CONTROL][c]
            m = base.measured
            ok = np.isfinite(m) & np.isfinite(base.simulated)
            between = ok & (np.abs(views["gated"][c].simulated - views["reflected"][c].simulated) > THRESHOLD)
            for arm in pg.ARMS:
                if arm == pg.CONTROL:
                    continue
                s = views[arm][c].simulated
                changed = ok & (np.abs(s - base.simulated) > THRESHOLD)
                for label, sel in (("changed", changed), ("gated_vs_reflected_differ", between)):
                    row = dict(resolution=resolution, comparison=c, arm=arm, cells=label, n=int(sel.sum()),
                               directions=int(sel.any(0).sum()),
                               hits_production=int(hits(base.simulated[sel], m[sel]).sum()),
                               hits_arm=int(hits(s[sel], m[sel]).sum()),
                               abs_error_production=float(np.mean(np.abs(base.simulated[sel] - m[sel]))) if sel.any() else np.nan,
                               abs_error_arm=float(np.mean(np.abs(s[sel] - m[sel]))) if sel.any() else np.nan)
                    out.append(row)
                    print(row, flush=True)
    pg.write_csv(f"changed-{THRESHOLD:g}.csv", out)


if __name__ == "__main__":
    main()
