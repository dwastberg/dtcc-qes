import os, sys
import numpy as np
os.environ["PACKAGE_GATE_PHASE"] = "5c"
sys.path.insert(0, "/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison")
import package_gate as pg
pg.setup()
from aij import runner
import run_full_validation as full
def load(res, arm):
    out = {}
    for spec in pg.specs(res):
        r = runner.load(pg.RUNS / arm / spec.case, spec.key)
        if r is None: raise SystemExit(f"missing {spec.name}")
        out[spec.case, spec.state, spec.label] = r
    return out
rec = load(2.0, "production")
groups = full.comparisons(rec)
for g, rows in groups.items():
    r = rows[0]
    print(g, len(rows), r.name, [a for a in vars(r)] if hasattr(r, "__dict__") else r._fields if hasattr(r, "_fields") else dir(r)[:30])
print()
for g, rows in groups.items():
    for r in rows:
        cov = r.covariates if isinstance(r.covariates, dict) else {}
        print(r.name, r.quantity, r.instrument, np.shape(r.simulated), np.shape(r.measured), {k: np.shape(v) for k, v in cov.items()}, r.strata if not hasattr(r.strata, "shape") else r.strata.shape)
print("\n==== bias by stratum (sim - meas), ratio median(sim/meas)")
for g, rows in groups.items():
    for r in rows:
        if r.quantity not in ("K",) or r.case not in ("C", "D", "E"): continue
        s, m = np.asarray(r.simulated, float), np.asarray(r.measured, float)
        for key in ("wall", "fetch", "speed"):
            if key not in r.strata: continue
            st = np.asarray(r.strata[key]); labels = sorted(set(st.ravel()) - {None, ""}, key=str)
            parts = []
            for lab in labels:
                mk = (st == lab) & np.isfinite(s) & np.isfinite(m) & (m > 0)
                if mk.sum() < 8: continue
                parts.append(f"{lab}: n={mk.sum()} bias={np.mean(s[mk]-m[mk]):+.3f} ratio={np.median(s[mk]/m[mk]):.2f}")
            print(r.name, key, " | ".join(parts))
