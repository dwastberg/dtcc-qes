"""One eta per process: sample the three demo cases with the experimental alpha build."""
import importlib.util, json, os, sys
import numpy as np
SO = "<alpha-build>/_qes.cpython-313-darwin.so"
if os.environ.get("QES_ALPHA_ETA") is not None or os.environ.get("ALPHA_BUILD") == "1":
    spec = importlib.util.spec_from_file_location("dtcc_qes._qes", SO)
    mod = importlib.util.module_from_spec(spec); sys.modules["dtcc_qes._qes"] = mod; spec.loader.exec_module(mod)
REPO = "/Users/dagwastberg/repos/dtcc/dtcc-qes"
sys.path.insert(0, REPO + "/dtcc-sim-comparison")
import dtcc_qes._qes as q
import error_attribution as ea, reference_check as ref, rerun_current as rr
from case import ROOT
tag = sys.argv[1]
arms = sys.argv[2:] or ["production"]
base = json.loads((ROOT / "output" / "case.json").read_text()); sel = ref.cases(base)
out = {}
for name in ea.CASES:
    case = sel[name]; lay = ref.layout(case)
    for arm in arms:
        r = rr.solve(case, arm)
        vol = ref.qes_volume(r, lay["heights"].max())
        from report import sample_qes
        out[f"{name}|{arm}"] = sample_qes(vol, lay["x"], lay["y"], lay["heights"], 3)
        out[f"{name}|{arm}|div"] = np.array([r.diagnostics.max_divergence if hasattr(r.diagnostics, "max_divergence") else np.nan])
        print(tag, name, arm, "iters", getattr(r.diagnostics, "iterations", None), flush=True)
np.savez_compressed(f"/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison/quality_investigation/results/alpha/{tag}.npz", so=q.__file__, **out)
print("loaded", q.__file__)
