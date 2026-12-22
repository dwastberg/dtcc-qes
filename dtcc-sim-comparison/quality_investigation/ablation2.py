import json, sys, numpy as np
REPO = "/Users/dagwastberg/repos/dtcc/dtcc-qes"
sys.path.insert(0, REPO + "/dtcc-sim-comparison")
import error_attribution as ea, reference_check as ref, rerun_current as rr
from case import ROOT
from report import sample_qes
ARMS0 = {
    "production": {},
    "no_rooftop": dict(rooftop=0),
    "no_upwind": dict(upwind_cavity=0),
    "no_sidewall": dict(sidewall=0),
    "no_canyon": dict(street_canyon=0),
    "wake1": dict(wake=1),
    "wake3": dict(wake=3),
    "legacy_package": dict(tall_buildings=0, edge_diffusion=0, edge_diffusion_keep_far_wake=False, district_background=False),
    "bare": dict(wake=0, rooftop=0, street_canyon=0, sidewall=0, upwind_cavity=0),
}
ARMS = {
    "spread_far_wake": dict(edge_diffusion_keep_far_wake=False),
    "wake_blend": dict(wake_blend=0.072, tall_buildings=0, edge_diffusion=0, edge_diffusion_keep_far_wake=False, district_background=False),
    "wake3_tall": dict(wake=3, tall_buildings=1),
    "wake3_legacy": dict(wake=3, tall_buildings=0, edge_diffusion=0, edge_diffusion_keep_far_wake=False, district_background=False),
}
rr.ARMS.update(ARMS)
base = json.loads((ROOT / "output" / "case.json").read_text()); sel = ref.cases(base)
out = {}
for name in ea.CASES:
    case = sel[name]; lay = ref.layout(case)
    for arm in ARMS:
        r = rr.solve(case, arm)
        out[f"{name}|{arm}"] = sample_qes(ref.qes_volume(r, lay["heights"].max()), lay["x"], lay["y"], lay["heights"], 3)
        print(name, arm, flush=True)
np.savez_compressed("/Users/dagwastberg/repos/dtcc/dtcc-qes/dtcc-sim-comparison/quality_investigation/results/ablation2.npz", **out)
