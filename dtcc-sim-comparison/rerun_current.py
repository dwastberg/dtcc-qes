"""Rerun the dtcc-sim comparisons with the installed build and the canyon arms of phases 3, 5 and 5b.

    .venv/bin/python dtcc-sim-comparison/rerun_current.py reference   # 8 reference cases x arms (qes-current.npz)
    .venv/bin/python dtcc-sim-comparison/rerun_current.py demo        # demo report and figures per arm
    .venv/bin/python dtcc-sim-comparison/rerun_current.py analyse     # scores, verdicts, tables

The saved prototype results (qes.npz, output/figures, output/reference/*.csv) are left as they are; the
rerun writes qes-current.npz beside each case and everything else under output/rerun-current/.
Direction is primary, speed is information only (as in reference_check.py).
"""

import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import reference_check as ref  # noqa: E402
from case import ROOT, case_id  # noqa: E402

OUT = ROOT / "output" / "rerun-current"
ARMS = {
    "production": {},
    "phase3_package": dict(along_street_projection="signed", canyon_vortex="closed_loop_v1"),
    "phase5_package": dict(canyon_search="street_axis_v1", along_street_profile="mw_v1"),
    "phase5_search": dict(canyon_search="street_axis_v1"),
    "phase5b_bound": dict(canyon_search="street_axis_v1", along_street_profile="mw_cap_v1"),
    "signed": dict(along_street_projection="signed"),
    "phase5c_signed_bound": dict(along_street_projection="signed", canyon_search="street_axis_v1",
                                 along_street_profile="mw_cap_v1"),
}
PAIRS = tuple((arm, "production") for arm in ARMS if arm != "production")


def solve(case, arm, run=False):
    from dtcc_qes import wind

    from case import flat_city
    from solvers import qes_profile

    options = dict(resolution=1.0, bounds=tuple(case["domain"]), terrain=case["domain"][2],
                   footprints=wind.Footprints(fallback="tallest"), height_policy="allow_estimated",
                   parameterizations=wind.Parameterizations(**ARMS[arm]), solver=wind.Solver(raise_on_failure=True))
    with wind.prepare(flat_city(case), qes_profile(case), **options) as model:
        result = model.run(qes_profile(case))
    if not result.diagnostics.converged:
        raise RuntimeError(f"Unconverged {arm}")
    return result


def reference(args):
    from report import sample_qes

    base = json.loads((ROOT / "output" / "case.json").read_text())
    selected = ref.cases(base)
    if args.only:
        selected = {n: c for n, c in selected.items() if n in args.only}
    for name, case in selected.items():
        folder = ref.REFERENCE / name
        if not folder.is_dir():
            print("No dtcc-sim result for", name, flush=True)
            continue
        lay = ref.layout(case)
        path = folder / "qes-current.npz"
        identity = dict(case_id=case_id(case), grid=ref.grid_hash(lay), arms=list(ARMS))
        if path.is_file():
            with np.load(path, allow_pickle=False) as old:
                if json.loads(str(old["identity"])) == identity:
                    print("Done", name, flush=True)
                    continue
        arrays = {}
        for arm in ARMS:
            result = solve(case, arm)
            volume = ref.qes_volume(result, max(lay["heights"].max(), ref.PROFILE_HEIGHTS.max()))
            arrays[f"plane_{arm}"] = sample_qes(volume, lay["x"], lay["y"], lay["heights"], 3)
            if lay["street"]:
                arrays[f"profile_{arm}"] = sample_qes(volume, [ref.PROFILE_X], list(ref.PROFILE_Y),
                                                      ref.PROFILE_HEIGHTS, 3)[:, :, 0]
            print(name, arm, "converged", flush=True)
            del result, volume
        np.savez_compressed(path, identity=json.dumps(identity), **arrays)
        print("Saved", path, flush=True)


def demo(args):
    from solvers import save_npz
    from dataclasses import asdict
    from report import write_report
    from case import HEIGHTS

    case_path = ROOT / "output" / "case.json"
    case = json.loads(case_path.read_text())
    for arm in args.arms or ARMS:
        folder = OUT / "demo" / arm
        folder.mkdir(parents=True, exist_ok=True)
        for name in ("case.json", "sim.npz"):
            link = folder / name
            if not link.exists():
                link.symlink_to(ROOT / "output" / name)
        if not (folder / "qes.npz").is_file():
            result = solve(case, arm)
            save_npz(folder / "qes.npz", case_id=case_id(case), x=result.x + np.float64(result.origin[0]),
                     y=result.y + np.float64(result.origin[1]), z=result.z, velocity=result.velocity,
                     fluid=~result.solid_mask, diagnostics=json.dumps(asdict(result.diagnostics), allow_nan=False))
            del result
        write_report(case, folder, HEIGHTS, 2.0, 0.5)
        subprocess.run([sys.executable, str(HERE / "figures.py"), "--work-dir", str(folder)], check=True)
        print("Demo", arm, "done", flush=True)


def analyse(args):
    OUT.mkdir(parents=True, exist_ok=True)
    ref.analyse(SimpleNamespace(reference=ref.REFERENCE, minimum_effect=ref.MINIMUM_EFFECT, qes_file="qes-current.npz",
                                pairs=PAIRS, output=OUT / "reference"))
    # Production now against the prototype's production planes of 2026-12-17/18.
    rows = []
    for folder in sorted(ref.REFERENCE.iterdir()):
        old, new = folder / "qes.npz", folder / "qes-current.npz"
        if not (old.is_file() and new.is_file()):
            continue
        with np.load(old) as a, np.load(new) as b:
            before, after = a["plane_original_100"], b["plane_production"]
        finite = np.isfinite(before) & np.isfinite(after)
        rows.append(dict(case=folder.name, max_abs_m_s=float(np.abs(after - before)[finite].max()),
                         masks_equal=bool(np.array_equal(np.isfinite(before), np.isfinite(after)))))
    with (OUT / "production-vs-prototype.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(rows)
    # Demo summaries side by side
    demo_rows = []
    for arm in ARMS:
        path = OUT / "demo" / arm / "summary.csv"
        if path.is_file():
            for row in csv.DictReader(path.open()):
                demo_rows.append(dict(arm=arm, **row))
    old = ROOT / "output" / "summary.csv"
    for row in csv.DictReader(old.open()):
        demo_rows.append(dict(arm="saved 2026-12-17", **row))
    if demo_rows:
        with (OUT / "demo-summary.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(demo_rows[0]))
            writer.writeheader()
            writer.writerows(demo_rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("task", choices=("reference", "demo", "analyse"))
    parser.add_argument("--only", nargs="+")
    parser.add_argument("--arms", nargs="+", choices=list(ARMS))
    args = parser.parse_args()
    if "QES_CURL" in os.environ or "GAP_SIGNED_ALONG" in os.environ:
        raise RuntimeError("Clear the prototype environment variables first")
    sys.path.insert(0, str(ROOT.parent / ".worktrees" / "openfoam-slope" / "validation"))
    globals()[args.task](args)


if __name__ == "__main__":
    main()
