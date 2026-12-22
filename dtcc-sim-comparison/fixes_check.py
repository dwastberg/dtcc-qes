"""Direction against dtcc-sim before and after the bound clamp and the courtyard fix (CANYON_CAVITY_OPTIONS.md,
"Re-check after the bound clamp and the courtyard fix").

    <venv of the build before>/bin/python dtcc-sim-comparison/fixes_check.py solve --tag before
    .venv/bin/python dtcc-sim-comparison/fixes_check.py solve --tag after
    .venv/bin/python dtcc-sim-comparison/fixes_check.py analyse
    .venv/bin/python dtcc-sim-comparison/fixes_check.py aij --before ../dtcc-qes-before   # after both campaigns

Each build runs the default model (the package) at 1 m on the 8 reference cases and the demo case, as
rerun_current.py does for its production arm. The planes go to qes-fixes-<tag>.npz beside each reference case
and the demo to output/fixes-check/demo-<tag>/. ``analyse`` scores "after" against "before" with
reference_check's robustness rule (direction first, speed information only). ``aij`` runs package_gate.py's
report for each arm of the ``fixes`` campaign with the before build's records as the control, so the gates
read "after against before" (output/fixes-check/aij/<arm>/).
"""

import argparse
import csv
from dataclasses import asdict
import json
import os
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "validation"))

import reference_check as ref  # noqa: E402
import rerun_current  # noqa: E402
from case import ROOT, case_id  # noqa: E402

OUT = ROOT / "output" / "fixes-check"
TAGS = ("before", "after")


def solve(args):
    from dtcc_qes import _qes
    from report import sample_qes, write_report
    from solvers import save_npz
    from case import HEIGHTS

    revision = _qes.solver_policy_revision
    print("build", revision, flush=True)
    base = json.loads((ROOT / "output" / "case.json").read_text())
    for name, case in ref.cases(base).items():
        folder = ref.REFERENCE / name
        if not folder.is_dir():
            continue
        lay = ref.layout(case)
        path = folder / f"qes-fixes-{args.tag}.npz"
        identity = dict(case_id=case_id(case), grid=ref.grid_hash(lay), revision=revision)
        if path.is_file():
            with np.load(path, allow_pickle=False) as old:
                if json.loads(str(old["identity"])) == identity:
                    print("Done", name, flush=True)
                    continue
        result = rerun_current.solve(case, "production")  # the default model
        volume = ref.qes_volume(result, max(lay["heights"].max(), ref.PROFILE_HEIGHTS.max()))
        arrays = {f"plane_{args.tag}": sample_qes(volume, lay["x"], lay["y"], lay["heights"], 3)}
        if lay["street"]:
            arrays[f"profile_{args.tag}"] = sample_qes(volume, [ref.PROFILE_X], list(ref.PROFILE_Y),
                                                       ref.PROFILE_HEIGHTS, 3)[:, :, 0]
        np.savez_compressed(path, identity=json.dumps(identity), **arrays)
        print("Saved", path, flush=True)
    folder = OUT / f"demo-{args.tag}"
    folder.mkdir(parents=True, exist_ok=True)
    for name in ("case.json", "sim.npz"):
        link = folder / name
        if not link.exists():
            link.symlink_to(ROOT / "output" / name)
    result = rerun_current.solve(base, "production")
    save_npz(folder / "qes.npz", case_id=case_id(base), x=result.x + np.float64(result.origin[0]),
             y=result.y + np.float64(result.origin[1]), z=result.z, velocity=result.velocity,
             fluid=~result.solid_mask, diagnostics=json.dumps(asdict(result.diagnostics), allow_nan=False))
    (folder / "revision.txt").write_text(revision + "\n")
    del result
    write_report(base, folder, HEIGHTS, 2.0, 0.5)
    print("Demo", args.tag, "done", flush=True)


def analyse(_args):
    OUT.mkdir(parents=True, exist_ok=True)
    changes = []
    for folder in sorted(ref.REFERENCE.iterdir()):
        paths = [folder / f"qes-fixes-{tag}.npz" for tag in TAGS]
        if not all(p.is_file() for p in paths):
            continue
        merged, identities = {}, []
        for path in paths:
            with np.load(path, allow_pickle=False) as data:
                identities.append(json.loads(str(data["identity"])))
                merged.update({k: data[k] for k in data.files if k != "identity"})
        if identities[0]["case_id"] != identities[1]["case_id"]:
            raise ValueError(f"{folder.name}: the two builds ran different cases")
        np.savez_compressed(folder / "qes-fixes.npz", identity=json.dumps(dict(case_id=identities[0]["case_id"])),
                            **merged)
        before, after = merged["plane_before"], merged["plane_after"]
        finite = np.isfinite(before) & np.isfinite(after)
        difference = np.abs(after - before)[finite]
        changes.append(dict(case=folder.name, revision_before=identities[0]["revision"][:8],
                            revision_after=identities[1]["revision"][:8], identical=bool(not difference.any()),
                            max_abs_m_s=float(difference.max()), mean_abs_m_s=float(difference.mean()),
                            masks_equal=bool(np.array_equal(np.isfinite(before), np.isfinite(after)))))
    ref.write_csv(OUT / "plane-changes.csv", changes)
    for row in changes:
        print(row)
    ref.analyse(argparse.Namespace(reference=ref.REFERENCE, minimum_effect=ref.MINIMUM_EFFECT,
                                   qes_file="qes-fixes.npz", pairs=(("after", "before"),), output=OUT / "reference"))
    rows = []
    for tag in TAGS:
        path = OUT / f"demo-{tag}" / "summary.csv"
        if path.is_file():
            rows += [dict(build=tag, **row) for row in csv.DictReader(path.open())]
    if rows:
        ref.write_csv(OUT / "demo-summary.csv", rows)


def aij(args):
    os.environ["PACKAGE_GATE_PHASE"] = "fixes"
    import package_gate as pg

    original_arms, original_verify = dict(pg.ARMS), pg.verify
    sources = {"before": Path(args.before).resolve() / "dtcc-sim-comparison" / "output" / "fixes-gate" / "runs",
               "after": pg.RUNS}

    class Arms(dict):
        def __missing__(self, key):  # verify() looks settings up by the plain arm name
            return original_arms[key]

    def load(resolution, name, _fingerprint):
        from aij import runner
        build, arm = name.split(":")
        out, fingerprints = {}, set()
        for spec in pg.specs(resolution):
            record = runner.load(sources[build] / arm / spec.case, spec.key)
            fingerprints.add(record["fingerprint"])
            original_verify(record, spec, arm, record["fingerprint"])
            out[spec.case, spec.state, spec.label] = record
        if len(fingerprints) != 1:
            raise ValueError(f"{name}: records from {len(fingerprints)} code fingerprints")
        print(name, f"{resolution:g} m", "fingerprint", fingerprints.pop(), flush=True)
        return out

    pg.load = load
    for arm in original_arms:
        pg.ARMS = Arms({f"before:{arm}": original_arms[arm], f"after:{arm}": original_arms[arm]})
        pg.CONTROL = f"before:{arm}"
        pg.OUT = OUT / "aij" / arm
        pg.report(argparse.Namespace(resolutions=list(pg.RESOLUTIONS)))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("task", choices=("solve", "analyse", "aij"))
    parser.add_argument("--tag", choices=TAGS)
    parser.add_argument("--before", help="the worktree of the build before the fixes (aij)")
    args = parser.parse_args()
    if args.task == "solve" and not args.tag:
        parser.error("solve needs --tag")
    globals()[args.task](args)


if __name__ == "__main__":
    main()
