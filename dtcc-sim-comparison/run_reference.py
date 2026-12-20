#!/usr/bin/env python3
"""Run the dtcc-sim reference campaign for the street-canyon direction check.

Copy this file, reference_cases.py, export_dtcc_sim.py and the demo case.json into
one directory on the dtcc-sim machine. In the dtcc-sim environment, run

    python run_reference.py                 # every run, in priority order
    python run_reference.py --list          # show the matrix and what is done
    python run_reference.py --only street+30
    python run_reference.py --dry-run       # write the case files only
    python run_reference.py --smoke         # one coarse street solve to check the setup

Results go to reference/<case>/<mesh>/sim.npz beside case.json. Finished runs are
skipped, so the command can be interrupted and restarted. Copy the whole reference/
directory back to dtcc-sim-comparison/output/reference/ for reference_check.py.
"""

import argparse
import json
from pathlib import Path
import sys
import time
import traceback

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import reference_cases as rc  # noqa: E402
from export_dtcc_sim import case_id  # noqa: E402


def finished(path, case, size):
    if not path.is_file():
        return False
    with np.load(path, allow_pickle=False) as data:
        return str(data["case_id"]) == case_id(case) and float(data["mesh_max_size"]) == size


# dtcc-sim caps every linear solve at 500 iterations with rtol 1e-10. Finer meshes and
# oblique inflow can need more for the initial Stokes solve while still converging
# steadily (street+30 at 6.25 m: 7e-5 at iteration 475, target 5.5e-6). Retry once
# with a higher cap. Any petsc_options also disable dtcc-sim's adaptive Newton linear
# tolerance, so the default settings are always tried first.
RETRY_OPTIONS = {"ksp_max_it": 2000}


def linear_limit(error):
    """Whether dtcc-sim stopped because a linear solve hit its iteration cap."""
    text = str(error)
    return "Stationary flow solve failed" in text and "'linear_reason': -3" in text


def solve(case, directory, size, export=None):
    """Solve with the default settings, then once more with a higher linear cap if needed."""
    if export is None:
        from export_dtcc_sim import export_sim as export
    try:
        export(case, directory, size)
        return None
    except RuntimeError as error:
        if not linear_limit(error):
            raise
        print(f"Linear iteration limit reached; retrying with {RETRY_OPTIONS}: {error}", flush=True)
    export(case, directory, size, petsc_options=RETRY_OPTIONS)
    return RETRY_OPTIONS


def write_case(directory, case):
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / "case.json"
    text = json.dumps(case, indent=2, allow_nan=False) + "\n"
    if path.is_file() and path.read_text() != text:
        raise ValueError(f"{path} holds a different case. Move it away before rerunning.")
    path.write_text(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", type=Path, default=HERE / "case.json", help="Demo case.json")
    parser.add_argument("--out", type=Path, help="Output directory (default: reference/ beside case.json)")
    parser.add_argument("--only", nargs="+", help="Case names, e.g. street+30 demo-225, or case/mesh")
    parser.add_argument("--include-baseline", action="store_true", help="Also rerun the 270° demo at 12.5 m")
    parser.add_argument("--list", action="store_true", help="Print the matrix and its status")
    parser.add_argument("--dry-run", action="store_true", help="Write case files without solving")
    parser.add_argument("--keep-going", action="store_true", help="Continue after a failed run")
    parser.add_argument(
        "--smoke", action="store_true", help="Check the environment: street+30 at 12.5 m into reference-smoke/"
    )
    args = parser.parse_args()

    base = json.loads(args.case.read_text()) if args.case.is_file() else None
    out = (args.out or args.case.resolve().parent / "reference").resolve()
    selected = rc.runs(include_baseline=args.include_baseline)
    if args.smoke:
        out = out.with_name("reference-smoke")
        selected = [(rc.case_name("street", 30.0), rc.mesh_label(12.5), "street", 30.0, 12.5)]
    if args.only:
        wanted = set(args.only)
        selected = [r for r in selected if r[0] in wanted or f"{r[0]}/{r[1]}" in wanted]
        if not selected:
            parser.error(f"No run matches {args.only}")
    if base is None and any(kind == "demo" for _, _, kind, _, _ in selected):
        parser.error(f"Missing demo case {args.case}. Pass --case or --only street runs.")

    failures = []
    for name, mesh, kind, value, size in selected:
        case = rc.build_case(kind, value, base)
        folder = out / name
        path = folder / mesh / "sim.npz"
        done = finished(path, case, size)
        if args.list:
            print(f"{name:>12} {mesh:>8} {'done' if done else 'todo'}  wind from {case['wind']['direction']:g}°")
            continue
        write_case(folder, case)
        if done or args.dry_run:
            print(f"{'Done' if done else 'Prepared'} {name}/{mesh}", flush=True)
            continue
        print(f"Solving {name}/{mesh}: wind from {case['wind']['direction']:g}°, max mesh {size:g} m", flush=True)
        path.parent.mkdir(parents=True, exist_ok=True)
        started = time.perf_counter()
        try:
            retry = solve(case, path.parent, size)
        except Exception:
            failures.append(f"{name}/{mesh}")
            (path.parent / "error.txt").write_text(traceback.format_exc())
            print(f"FAILED {name}/{mesh}; see {path.parent / 'error.txt'}", flush=True)
            if not args.keep_going:
                raise
            continue
        seconds = time.perf_counter() - started
        (path.parent / "error.txt").unlink(missing_ok=True)
        record = dict(seconds=seconds, mesh_max_size=size, petsc_options=retry)
        (path.parent / "run.json").write_text(json.dumps(record) + "\n")
        print(f"Saved {path} in {seconds / 60:.1f} min", flush=True)
    if failures:
        sys.exit(f"Failed runs: {', '.join(failures)}")


if __name__ == "__main__":
    main()
