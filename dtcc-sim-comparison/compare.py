"""Flat-ground urban wind comparison CLI."""

import argparse
import json
from pathlib import Path

from case import HEIGHTS, ROOT, prepare_case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, default=ROOT / "output")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("prepare", help="Snapshot the demo city and matched inflow")
    commands.add_parser("qes", help="Solve and save the QES volume")
    sim = commands.add_parser("sim", help="Solve and save the dtcc-sim volume (serial)")
    sim.add_argument("--mesh-size", type=float, default=12.5)
    report = commands.add_parser("report", help="Compare the two saved volumes")
    report.add_argument("--heights", nargs="+", type=float, default=HEIGHTS)
    report.add_argument("--spacing", type=float, default=2.0, help="Reporting grid spacing in metres")
    report.add_argument(
        "--calm", type=float, default=0.5, help="Minimum horizontal speed for direction in m/s"
    )
    args = parser.parse_args()
    directory = args.work_dir.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    case_path = directory / "case.json"
    if args.command == "prepare":
        case = prepare_case()
        case_path.write_text(json.dumps(case, indent=2, allow_nan=False) + "\n")
        print(f"Saved {len(case['buildings'])} building solids to {case_path}")
        return
    if not case_path.is_file():
        parser.error(f"Missing {case_path}. Run prepare first.")
    case = json.loads(case_path.read_text())
    if args.command == "qes":
        from solvers import run_qes

        run_qes(case, directory)
    elif args.command == "sim":
        from solvers import run_sim

        run_sim(case, directory, args.mesh_size)
    else:
        from report import write_report

        write_report(case, directory, args.heights, args.spacing, args.calm)
    print(f"Saved {args.command} output under {directory}")


if __name__ == "__main__":
    main()
