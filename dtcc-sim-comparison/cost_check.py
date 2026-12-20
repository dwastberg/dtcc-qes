"""Cost and threading checks for the canyon package (plan phase 1, "Cost" and "Solver lifecycle").

One process per (case, arm), so peak memory is the arm's own:

    .venv/bin/python dtcc-sim-comparison/cost_check.py run demo legacy
    .venv/bin/python dtcc-sim-comparison/cost_check.py run demo package
    .venv/bin/python dtcc-sim-comparison/cost_check.py run D1 legacy  --validation-dir .worktrees/openfoam-slope/validation
    .venv/bin/python dtcc-sim-comparison/cost_check.py run E-after package --validation-dir ...
    .venv/bin/python dtcc-sim-comparison/cost_check.py report

Phase 1 (memory and time): prepare the model, then run every direction once at the default
OpenMP thread count. Peak resident memory above the prepared model is the working set of one
runner, which is what each extra comfort worker adds. The arms share the build, so
package − legacy is the package's cost per worker.

Phase 2 (threads): run every direction again at the default thread count and with one OpenMP
thread (``omp_set_num_threads`` on the extension's own libomp), and compare the full fields and
the circulation statistics. A repeat of the phase 1 run checks that results do not depend on
what ran before.

Cases: ``demo`` is the comfort demo's prepared model (1 m, Lawson planes at 1.5 m), solved as
comfort workers do (one plane); ``D1`` is AIJ D at 1 m and ``E-after`` the dense E state at
2 m (volume runs, the velocity-d and velocity-2m campaign settings).
"""

import argparse
import ctypes
from dataclasses import replace
import json
import os
from pathlib import Path
import resource
import sys
import time

import numpy as np
import psutil

HERE = Path(__file__).resolve().parent
OUT = HERE / "output" / "cost-check"
ARMS = {"legacy": dict(canyon_vortex="legacy", along_street_projection="legacy"),
        "package": dict(canyon_vortex="closed_loop_v1", along_street_projection="signed")}
DEMO_DIRECTIONS = (247.5, 67.5, 270.0, 0.0)  # Most loops first (comfort check), then a light one.
GiB = 1024 ** 3


def libomp():
    import dtcc_qes._qes as native
    import subprocess
    links = subprocess.run(["otool", "-L", native.__file__], capture_output=True, text=True, check=True).stdout
    path = next(line.split()[0] for line in links.splitlines() if "libomp" in line)
    lib = ctypes.CDLL(path)
    lib.omp_get_max_threads.restype = ctypes.c_int
    return lib


def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss  # Bytes on macOS.


def rss():
    return psutil.Process().memory_info().rss


def find(tree, key):
    if isinstance(tree, dict):
        if key in tree:
            return tree[key]
        for value in tree.values():
            found = find(value, key)
            if found is not None:
                return found
    return None


def digest(fields):
    import hashlib
    h = hashlib.sha256()
    for key in sorted(fields):
        h.update(key.encode())
        h.update(np.ascontiguousarray(fields[key]).tobytes())
    return h.hexdigest()


def stats_without_time(stats):
    return None if stats is None else {k: v for k, v in stats.items() if not k.endswith("_seconds")}


def circulation_seconds(stats):
    return 0.0 if stats is None else sum(stats[k] for k in ("filter_seconds", "limit_seconds", "accumulate_seconds"))


def name(direction):
    return f"{direction:g}" if isinstance(direction, float) else str(direction)


def measure(label, solve, directions, omp):
    """solve(direction) -> (fields dict of arrays, metadata). Runs both phases."""
    record = dict(label=label, directions={}, rss_prepared=rss(), peak_prepared=peak())
    first = {}
    for direction in directions:
        started = time.perf_counter()
        fields, meta = solve(direction)
        seconds = time.perf_counter() - started
        stats = meta.get("canyon_circulation")
        first[direction] = (digest(fields), stats_without_time(stats))
        record["directions"][name(direction)] = dict(
            seconds=seconds, circulation_seconds=circulation_seconds(stats), circulation=stats,
            threads=omp.omp_get_max_threads(), iterations=meta["iterations_done"],
            peak_after=peak(), rss_after=rss())
        print(label, name(direction), f"{seconds:.1f} s", f"peak {peak() / GiB:.2f} GiB",
              f"loops {None if stats is None else stats['loops']}", flush=True)
        del fields  # Keep only a digest, so the next direction's peak is its own.
    record["peak_runs"] = peak()

    default_threads = omp.omp_get_max_threads()
    record["default_threads"] = default_threads
    for direction in directions:
        first_digest, reference_stats = first[direction]
        reference, meta_repeat = solve(direction)
        omp.omp_set_num_threads(1)
        try:
            serial_threads = omp.omp_get_max_threads()
            started = time.perf_counter()
            serial, meta_serial = solve(direction)
            serial_seconds = time.perf_counter() - started
        finally:
            omp.omp_set_num_threads(default_threads)
        entry = record["directions"][name(direction)]
        entry["serial_seconds"] = serial_seconds
        entry["serial_threads"] = serial_threads
        entry["serial_iterations"] = meta_serial["iterations_done"]
        entry["repeat_identical"] = digest(reference) == first_digest
        entry["repeat_stats_identical"] = stats_without_time(meta_repeat.get("canyon_circulation")) == reference_stats
        entry["serial_stats_identical"] = stats_without_time(meta_serial.get("canyon_circulation")) == reference_stats
        diffs = {}
        for key in reference:
            a, b = reference[key].astype(np.float64), serial[key].astype(np.float64)
            finite = np.isfinite(a) & np.isfinite(b)
            diffs[key] = dict(identical=bool(np.array_equal(a, b, equal_nan=True)),
                              same_mask=bool(np.array_equal(np.isfinite(a), np.isfinite(b))),
                              max_abs=float(np.abs(a - b)[finite].max()) if finite.any() else 0.0)
        entry["serial_vs_default"] = diffs
        print(label, name(direction), "serial", f"{serial_seconds:.1f} s", f"threads {entry['serial_threads']}",
              {k: (d["identical"], round(d["max_abs"], 6)) for k, d in diffs.items()},
              "stats", entry["serial_stats_identical"], "repeat", entry["repeat_identical"], flush=True)
        del reference, serial
    return record


def demo(arm, omp):
    sys.path.insert(0, str(HERE))
    import comfort_check
    from dtcc_core import datasets
    import dtcc_qes  # noqa: F401
    from dtcc_qes import comfort_dataset
    from dtcc_qes.parameterizations import Parameterizations

    chosen = Parameterizations(**ARMS[arm])
    plan = comfort_dataset.plan_footprint_domain

    def planned(*args, **kwargs):
        geometry, domain = plan(*args, **kwargs)
        chosen._apply(domain.model)
        return geometry, domain

    comfort_dataset.plan_footprint_domain = planned
    outcome = {}

    class Done(Exception):
        pass

    def probe(model, profile, turbulence, xy, ground, criterion, climate, preparation, **_):
        from dtcc_qes import wind
        layer = int(np.argmin(np.abs(wind._layer_heights(model._prepared) - criterion.height)))

        def solve(direction):
            solved, _, _ = model._run_plane_on_runner(model._runner, profile.with_direction(direction),
                                                      extract_layer=layer)
            fields = dict(velocity=np.asarray(solved.velocity[0]),
                          stress=np.asarray(solved.turbulence.stress[0]))
            return fields, dict(solved.metadata, iterations_done=solved.diagnostics.iterations)

        with model._operation():
            outcome["record"] = measure(f"demo/{arm}", solve, DEMO_DIRECTIONS, omp)
        outcome["record"]["cells"] = int(np.prod(model._prepared.domain["shape"]))
        raise Done

    comfort_dataset._directional_assessment_fast = probe
    settings = comfort_check.demo_settings()
    try:
        datasets.qes_wind_comfort(
            bounds=settings["BOUNDS"], resolution=settings["RESOLUTION"], max_cells=settings["MAX_CELLS"],
            source=settings["SOURCE"], criterion=settings["CRITERION"], weather_source=settings["WEATHER_SOURCE"],
            start=comfort_check.START, end=comfort_check.END, strict_live=True,
            gust_gradient=settings["GUST_GRADIENT"])
    except Done:
        pass
    return outcome["record"]


def aij(case, arm, omp, validation_dir):
    sys.path.insert(0, str(validation_dir.resolve()))
    sys.path.insert(0, str(HERE))
    from aij import runner
    from dtcc_qes import wind
    import sign_check as sign

    mode, dx, wanted = dict(D1=("velocity-d", 1.0, ("D", "-")), **{"E-after": ("velocity-2m", 2.0, ("E", "after"))})[case]
    specs = [s for d, group in sign.plans(mode) if d == dx for s in group if (s.case, s.state) == wanted]
    inputs = runner.inputs(specs[0])
    run = dict(inputs["run"])
    run["parameterizations"] = replace(run["parameterizations"], **ARMS[arm])
    model = wind.prepare(inputs["city"], inputs["profile"], **run)
    profiles = {}
    for spec in specs:
        spec_inputs = runner.inputs(spec)
        if spec_inputs["run"]["parameterizations"] != inputs["run"]["parameterizations"]:
            raise RuntimeError("specs of one case differ in parameterizations")
        profiles[spec.label] = spec_inputs["profile"]

    def solve(direction):
        result = model.run(profiles[direction])
        fields = dict(velocity=np.asarray(result.velocity))
        if result.turbulence is not None:
            fields["stress"] = np.asarray(result.turbulence.stress)
        return fields, dict(result.metadata, iterations_done=result.diagnostics.iterations)

    try:
        record = measure(f"{case}/{arm}", solve, list(profiles), omp)
        record["cells"] = int(np.prod(model._prepared.domain["shape"]))
    finally:
        model.close()
    return record


def run(args):
    omp = libomp()
    if args.case == "demo":
        record = demo(args.arm, omp)
    else:
        record = aij(args.case, args.arm, omp, args.validation_dir)
    record.update(case=args.case, arm=args.arm, peak_process=peak())
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{args.case}-{args.arm}.json").write_text(json.dumps(record, indent=2, default=str) + "\n")


def report(_args):
    lines = []
    for case in ("demo", "D1", "E-after"):
        records = {}
        for arm in ARMS:
            path = OUT / f"{case}-{arm}.json"
            if path.is_file():
                records[arm] = json.loads(path.read_text())
        if len(records) != 2:
            continue
        legacy, package = records["legacy"], records["package"]
        work = {arm: (r["peak_runs"] - r["rss_prepared"]) / GiB for arm, r in records.items()}
        loops = max((d["circulation"] or {}).get("loops", 0) for d in package["directions"].values())
        lines.append(f"{case}: cells {package['cells'] / 1e6:.1f} M; prepared RSS legacy "
                     f"{legacy['rss_prepared'] / GiB:.2f} / package {package['rss_prepared'] / GiB:.2f} GiB; "
                     f"peak above prepared legacy {work['legacy']:.3f} / package {work['package']:.3f} GiB "
                     f"(+{(work['package'] - work['legacy']) * 1024:.0f} MiB); most loops {loops}")
        for key in package["directions"]:
            p, l = package["directions"][key], legacy["directions"][key]
            ident = {a: all(d["identical"] for d in records[a]["directions"][key]["serial_vs_default"].values())
                     for a in ARMS}
            worst = {a: max(d["max_abs"] for d in records[a]["directions"][key]["serial_vs_default"].values())
                     for a in ARMS}
            lines.append(
                f"  {key:>6}: run {l['seconds']:.1f} / {p['seconds']:.1f} s, circulation {p['circulation_seconds']:.3f} s; "
                f"serial {l['serial_seconds']:.1f} / {p['serial_seconds']:.1f} s; "
                f"serial == default: legacy {ident['legacy']} ({worst['legacy']:.2g}), "
                f"package {ident['package']} ({worst['package']:.2g}); stats serial {p['serial_stats_identical']}, "
                f"repeat {p['repeat_identical']} / {l['repeat_identical']}; iterations "
                f"{l['iterations']}->{l['serial_iterations']} / {p['iterations']}->{p['serial_iterations']}; "
                f"threads {p['threads']}->{p['serial_threads']}")
    text = "\n".join(lines)
    print(text)
    (OUT / "report.txt").write_text(text + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="task", required=True)
    r = sub.add_parser("run")
    r.add_argument("case", choices=("demo", "D1", "E-after"))
    r.add_argument("arm", choices=sorted(ARMS))
    r.add_argument("--validation-dir", type=Path, default=HERE.parent / ".worktrees" / "openfoam-slope" / "validation")
    sub.add_parser("report")
    args = parser.parse_args()
    run(args) if args.task == "run" else report(args)


if __name__ == "__main__":
    main()
