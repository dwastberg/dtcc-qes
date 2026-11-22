#!/usr/bin/env python3
"""Keep a running simpleFoam inside its wall-clock budget.

Usage (started by run_simulation.sh next to the solver):
    python3 budget.py RUN_DIR LOG_FILE SOLVER_PID --budget-seconds S [--window W] [--min-iterations M]
                      [--write-interval I] [--poll 10]

It measures seconds per iteration from the solver log and, if the planned endTime would overrun the budget,
lowers endTime in system/controlDict (rounded down to a multiple of the write interval, never below
--min-iterations) and moves fieldAverage/timeStart to endTime - window, so the averaging window always ends
at the last iteration. OpenFOAM re-reads controlDict while running (runTimeModifiable). endTime is never raised.
Every decision is recorded in RUN_DIR/budget.json, which ends up in the results.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time

TIME_RE = re.compile(r"^Time = (\d+)\s*$", re.M)
EXEC_RE = re.compile(r"ExecutionTime = ([0-9.eE+-]+) s")


def tail(path, nbytes=65536):
    try:
        with open(path, "rb") as f:
            f.seek(0, 2)
            size = f.tell()
            f.seek(max(0, size - nbytes))
            return f.read().decode(errors="replace")
    except OSError:
        return ""


def progress(text):
    """(last iteration, its execution time) from the log tail."""
    times = TIME_RE.findall(text)
    execs = EXEC_RE.findall(text)
    if not times or not execs:
        return None
    return int(times[-1]), float(execs[-1])


def read_end(control):
    with open(control) as f:
        text = f.read()
    m = re.search(r"^endTime\s+(\d+)\s*;", text, re.M)
    return int(m.group(1)) if m else None


def set_end(control, end, time_start):
    with open(control) as f:
        text = f.read()
    text = re.sub(r"^(endTime\s+)\d+(\s*;)", r"\g<1>%d\2" % end, text, count=1, flags=re.M)
    text = re.sub(r"(timeStart\s+)\d+(\s*;)", r"\g<1>%d\2" % time_start, text, count=1)
    tmp = control + ".budget.tmp"
    with open(tmp, "w") as f:
        f.write(text)
    os.replace(tmp, control)


def alive(pid):
    """True while the process exists and is not a zombie."""
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    try:
        with open("/proc/%d/stat" % pid) as f:
            return f.read().split(")")[-1].split()[0] != "Z"
    except OSError:
        return True


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("log")
    ap.add_argument("pid", type=int)
    ap.add_argument("--budget-seconds", type=float, required=True)
    ap.add_argument("--window", type=int, default=1000)
    ap.add_argument("--min-iterations", type=int, default=1500)
    ap.add_argument("--write-interval", type=int, default=500)
    ap.add_argument("--poll", type=float, default=10.0)
    args = ap.parse_args(argv)

    control = os.path.join(args.run_dir, "system", "controlDict")
    record_path = os.path.join(args.run_dir, "budget.json")
    planned = read_end(control)
    record = {"budget_seconds": args.budget_seconds, "planned_end": planned, "end": planned,
              "averaging_window": args.window, "min_iterations": args.min_iterations, "decisions": [],
              "budget_limited": False}
    anchor = None
    started = time.time()

    def save():
        record["monitor_wall_seconds"] = time.time() - started
        with open(record_path, "w") as f:
            json.dump(record, f, indent=1)

    save()
    while alive(args.pid):
        time.sleep(args.poll)
        save()
        p = progress(tail(args.log))
        if p is None:
            continue
        it, t = p
        if anchor is None:
            if it >= 10:
                anchor = (it, t)
            continue
        if it - anchor[0] < 10:
            continue
        rate = (t - anchor[1]) / (it - anchor[0])
        end = read_end(control) or record["end"]
        record.update({"seconds_per_iteration": rate, "last_iteration": it, "last_execution_time": t,
                       "projected_total_seconds": t + rate * max(end - it, 0)})
        if rate > 0 and t + rate * (end - it) > args.budget_seconds:
            affordable = it + int((args.budget_seconds - t) / rate)
            new_end = (affordable // args.write_interval) * args.write_interval
            new_end = max(new_end, args.min_iterations, ((it // args.write_interval) + 1) * args.write_interval)
            if new_end < end:
                start = max(new_end - args.window, it + 1)
                set_end(control, new_end, start)
                record["end"] = new_end
                record["budget_limited"] = True
                record["decisions"].append({"at_iteration": it, "seconds_per_iteration": rate,
                                            "old_end": end, "new_end": new_end, "average_from": start})
                print("budget: endTime %d -> %d (%.3f s/iteration)" % (end, new_end, rate), flush=True)
        save()
    save()
    return 0


if __name__ == "__main__":
    sys.exit(main())
