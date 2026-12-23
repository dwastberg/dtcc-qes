"""Sample the native (C++) solver with a system profiler.

Starts worker.py in serve mode (city built, one warm-up solve), samples it for
``--seconds`` while it repeats the solve, then stops it. Only steady-state
solves are sampled: no imports, city construction or first-call setup.

    python benchmarking/profile_native.py --suite smoke --only tower
    python benchmarking/profile_native.py --suite standard --only downtown-1m --seconds 20 --threads 1

Profilers (``--tool``; default: the first available):
    sample   macOS, built in, no privileges. Text call tree; the summary below
             is its "top of stack" table (self time per function, all threads).
    perf     Linux. ``perf report -i <file>`` afterwards for the full call graph.
    py-spy   Linux/macOS (sudo on macOS): ``--native`` mixed Python/C++ stacks,
             written as a speedscope JSON (open at https://www.speedscope.app).

Release builds keep function symbols but inline aggressively and drop line
info. For attributable stacks profile a build with ``-g -fno-omit-frame-pointer``
made by build_variant.py and pass ``--package``; it is staged outside .venv and
does not change the installed build or its policy identity.

With several OpenMP threads, idle workers show up as wait/spin functions
(``__kmp_*``, ``__psynch_*``); ``--threads 1`` gives a cleaner picture of
where the work is, more threads show the parallel overhead.
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import RESULTS, ROOT, WORKER, utc_stamp, worker_env  # noqa: E402
from cases import select  # noqa: E402


def available_tool():
    if sys.platform == "darwin" and Path("/usr/bin/sample").exists():
        return "sample"
    if shutil.which("perf"):
        return "perf"
    if shutil.which("py-spy"):
        return "py-spy"
    raise SystemExit("No profiler found: install perf (Linux) or py-spy")


def sampler_command(tool, pid, seconds, output):
    if tool == "sample":
        return ["/usr/bin/sample", str(pid), str(seconds), "1", "-file", str(output)]
    if tool == "perf":
        return ["perf", "record", "-g", "-F", "999", "-p", str(pid), "-o", str(output), "--", "sleep", str(seconds)]
    if tool == "py-spy":
        return ["py-spy", "record", "--native", "--pid", str(pid), "--duration", str(seconds),
                "--format", "speedscope", "--output", str(output)]
    raise ValueError(tool)


def summarise_sample(path, top):
    """Self-time table from macOS sample's 'Sort by top of stack' section.

    That table omits functions with fewer than 5 samples, so shares are taken
    against the total over thread roots in the call graph.
    """
    lines = path.read_text(errors="replace").splitlines()
    total = sum(int(m.group(1)) for line in lines if (m := re.match(r"^    (\d+) Thread_", line)))
    try:
        start = next(i for i, line in enumerate(lines) if line.startswith("Sort by top of stack"))
    except StopIteration:
        return "no 'top of stack' section; was the process alive for the whole window?"
    rows = []
    for line in lines[start + 1:]:
        if not line.strip():
            break
        match = re.match(r"\s*(.*?)\s+(\d+)\s*$", line)
        if match:
            name = re.sub(r"\s+load address 0x[0-9a-f]+ \+ (0x[0-9a-f]+).*", r" +\1", match.group(1))
            rows.append((int(match.group(2)), name))
    total = total or sum(n for n, _ in rows) or 1
    by_lib = {}
    for n, name in rows:
        lib = re.search(r"\(in ([^)]+)\)", name)
        lib = lib.group(1) if lib else "?"
        by_lib[lib] = by_lib.get(lib, 0) + n
    out = [f"{total} samples over all threads (sample sees ~30-200 Hz, not 1 kHz)",
           f"{'samples':>8} {'share':>6}  function (self time)"]
    out += [f"{n:8d} {100 * n / total:5.1f}%  {name}" for n, name in rows[:top]]
    out += ["", f"{'samples':>8} {'share':>6}  library (functions with >= 5 samples)"]
    out += [f"{n:8d} {100 * n / total:5.1f}%  {lib}" for lib, n in sorted(by_lib.items(), key=lambda kv: -kv[1])[:10]]
    if any("???" in name for _, name in rows):
        out.append("\n'???' = stripped build: profile a build_variant.py --preset profile build via --package")
    return "\n".join(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--suite", default="smoke")
    parser.add_argument("--only", help="config name substring; the first match is profiled")
    parser.add_argument("--seconds", type=float, default=10)
    parser.add_argument("--threads", type=int, help="OMP_NUM_THREADS for the worker")
    parser.add_argument("--package", help="staged build to profile (see build_variant.py)")
    parser.add_argument("--tool", choices=("sample", "perf", "py-spy"))
    parser.add_argument("--top", type=int, default=40)
    args = parser.parse_args()
    cfg = select(args.suite, args.only)[0]
    tool = args.tool or available_tool()

    out = RESULTS / "profiles"
    out.mkdir(parents=True, exist_ok=True)
    suffix = {"sample": ".sample.txt", "perf": ".perf.data", "py-spy": ".speedscope.json"}[tool]
    path = out / f"{utc_stamp()}_{cfg['name']}{suffix}"

    worker = subprocess.Popen([sys.executable, str(WORKER), "--config", json.dumps(cfg), "--serve"],
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, cwd=ROOT,
                              env=worker_env(args.threads, args.package))
    try:
        for line in worker.stdout:
            if line.startswith("READY"):
                break
        else:
            raise SystemExit(f"worker exited before it was ready (code {worker.wait()})")
        print(f"sampling {cfg['name']} (pid {worker.pid}) with {tool} for {args.seconds:g} s ...", flush=True)
        subprocess.run(sampler_command(tool, worker.pid, args.seconds, path), check=True,
                       stdout=subprocess.DEVNULL)
    finally:
        if worker.poll() is None:
            worker.stdin.write("stop\n")
            worker.stdin.flush()
        done = worker.stdout.read()
        worker.wait(timeout=600)
    print(done.strip())
    if tool == "sample":
        print(summarise_sample(path, args.top))
    elif tool == "perf":
        print(f"inspect with: perf report -i {path} --no-children")
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
