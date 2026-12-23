"""Build the native extension into a staged package outside .venv.

Use it to profile with symbols, or to A/B a native change without touching
the installed build (any native edit or flag change alters the solver policy
identity; see the memory note in docs and tools/check_policy_compatibility.py).

    # Symbols for profile_native.py: -O3 + LTO like Release, plus -g, frame pointers, no strip
    python benchmarking/build_variant.py --name profile --preset profile
    python benchmarking/profile_native.py --package build/bench-variants/profile/package ...

    # A/B: production flags from another checkout (e.g. a git worktree with a change)
    python benchmarking/build_variant.py --name opt-x --source ../dtcc-qes-opt-x
    python benchmarking/bench.py --package build/bench-variants/opt-x/package --label opt-x

The staged package is the source tree's src/dtcc_qes plus the new extension,
and a sitecustomize.py that disables the editable install's import redirect,
so PYTHONPATH really selects it (same approach as tools/compare_native_builds.py).
worker.py records the extension path it imported; check it in the results.
"""
from __future__ import annotations

import argparse
import glob
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VARIANTS = ROOT / "build" / "bench-variants"

PRESETS = {
    # The installed Release build: -O3, LTO, stripped by nanobind.
    "release": ["-DCMAKE_BUILD_TYPE=Release"],
    # Same optimisation and LTO, but with debug info and frame pointers, and not
    # stripped (nanobind strips only Release/MinSizeRel). Timings are close to
    # release but not identical; use it for attribution, not headline numbers.
    "profile": ["-DCMAKE_BUILD_TYPE=RelWithDebInfo",
                "-DCMAKE_CXX_FLAGS_RELWITHDEBINFO=-O3 -g -DNDEBUG",
                "-DCMAKE_CXX_FLAGS=-fno-omit-frame-pointer",
                "-DDTCC_QES_ENABLE_LTO=ON"],
}

# The editable install's redirect would otherwise win over PYTHONPATH.
SITECUSTOMIZE = '''import sys
def _redirects_qes(finder):
    for attribute in ("known_source_files", "known_wheel_files"):
        names = getattr(finder, attribute, {})
        if any(name == "dtcc_qes" or name.startswith("dtcc_qes.") for name in names):
            return True
    return False
sys.meta_path[:] = [finder for finder in sys.meta_path if not _redirects_qes(finder)]
'''


def find_ninja():
    found = shutil.which("ninja")
    if found:
        return found
    cached = sorted(glob.glob(str(Path.home() / ".cache/uv/archive-v0/*/ninja-*.data/scripts/ninja")))
    return cached[-1] if cached else None


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--name", required=True, help="variant directory under build/bench-variants")
    parser.add_argument("--source", type=Path, default=ROOT, help="source tree (default: this checkout)")
    parser.add_argument("--preset", choices=PRESETS, default="release")
    parser.add_argument("--cmake-arg", action="append", default=[], help="extra -D options (repeatable)")
    parser.add_argument("-j", "--jobs", type=int, default=8)
    args = parser.parse_args()

    source = args.source.resolve()
    out = VARIANTS / args.name
    native, package = out / "native", out / "package"
    python = Path(sys.executable)
    nanobind_dir = subprocess.run([str(python), "-m", "nanobind", "--cmake_dir"], capture_output=True,
                                  text=True, check=True).stdout.strip()
    configure = ["cmake", "-S", str(source), "-B", str(native), f"-DPython_EXECUTABLE={python}",
                 f"-Dnanobind_DIR={nanobind_dir}", "-DDTCC_QES_OPENMP=ON",
                 "-DSKBUILD_PROJECT_NAME=dtcc_qes", "-DSKBUILD_PROJECT_VERSION=0.1.0"]
    ninja = find_ninja()
    if ninja and not (native / "CMakeCache.txt").exists():
        configure += ["-G", "Ninja", f"-DCMAKE_MAKE_PROGRAM={ninja}"]
    configure += PRESETS[args.preset] + args.cmake_arg

    subprocess.run(configure, check=True)
    subprocess.run(["cmake", "--build", str(native), "--target", "_qes", "-j", str(args.jobs)], check=True)
    module = next(native.glob("_qes*.so"), None) or next(native.glob("_qes*.pyd"))

    shutil.rmtree(package, ignore_errors=True)
    shutil.copytree(source / "src" / "dtcc_qes", package / "dtcc_qes",
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "_qes*.so", "_qes*.pyd"))
    shutil.copy2(module, package / "dtcc_qes" / module.name)
    (package / "sitecustomize.py").write_text(SITECUSTOMIZE)
    identity = native / "solver-policy-identity.txt"
    if identity.exists():
        shutil.copy2(identity, out / identity.name)
    print(f"\nstaged {package}\nuse: --package {package.relative_to(ROOT) if package.is_relative_to(ROOT) else package}")


if __name__ == "__main__":
    main()
