"""Shared isolated loading of live tool modules, and the native test build, in tests."""

from functools import lru_cache
import importlib.util
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]


@lru_cache(maxsize=None)
def load_tool(name, path):
    """Load once with a registered module and a temporary sibling import path."""
    path = Path(path).resolve()
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    previous = sys.path[:]
    sys.path.insert(0, str(path.parent))
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path[:] = previous
    return module


# The native test build (-DDTCC_QES_BUILD_TESTS=ON): DTCC_QES_NATIVE_BUILD, else the folder CI builds.
NATIVE_BUILDS = ("build/native", "build/test")


def native_executable(name):
    """Path of a tests/native program, or None when no native test build has it."""
    folders = [os.environ["DTCC_QES_NATIVE_BUILD"]] if "DTCC_QES_NATIVE_BUILD" in os.environ else NATIVE_BUILDS
    for folder in folders:
        path = ROOT / folder / name
        if path.is_file():
            return path
    return None
