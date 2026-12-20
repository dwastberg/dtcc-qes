"""Test along-street sign and vortex strength in a disposable native build."""

import importlib.machinery
import importlib.util
import io
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile


# The prototype patches apply to this revision only. Phase 1 integrates the circulation
# into the working tree, so the comparison build must never copy the working tree.
PROTOTYPE_REVISION = "b9b45ac"


def export_revision(folder, revision=PROTOTYPE_REVISION):
    """Write CMakeLists.txt and src/ of a committed revision into folder."""
    source = Path(__file__).resolve().parents[1]
    archive = subprocess.run(
        ["git", "-C", source, "archive", "--format=tar", revision, "CMakeLists.txt", "src"],
        check=True,
        capture_output=True,
    ).stdout
    with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
        tar.extractall(folder, filter="data")


def use_pinned_package(extension):
    """Import dtcc_qes from the revision the extension was built from (build_experiment folder).

    The working-tree Python package may expect native settings the pinned build lacks."""
    source = Path(extension).resolve().parents[1] / "src"
    if not (source / "dtcc_qes" / "__init__.py").is_file():
        raise ValueError(f"No pinned Python package beside {extension}; build it with build_experiment")
    loaded = sys.modules.get("dtcc_qes")
    if loaded is not None and Path(loaded.__file__).resolve().parents[1] != source.resolve():
        raise RuntimeError("dtcc_qes was imported before the pinned build was loaded")
    package = source / "dtcc_qes"

    class PinnedFinder:
        # Ahead of the editable install's redirecting finder, which ignores sys.path.
        @staticmethod
        def find_spec(name, path=None, target=None):
            if name == "dtcc_qes":
                return importlib.machinery.PathFinder.find_spec(name, [str(source)])
            if name.startswith("dtcc_qes."):
                return importlib.machinery.PathFinder.find_spec(name, [str(package)])
            return None

    sys.meta_path.insert(0, PinnedFinder)


def build_experiment(folder, *, transform=None, prepare_copy=None):
    export_revision(folder)
    cpp = folder / "src/qes_core/winds/StreetCanyon.cpp"
    text = cpp.read_text()
    before = "            const float cos_along = std::cos(along_dir);"
    if text.count(before) != 1:
        raise RuntimeError(
            "Review the StreetCanyon component calculation before applying this experiment."
        )
    # Scale the vortex before both the horizontal and vertical velocity writes.
    changes = """            if (std::getenv("GAP_SIGNED_ALONG"))
              along_vel_mag = std::copysign(along_vel_mag, std::cos(canyon_dir - along_dir));
            if (const char *scale = std::getenv("GAP_VORTEX_SCALE"))
              cross_vel_mag *= std::atof(scale);
"""
    text = "#include <cstdlib>\n" + text.replace(before, changes + before)
    cpp.write_text(transform(text) if transform else text)
    if prepare_copy:
        prepare_copy(folder / "src/qes_core")
    build = folder / "build"
    subprocess.run(
        [
            "cmake",
            "-S",
            folder,
            "-B",
            build,
            f"-DPython_EXECUTABLE={sys.executable}",
            "-DCMAKE_BUILD_TYPE=Release",
        ],
        check=True,
    )
    subprocess.run(["cmake", "--build", build, "--parallel", "6"], check=True)
    return next(build.glob("_qes*.so"))


def run_variants():
    for signed in (False, True):
        if signed:
            os.environ["GAP_SIGNED_ALONG"] = "1"
        else:
            os.environ.pop("GAP_SIGNED_ALONG", None)
        for scale in (1.0, 0.5, 0.0):
            os.environ["GAP_VORTEX_SCALE"] = str(scale)
            name = "signed along" if signed else "original along"
            label = "default" if not signed and scale == 1 else f"{name}, vortex {scale:g}"
            yield label, {}


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="qes-canyon-") as temp:
        extension = build_experiment(Path(temp))
        # Bind the temporary module before importing any part of dtcc_qes.
        use_pinned_package(extension)
        spec = importlib.util.spec_from_file_location("dtcc_qes._qes", extension)
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        import gap_attribution

        if gap_attribution.wind._qes is not module:
            raise RuntimeError("Failed to load the experimental extension")
        gap_attribution.compare(run_variants(), "canyon-components.csv")
