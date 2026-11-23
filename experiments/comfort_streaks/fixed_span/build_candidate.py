"""Build the fixed-span research extension and stage it without modifying the installed solver."""
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
import tarfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "tools"))
from compare_native_builds import stage_package


def main():
    work = ROOT / "build/gust-span"
    source = work / "source"
    # Rebuild the archived prototype against its pre-integration sources.
    source.mkdir(parents=True, exist_ok=True)
    baseline = "5a5c3cf7002fa7506230658dee205111d9ada729"
    with subprocess.Popen(["git", "archive", baseline, "src", "CMakeLists.txt"],
                          cwd=ROOT, stdout=subprocess.PIPE) as archive:
        with tarfile.open(fileobj=archive.stdout, mode="r|") as files:
            files.extractall(source, filter="data")
        if archive.wait():
            raise RuntimeError("Could not export the prototype baseline")
    shutil.copy2(HERE / "FixedSpan.h", source / "src/qes_core/winds")
    subprocess.run(["patch", "-p1", "-i", str(HERE / "candidate.patch")], cwd=source, check=True)
    build = work / "native"
    subprocess.run(["cmake", "-S", source, "-B", build, "-DCMAKE_BUILD_TYPE=Release",
                    "-DDTCC_QES_OPENMP=ON", "-DDTCC_QES_BUILD_TESTS=OFF",
                    f"-DPython_EXECUTABLE={sys.executable}",
                    f"-DPython_INCLUDE_DIR={sysconfig.get_path('include')}"], check=True)
    subprocess.run(["cmake", "--build", build, "--target", "_qes", "--parallel", "8"], check=True)
    stage_package(source, next(build.glob("_qes*.so")), work / "package")


if __name__ == "__main__":
    main()
