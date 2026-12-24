"""Verify the licenses and corresponding build sources in release artifacts."""

import argparse
import gzip
import hashlib
import io
import json
import os
import re
import subprocess
import tarfile
import zipfile
from email.parser import BytesParser
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


GPU_SOURCE = re.compile(
    r"cuda|cublas|cufft|curand|cusparse|cusolver|nvrtc|nvcc|optix|opencl|"
    r"vulkan|sycl|rocm|gpu|"
    r"__(?:global|device|host|shared|constant|managed)__|"
    r"\bhip(?:Malloc|Free|LaunchKernel|LaunchKernelGGL|Memcpy|DeviceSynchronize)|"
    r"\bcl(?:CreateContext|CreateBuffer|EnqueueNDRangeKernel)|"
    r"[<\"](?:CL|hip|thrust)/|Metal/|Metal::|\bMTLDevice\b|"
    r"#\s*pragma\s+acc\b|#\s*pragma\s+omp\s+(?:begin\s+declare\s+|declare\s+)?target\b",
    re.IGNORECASE,
)
GPU_SUFFIXES = {".cu", ".cuh", ".ptx", ".cubin", ".fatbin", ".cl", ".metal", ".spv"}
SOURCE_SUFFIXES = {".py", ".pyi", ".c", ".cc", ".cpp", ".cxx", ".h", ".hh", ".hpp", ".hxx", ".cmake", ".toml"}


def check_cpu_only_files(names, read):
    """Reject device code/build hooks in runtime files, not historical evidence."""
    for name in names:
        path = Path(name)
        require(path.suffix.lower() not in GPU_SUFFIXES and not GPU_SOURCE.search(name),
                f"GPU file in CPU-only package: {name}")
        if path.suffix.lower() in SOURCE_SUFFIXES or path.name == "CMakeLists.txt":
            content = read(name).decode("utf-8")
            match = GPU_SOURCE.search(content)
            require(match is None, f"GPU code/build hook in CPU-only package: {name}: "
                    f"{match.group() if match else ''}")


def check_metadata(data):
    metadata = BytesParser().parsebytes(data)
    require(metadata.get("License-Expression") == "GPL-3.0-only", "Missing GPL-3.0-only metadata")
    requirements = metadata.get_all("Requires-Dist", [])
    require(any(item.startswith("dtcc-core") for item in requirements), "Missing DTCC runtime dependency")
    require(any(item.startswith("numpy") for item in requirements), "Missing NumPy runtime dependency")
    require(not any(item.startswith("nanobind") for item in requirements), "nanobind must be build-only")


def check_wheel(path):
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        check_cpu_only_files(names, archive.read)
        metadata = next(name for name in names if name.endswith(".dist-info/METADATA"))
        check_metadata(archive.read(metadata))
        prefix = metadata.rsplit("/", 1)[0] + "/licenses/"
        for name in ("LICENSE", "NOTICE", "src/qes_core/LICENSE"):
            require(prefix + name in names, f"Wheel omits {name}")
        require(b"GNU GENERAL PUBLIC LICENSE" in archive.read(prefix + "LICENSE"), "Wrong root license")
        require(b"QES-Winds" in archive.read(prefix + "NOTICE"), "Missing QES attribution")
        require(any(name.startswith("dtcc_qes/_qes.") and name.endswith((".so", ".pyd")) for name in names),
                "Wheel omits native extension")
        for name in ("wind.py", "result.py", "_city.py", "footprints.py", "_footprints.py", "vertical_grid.py", "_auto_grid.py",
                     "_turbulence_domain.py", "turbulence.py", "comfort.py", "datasets.py",
                     "_dataset_city.py", "_statistics.py", "parameterizations.py", "solver_control.py", "profiles.py", "_logmath.py",
                     "_validation.py", "_grid.py", "_assembly.py", "_logging.py", "_qes_revision.txt"):
            require("dtcc_qes/" + name in names, f"Wheel omits {name}")
        require(len(archive.read("dtcc_qes/_qes_revision.txt").strip()) == 40, "Missing source revision")


ROOT = Path(__file__).resolve().parents[1]
SDIST_LIMIT = 100 * 10**6  # PyPI's default file size limit


# What the source distribution contains: the package, its native core and tests,
# demos, user documentation and the tools the build, tests and release use.
# Study tools, their tests and the qualification evidence stay in the repository.
SDIST_TOP = {"src", "tests", "tools", "demo", "docs", "README.md", "CHANGELOG.md", "LICENSE", "NOTICE",
             "pyproject.toml", "CMakeLists.txt", "uv.lock", "PKG-INFO"}
PUBLIC_TOOLS = {"README.md", "check_artifacts.py", "check_native_symbols.py", "compare_native_builds.py",
                "make_native_fixture.py", "make_physics_reference.py", "make_reference.py", "wheel_runtime_smoke.py",
                # Native probes the CMake test build compiles.
                "solver_monitor_probe.cpp", "solver_numerics_probe.cpp", "solver_policy_study_json.h",
                "vertical_grid_diagnostics.cpp", "vertical_grid_diagnostics.h", "vertical_grid_study.cpp"}
PUBLIC_DOCS = {"angle-fade.md", "building-contacts.md", "district-background.md", "edge-diffusion.md", "parameterizations.md",
               "SAMPLING_DIAGNOSTICS.md", "solver-control.md",
               "solver-control-requalification.md", "spreading-wake.md", "tall-buildings.md", "upstream-license-report.md",
               "validation.md", "wind-comfort.md", "wind-comfort-dataset.md", "wind-profiles.md"}
REQUIRED = ("LICENSE", "NOTICE", "README.md", "CHANGELOG.md", "pyproject.toml", "uv.lock", "CMakeLists.txt",
            "src/qes_core/LICENSE", "src/qes_core/PROVENANCE.md", "src/qes_core/CMakeLists.txt",
            "src/dtcc_qes/_qes_revision.txt", "tests/conftest.py", "tests/fixtures/support.py",
            "demo/wind_dataset.py")


def cmake_inputs(text):
    """tools/ and tests/ files named by a CMakeLists.txt."""
    return set(re.findall(r"\b((?:tools|tests)/[A-Za-z0-9_./-]+\.(?:py|cpp|h))\b", text))


def check_sdist(path):
    with tarfile.open(path) as archive:
        members = {name.split("/", 1)[1]: name for name in archive.getnames() if "/" in name}
        read = lambda name: archive.extractfile(members[name]).read()
        check_cpu_only_files(
            [name for name in members if name.startswith("src/") or name in ("CMakeLists.txt", "pyproject.toml")],
            read)
        if "PKG-INFO" not in members:  # synthetic archives in tests carry only the build files
            return
        cmake = cmake_inputs(read("CMakeLists.txt").decode())
        for name in (*REQUIRED, *cmake, *(f"tools/{tool}" for tool in PUBLIC_TOOLS), *(f"docs/{doc}" for doc in PUBLIC_DOCS)):
            require(name in members, f"Source distribution omits {name}")
        for name in members:
            top = name.split("/", 1)[0]
            require(top in SDIST_TOP, f"Unexpected top-level entry in sdist: {name}")
            require("__pycache__" not in name.split("/") and not name.endswith((".pyc", ".DS_Store")),
                    f"Cache or system file in sdist: {name}")
            if top == "tools":
                require(name[len("tools/"):] in PUBLIC_TOOLS, f"Study tool in sdist: {name}")
            if top == "docs":
                require(name[len("docs/"):] in PUBLIC_DOCS, f"Unlisted document in sdist: {name}")
            if name.startswith("tests/") and name.endswith(".py"):
                require(b"pytest.mark.archive" not in read(name), f"Archived test in sdist: {name}")
            if name.startswith(("tests/experiment_tools/", "tests/physics_reproductions/")):
                require(False, f"Archived test in sdist: {name}")
        require(os.path.getsize(path) < SDIST_LIMIT, f"sdist larger than {SDIST_LIMIT // 10**6} MB")
        check_metadata(read("PKG-INFO"))


class _Checkout:
    """The tracked files of a source checkout, read like the sdist's tar archive."""

    def __init__(self, root):
        self.root = Path(root)
        listed = subprocess.run(["git", "-C", str(self.root), "ls-files", "-z"], capture_output=True, check=True)
        self.members = {name: name for name in listed.stdout.decode().split("\0") if name}

    def extractfile(self, name):
        return io.BytesIO((self.root / name).read_bytes())


def check_evidence(archive, members):
    """Qualification evidence in docs/data against the sources archived with it.

    Runs on a source checkout: the evidence (about 1.8 GB) is not distributed.
    """
    control = json.loads(archive.extractfile(members["docs/data/turbulence-domain/control.json"]).read())
    require(control["passed"], "Turbulence domain control did not pass")
    # Evidence is checked against the source snapshots archived with it,
    # so later refactors of the live sources do not invalidate it.
    for name, expected in control["source_sha256"].items():
        snapshot = "docs/data/turbulence-domain/sources/" + name
        require(snapshot in members, f"Source distribution omits {snapshot}")
        actual = hashlib.sha256(archive.extractfile(members[snapshot]).read()).hexdigest()
        require(actual == expected, f"Turbulence domain control snapshot differs for {name}")
    benchmark = json.loads(archive.extractfile(members["docs/data/turbulence-benchmark/benchmark.json"]).read())
    require(benchmark["benchmark_passed"], "Turbulence benchmark did not pass")
    for name, expected in benchmark["source_sha256"].items():
        snapshot = "docs/data/turbulence-benchmark/sources/" + name
        require(snapshot in members, f"Source distribution omits {snapshot}")
        actual = hashlib.sha256(archive.extractfile(members[snapshot]).read()).hexdigest()
        require(actual == expected, f"Turbulence benchmark snapshot differs for {name}")
    raw = "docs/data/turbulence-benchmark/" + benchmark["raw_runs"]["file"]
    require(hashlib.sha256(archive.extractfile(members[raw]).read()).hexdigest() ==
            benchmark["raw_runs"]["sha256"], "Turbulence benchmark raw evidence checksum differs")
    verification = json.loads(archive.extractfile(members["docs/data/turbulence-benchmark/verification.json"]).read())
    require(verification["passed"], "Turbulence verification did not pass")
    revision = archive.extractfile(members["src/dtcc_qes/_qes_revision.txt"]).read().decode().strip()
    require(verification["qes_revision"] == benchmark["environment"]["qes_revision"] == revision,
            "Turbulence evidence has a different QES revision")
    study = "docs/data/near-wall-validation/"
    manifest = json.load(archive.extractfile(members[study + "manifest.json"]))
    evidence = list(manifest["references_sha256"])
    evidence.extend(study + "sources/" + name for name in manifest["source_sha256"])
    evidence.extend(study + "cases/" + task["id"] + ".json.gz" for task in manifest["tasks"])
    for name in evidence:
        require(name in members, f"Source distribution omits study evidence {name}")
    study = "docs/data/generated-grid-pilot/"
    manifest = json.load(archive.extractfile(members[study + "manifest.json"]))
    summary = json.load(archive.extractfile(members[study + "summary.json"]))
    audit = json.load(archive.extractfile(members[study + "audit.json"]))
    evidence = list(manifest["references_sha256"])
    evidence.extend(study + "sources/" + name for name in manifest["source_sha256"])
    if summary["complete"]:
        evidence.extend(study + name for name in ("pilot.png", "figure.json"))
    for backend in audit["backends"].values():
        evidence.extend(c["path"] for c in backend["checkpoints"])
    for backend in manifest["binaries"]:
        for task in manifest["tasks"]:
            name = study + backend + "/cases/" + task["id"] + ".json.gz"
            if not summary["complete"] and name not in members:
                continue
            require(name in members, f"Source distribution omits pilot case {name}")
            record = json.loads(gzip.decompress(archive.extractfile(members[name]).read()))
            for run in [record["run"], *record["attempts"]]:
                if run is None and not summary["complete"]:
                    continue
                require(run is not None, "Complete pilot contains an unfinished case")
                evidence.extend(origin["path"] for origin in run["checkpoint_origins"])
    for name in evidence:
        require(name in members, f"Source distribution omits pilot evidence {name}")
    study = "docs/data/vertical-refinement/"
    manifest = json.load(archive.extractfile(members[study + "manifest.json"]))
    summary = json.load(archive.extractfile(members[study + "summary.json"]))
    audit = json.load(archive.extractfile(members[study + "audit.json"]))
    evidence = list(manifest["references_sha256"])
    evidence.extend(study + "sources/" + name for name in manifest["source_sha256"])
    if summary["complete"]:
        evidence.extend(study + name for name in ("refinement.png", "figure.json"))
    for backend in audit["backends"].values():
        evidence.extend(study + c["path"] for c in backend["checkpoints"])
    for backend, tasks in manifest["task_matrix"].items():
        for task in tasks:
            name = study + backend + "/cases/" + task["id"] + ".json.gz"
            if not summary["complete"] and name not in members:
                continue
            require(name in members, f"Source distribution omits refinement case {name}")
            record = json.loads(gzip.decompress(archive.extractfile(members[name]).read()))
            for run in [record["run"], *record["attempts"]]:
                if run is None and not summary["complete"]:
                    continue
                require(run is not None, "Complete refinement study contains unfinished case")
                evidence.extend(origin["path"] for origin in run["checkpoint_origins"])
    for name in evidence:
        require(name in members, f"Source distribution omits refinement evidence {name}")
    diagnosis = json.load(archive.extractfile(members[study + "initialization.json"]))
    for name in diagnosis["source_sha256"]:
        required = study + "initialization-sources/" + name
        require(required in members, f"Source distribution omits initialization source {required}")
    for name in diagnosis["input_sha256"]:
        require(name in members, f"Source distribution omits initialization evidence {name}")
    study = "docs/data/finest-reference/"
    manifest = json.load(archive.extractfile(members[study + "manifest.json"]))
    status = json.load(archive.extractfile(members[study + "status.json"]))
    require(status["state"] == "stopped_for_runtime_review" and not status["complete"]
            and not status["reference_usable"], "Stopped study must not qualify a reference")
    evidence = list(manifest["references_sha256"])
    evidence.extend(study + "sources/" + name for name in manifest["source_sha256"])
    for name in evidence:
        require(name in members, f"Source distribution omits finest-reference evidence {name}")
    study = "docs/data/solver-control-s0/"
    manifest = json.load(archive.extractfile(members[study + "manifest.json"]))
    summary = json.load(archive.extractfile(members[study + "summary.json"]))
    require(summary["completed"] and summary["parity_passed"], "Incomplete solver-control baseline profile")
    for name, sha in manifest["files"].items():
        require(study + name in members, f"Source distribution omits solver-control baseline {name}")
        require(hashlib.sha256(archive.extractfile(members[study + name]).read()).hexdigest() == sha,
                f"Solver-control baseline evidence changed: {name}")
    study = "docs/data/solver-control-s1/"
    require(study + "manifest.json" in members, "Source distribution omits S1 manifest")
    manifest = json.load(archive.extractfile(members[study + "manifest.json"]))
    for name, sha in manifest["files"].items():
        require(study + name in members, f"Source distribution omits S1 evidence {name}")
        require(hashlib.sha256(archive.extractfile(members[study + name]).read()).hexdigest() == sha,
                f"S1 evidence changed: {name}")
    with tarfile.open(fileobj=io.BytesIO(archive.extractfile(members[study + "sources.tar.gz"]).read())) as snapshot:
        for name, sha in manifest["sources"].items():
            require(hashlib.sha256(snapshot.extractfile(name).read()).hexdigest() == sha,
                    f"S1 source snapshot changed: {name}")
    parity = json.loads(gzip.decompress(archive.extractfile(members[study + "parity.json.gz"]).read()))
    strict = [r for r in parity["comparisons"] if r["kind"] in ("revision", "team")]
    require(len(strict) == 8 and all(not r["differences"] for r in strict), "S1 bitwise comparison failed")
    require(all(r["cases"] == 429 for r in strict if r["kind"] == "revision"), "S1 comparison matrix incomplete")
    study = "docs/data/solver-control-s1a/"
    require(study + "manifest.json" in members, "Source distribution omits S1a manifest")
    manifest = json.load(archive.extractfile(members[study + "manifest.json"]))
    for name, sha in manifest["files"].items():
        require(study + name in members, f"Source distribution omits S1a evidence {name}")
        require(hashlib.sha256(archive.extractfile(members[study + name]).read()).hexdigest() == sha,
                f"S1a evidence changed: {name}")
    with tarfile.open(fileobj=io.BytesIO(archive.extractfile(members[study + "sources.tar.gz"]).read())) as snapshot:
        for name, sha in manifest["sources"].items():
            require(hashlib.sha256(snapshot.extractfile(name).read()).hexdigest() == sha,
                    f"S1a source snapshot changed: {name}")
    changes = json.loads(gzip.decompress(archive.extractfile(members[study + "changes-from-s1.json.gz"]).read()))
    for record in changes["comparisons"]:
        if record["kind"] == "revision":
            require(record["differences"] == manifest["expected_changed_records"][record["backend"]],
                    "S1a changed records differ from the reviewed condition-state correction")
        elif record["kind"] == "team":
            require(not record["differences"], "S1a differs between OpenMP teams")
    parity = json.loads(gzip.decompress(archive.extractfile(members[study + "baseline-parity.json.gz"]).read()))
    strict = [r for r in parity["comparisons"] if r["kind"] in ("revision", "team")]
    require(parity["passed"] and len(strict) == 8 and all(not r["differences"] for r in strict),
            "Corrected S1a baseline comparison failed")
    require(parity["baseline_revision"] == "sha256:" + manifest["files"]["sources.tar.gz"],
            "S1a comparison used a different corrected source snapshot")
    require(all(r["cases"] == 429 for r in strict if r["kind"] == "revision"), "S1a comparison matrix incomplete")
    study = "docs/data/solver-control-s2/"
    for name in ("docs/solver-control-s2.md", "tools/profile_solver_s2.py", "tools/check_solver_study_parity.py",
                 "tests/test_solver_s2_profile.py", study + "manifest.json"):
        require(name in members, f"Source distribution omits S2 source/evidence {name}")
    manifest = json.load(archive.extractfile(members[study + "manifest.json"]))
    require(manifest["baseline_source_id"] == "sha256:6fcdfab1abe30e254721495d2fe453f9e4c7eb89be89421df29eb44663e08d76",
            "S2 used a different corrected baseline")
    for name, sha in manifest["files"].items():
        require(study + name in members, f"Source distribution omits S2 evidence {name}")
        require(hashlib.sha256(archive.extractfile(members[study + name]).read()).hexdigest() == sha,
                f"S2 evidence changed: {name}")
    for name, index in manifest["sources"].items():
        with tarfile.open(fileobj=io.BytesIO(archive.extractfile(members[study + name]).read())) as snapshot:
            for path, sha in index["files"].items():
                require(hashlib.sha256(snapshot.extractfile(path).read()).hexdigest() == sha,
                        f"S2 source snapshot changed: {name}/{path}")
    for stage in ("baseline-corrected", "norm", "operator", "allocation", "ordering"):
        summary = json.load(archive.extractfile(members[study + stage + "/summary.json"]))
        require(summary["completed"] and summary["parity_passed"], f"S2 profile incomplete: {stage}")
    for stage in ("norm", "operator", "allocation"):
        parity = json.loads(gzip.decompress(archive.extractfile(members[study + stage + "-parity.json.gz"]).read()))
        strict = [r for r in parity["comparisons"] if r["kind"] in ("revision", "team")]
        require(parity["passed"] and len(strict) == 8 and all(not r["differences"] for r in strict),
                f"S2 strict numerical gate failed: {stage}")
    parity = json.loads(gzip.decompress(archive.extractfile(members[study + "ordering-parity.json.gz"]).read()))
    migration = [r for r in parity["comparisons"] if r["kind"] == "ordering_migration"]
    require(parity["passed"] and parity["ordering_migration"] and len(migration) == 4
            and all(r["passed"] and r["exact_serial_change_set"] for r in migration),
            "S2 serial ordering migration failed")
    for stage in ("norm", "ordering"):
        parity = json.loads(gzip.decompress(archive.extractfile(members[study + stage + "-study-parity.json.gz"]).read()))
        require(parity["passed"] and all(r["passed"] for r in parity["comparisons"]),
                f"S2 study/lexicographic gate failed: {stage}")
    study = "docs/data/solver-control-s3/"
    for name in ("docs/solver-control-s3.md", "src/qes_core/dtcc/api/monitor_types.h",
                 "src/qes_core/dtcc/monitor.h", "src/qes_core/dtcc/monitor.cpp",
                 "tests/native/check_monitor.cpp", "tests/test_monitor.py",
                 "tools/solver_monitor_probe.cpp", "tools/profile_solver_monitor.py", study + "manifest.json"):
        require(name in members, f"Source distribution omits S3 source/evidence {name}")
    manifest = json.load(archive.extractfile(members[study + "manifest.json"]))
    require(manifest["baseline_source_id"] == "sha256:931408afbf86a578b978f17dc15b8bb9f8fdccc9522ebe86da8c6c499f13d803",
            "S3 used a different S2 baseline")
    for name, sha in manifest["files"].items():
        require(study + name in members, f"Source distribution omits S3 evidence {name}")
        require(hashlib.sha256(archive.extractfile(members[study + name]).read()).hexdigest() == sha,
                f"S3 evidence changed: {name}")
    with tarfile.open(fileobj=io.BytesIO(archive.extractfile(members[study + "sources.tar.gz"]).read())) as snapshot:
        for name, sha in manifest["sources"].items():
            require(hashlib.sha256(snapshot.extractfile(name).read()).hexdigest() == sha,
                    f"S3 source snapshot changed: {name}")
    parity = json.loads(gzip.decompress(archive.extractfile(members[study + "parity.json.gz"]).read()))
    require(parity["passed"] and not parity["ordering_migration"]
            and parity["baseline_revision"] == manifest["baseline_source_id"]
            and parity["candidate"] == manifest["source_id"], "S3 strict baseline/candidate identity failed")
    require(len(parity["comparisons"]) == 12 and all(not r["differences"] for r in parity["comparisons"]),
            "S3 revision/team/backend comparison failed")
    require(all(r["cases"] == 429 for r in parity["comparisons"] if r["kind"] == "revision"),
            "S3 comparison matrix incomplete")
    summary = json.load(archive.extractfile(members[study + "profile/summary.json"]))
    require(summary["completed"] and summary["parity_passed"], "S3 bounded overhead matrix incomplete")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="+", type=Path, help="Artifact paths or directories")
    parser.add_argument("--evidence", action="store_true",
                        help="also check the qualification evidence in docs/data of this checkout")
    args = parser.parse_args()
    artifacts = []
    for path in args.paths:
        artifacts.extend(sorted(path.glob("*.whl")) + sorted(path.glob("*.tar.gz")) if path.is_dir() else [path])
    require(bool(artifacts), "No artifacts found")
    for path in artifacts:
        (check_wheel if path.suffix == ".whl" else check_sdist)(path)
        print(f"Artifact check passed: {path.name}")
    if args.evidence:
        checkout = _Checkout(ROOT)
        check_evidence(checkout, checkout.members)
        print(f"Evidence check passed: {ROOT}")


if __name__ == "__main__":
    main()
