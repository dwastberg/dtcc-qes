# Tools

The tools distributed with the package build, test and release it:

| Tool | Use |
| --- | --- |
| `check_artifacts.py` | Release check of a wheel or sdist: licenses, CPU-only sources, contents. `--evidence` also audits `docs/data` in a development checkout. |
| `check_native_symbols.py` | Symbol audit of the native extension (CMake target `check_native_symbols`). |
| `compare_native_builds.py` | Bitwise comparison of every output of a fixed case matrix between two native builds; the first step of a [native requalification](../docs/solver-control-requalification.md). |
| `make_native_fixture.py` | Generates the native test fixture header at configure time. |
| `make_reference.py`, `make_physics_reference.py` | Regenerate the reference fixtures in `tests/fixtures/reference`. |
| `wheel_runtime_smoke.py` | Imports and runs an installed wheel outside the source tree. |
| `vertical_grid_study.cpp`, `vertical_grid_diagnostics.*`, `solver_numerics_probe.cpp`, `solver_policy_study_json.h`, `solver_monitor_probe.cpp` | Native probes compiled by the CMake test build. |

The other scripts in this directory are study tools: they ran the grid,
precision, solver-control and benchmark studies whose reports are in `docs/`
and whose evidence is in `docs/data`. They are kept for reproduction, are not
part of the source distribution, and their tests carry the `archive` pytest
marker (`pytest -m "not archive"` runs the package tests only).
`experiment_tools/` holds the utilities of the validation experiments.
