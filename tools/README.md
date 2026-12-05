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

The study tools that ran the grid, precision, solver-control and benchmark
studies (including the native probes `vertical_grid_study`, `solver_numerics_probe`
and `solver_monitor_probe`), the AIJ validation campaigns in `validation/` and the
evidence they produced are on the `develop` branch. `make_reference.py` builds pristine QES from the
`QES-Public` fork recorded in `src/qes_core/PROVENANCE.md`; on `main`, clone it
and pass `--qes-source`.
