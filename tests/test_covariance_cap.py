"""Production solver paths must retain wind while returning usable covariance."""

import numpy as np
import pytest

from dtcc_qes import wind
from fixtures.turbulence import solve


@pytest.mark.parametrize("precision", ["float32", "float64"])
@pytest.mark.parametrize("stop", ["velocity", "multiplier_change", "fixed"])
@pytest.mark.parametrize("method", ["height", "wall_distance"])
@pytest.mark.parametrize("stretched", [False, True])
@pytest.mark.parametrize("bounded", [False, True])
def test_covariance_cap_with_production_stopping(precision, stop, method, stretched, bounded):
    # Leave production tolerances, relaxation and iteration limits at their
    # public defaults; fixed work deliberately exercises incomplete iterates.
    options = dict(precision=precision, stop=stop)
    if stop == "fixed":
        options["max_iterations"] = 64
    if bounded:
        options.update(max_solve_seconds=60, monitor=wind.MonitorSpec((0, 80, 0, 60)))
    solver = wind.Solver(**options)
    grid = {}
    if stretched:
        grid["vertical_grid"] = wind.VerticalGrid.from_faces(np.r_[0, np.cumsum(np.r_[np.ones(8), np.full(8, 2.), np.full(4, 4.)])])
    actual = solve(direction=225, solver=solver, turbulence=wind.Turbulence(method), **grid)
    mean_only = solve(direction=225, solver=solver, turbulence=None, **grid)
    np.testing.assert_array_equal(actual.velocity, mean_only.velocity)
    np.testing.assert_array_equal(actual.cell_flags, mean_only.cell_flags)
    assert actual.diagnostics == mean_only.diagnostics
    if stop == "fixed":
        # MGCG's fixed work ends early at the arithmetic floor (docs/solver-control.md).
        assert actual.diagnostics.iterations == 64 or (
            solver.method == "mgcg"
            and actual.qualification["solver"]["termination_reason"] == "precision_floor")
    else:
        assert actual.diagnostics.converged
        assert actual.diagnostics.iterations < solver.max_iterations
    fields = actual.turbulence
    packed = fields.stress[fields.computed].astype(float)
    tensors = packed[:, [[0, 1, 2], [1, 3, 4], [2, 4, 5]]]
    eigenvalues = np.linalg.eigvalsh(tensors)
    bound = actual.metadata["turbulence"]["cap"]["value"]
    tolerance = 32 * np.finfo(np.float32).eps * np.max(abs(eigenvalues), axis=1)
    assert np.all(eigenvalues[:, 0] >= -tolerance)
    assert np.max(abs(eigenvalues)) <= bound * (1 + 32 * np.finfo(np.float32).eps)
    assert fields.stress_valid[fields.computed].all()
    assert actual.metadata["turbulence"]["cap"]["energy_capped_cells"] > 0
    assert actual.metadata["turbulence"]["numerics_version"] == wind.Turbulence(method).numerics_version
    assert np.isnan(fields.stress[~fields.computed]).all()


@pytest.mark.parametrize("precision", ["float32", "float64"])
@pytest.mark.parametrize("method", ["height", "wall_distance"])
def test_covariance_cap_calm_and_speed_scaling(precision, method):
    solver = wind.Solver(precision=precision, stop="fixed", max_iterations=64)
    low, high, calm = [solve(speed=speed, direction=225, solver=solver,
                             turbulence=wind.Turbulence(method)) for speed in (2, 10, 0)]
    computed = low.turbulence.computed
    for result in (high, calm):
        np.testing.assert_array_equal(result.turbulence.computed, computed)
        np.testing.assert_array_equal(result.turbulence.mixing_length, low.turbulence.mixing_length)
        assert result.turbulence.stress_valid[computed].all()
    np.testing.assert_allclose(high.velocity / 10, low.velocity / 2, rtol=0, atol=1e-5)
    np.testing.assert_allclose(high.turbulence.stress[computed] / 100,
                               low.turbulence.stress[computed] / 4, rtol=0, atol=1e-5)
    for field in ("stress", "tke", "co_eps"):
        assert np.all(getattr(calm.turbulence, field)[computed] == 0)
    assert not calm.turbulence.capped.any()
