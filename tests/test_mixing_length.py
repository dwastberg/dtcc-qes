"""Geometry-only closure length: analytic support, parity, cache and ownership."""

from dataclasses import fields
from concurrent.futures import ThreadPoolExecutor
import threading

import numpy as np
import pytest
from dtcc_core.model import City
from shapely.geometry import box

from dtcc_qes import _qes, wind
from fixtures.cases import ONE_BUILDING
from fixtures.cities import city_case
from fixtures.footprints import building, city

pytestmark = pytest.mark.usefixtures("dtcc_logger")


@pytest.mark.parametrize("method", ["height", "wall_distance"])
@pytest.mark.parametrize("faces", [np.arange(0, 9, 2), np.array([0, .5, 1.5, 3, 6, 8])])
def test_empty_shallow_domain_needs_no_turbulence_or_solve(method, faces):
    before = _qes._resource_usage()
    with wind.prepare(City(), speed=5, direction=270, bounds=(100, 200, 30, 120, 220, 38),
                      vertical_grid=wind.VerticalGrid.from_faces(faces)) as model:
        prepared = model.preparation_timings
        usage = _qes._resource_usage()
        assert usage["solver_workspace"]["objects"] == before["solver_workspace"]["objects"]
        value = model.mixing_length(method)
        assert not value.metadata["geometry_reused"]
        again = model.mixing_length(method)
        assert again.metadata["geometry_reused"]
        assert again.metadata["timings"]["computation_seconds"] == 0
        assert model.preparation_timings == prepared
        assert _qes._resource_usage()["solver_workspace"] == usage["solver_workspace"]
    assert isinstance(value, wind.MixingLengthField)
    assert value.origin == (100, 200, 30)
    assert value.values.shape == (len(faces)-1, 10, 10)
    assert value.values.dtype == np.float32 and value.fluid.dtype == bool
    assert value.fluid.all()
    np.testing.assert_array_equal(value.z_faces, faces)
    expected = np.broadcast_to(np.float32(.4)*value.z[:, None, None], value.values.shape)
    np.testing.assert_array_equal(value.values, expected)


@pytest.mark.parametrize("faces", [np.arange(0, 41, 2), np.arange(0, 13, 2),
                                  np.r_[0, 1, 2, 4, 8, 12, 20, 24, 26, 28, 32, 40]])
def test_every_fluid_cell_matches_box_ground_and_transition_oracle(faces):
    # Voxel-aligned solid, close enough to each lateral strip to exercise walls.
    source = city(building("block", box(4, 4, 16, 16), 8))
    with wind.prepare(source, speed=5, direction=270, bounds=(0, 0, 0, 22, 22, float(faces[-1])),
                      vertical_grid=wind.VerticalGrid.from_faces(faces)) as model:
        actual = model.mixing_length()
        height = model.mixing_length("height")
    z, y, x = np.meshgrid(actual.z, actual.y, actual.x, indexing="ij")
    expected_fluid = ~((x > 4) & (x < 16) & (y > 4) & (y < 16) & (z < 8))
    np.testing.assert_array_equal(actual.fluid, expected_fluid)
    np.testing.assert_array_equal(height.fluid, expected_fluid)
    gx, gy, gz = np.maximum(4-x, np.maximum(x-16, 0)), np.maximum(4-y, np.maximum(y-16, 0)), np.maximum(z-8, 0)
    distance = np.minimum(z, np.sqrt(gx.astype(float)**2+gy.astype(float)**2+gz.astype(float)**2))
    weight = np.clip((z.astype(float)-24)/4.8, 0, 1)
    expected = np.float32(.4) * ((1-weight)*distance+weight*z)
    np.testing.assert_allclose(actual.values[actual.fluid], expected[actual.fluid], rtol=2e-7)
    np.testing.assert_array_equal(height.values[height.fluid], (np.float32(.4)*z)[height.fluid])
    assert np.isnan(actual.values[~actual.fluid]).all()
    assert np.isfinite(actual.values[-1]).all()
    if faces[-1] > 24:
        assert np.any((weight > 0) & (weight < 1))


@pytest.mark.parametrize("precision", ["float32", "float64"])
@pytest.mark.parametrize("turbulence", [None, wind.Turbulence("height"), wind.Turbulence("wall_distance")])
def test_cache_method_switches_and_direction_changes_leave_simulation_exact(precision, turbulence):
    source, condition, grid, _ = city_case(ONE_BUILDING)
    options = dict(grid, turbulence=turbulence, solver=wind.Solver(stop="fixed", max_iterations=12, precision=precision))
    with wind.prepare(source, **condition, **options) as model:
        for method in ("wall_distance", "height", "wall_distance"):
            length = model.mixing_length(method)
            cached = model.mixing_length(method)
            assert cached.metadata["geometry_reused"]
            np.testing.assert_array_equal(length.values, cached.values)
            for direction in (270, 33):
                profile = condition["profile"].with_direction(direction)
                result = model.run(profile)
                fresh = wind.run(source, profile, **options)
                np.testing.assert_array_equal(result.velocity, fresh.velocity)
                np.testing.assert_array_equal(length.fluid, ~np.isin(result.cell_flags, (0, 2)))
                assert result.diagnostics == fresh.diagnostics
                for axis in ("x", "y", "z", "z_faces"):
                    np.testing.assert_array_equal(getattr(length, axis), getattr(result, axis))
                if turbulence is not None:
                    for field in fields(result.turbulence):
                        np.testing.assert_array_equal(getattr(result.turbulence, field.name), getattr(fresh.turbulence, field.name))
                    t = result.turbulence
                    assert np.isnan(t.mixing_length[~t.computed]).all()
                    if method == turbulence.mixing_length:
                        np.testing.assert_array_equal(length.values[t.computed], t.mixing_length[t.computed])
            np.testing.assert_array_equal(model.mixing_length(method).values, length.values)


def test_owned_exports_and_cache_release():
    source, condition, grid, _ = city_case(ONE_BUILDING)
    before = _qes._resource_usage()["wind_grid"]["bytes"]
    with wind.prepare(source, **condition, **grid, turbulence=wind.Turbulence("wall_distance")) as model:
        first = model.mixing_length()
        assert not first.metadata["geometry_reused"]  # Released after turbulence Lm copy; recomputed on demand.
        expected = first.values.copy()
        first.values[:] = -1
        first.fluid[:] = False
        first.x[:] = -100
        first.metadata["timings"]["computation_seconds"] = -1
        second = model.mixing_length()
        assert second.metadata["geometry_reused"]
        np.testing.assert_array_equal(second.values, expected)
        assert second.fluid.any() and (second.x > 0).all()
        assert second.metadata["timings"]["computation_seconds"] == 0
        assert not np.shares_memory(first.values, second.values)
        for method in (None, True, 1, [], "unknown"):
            with pytest.raises(ValueError, match="method must"):
                model.mixing_length(method)
    assert _qes._resource_usage()["wind_grid"]["bytes"] == before
    np.testing.assert_array_equal(second.values, expected)
    with pytest.raises(RuntimeError, match="closed"):
        model.mixing_length()


@pytest.mark.parametrize("precision", ["float32", "float64"])
@pytest.mark.parametrize("stop", ["velocity", "multiplier_change", "fixed"])
@pytest.mark.parametrize("method", ["height", "wall_distance"])
def test_geometry_cache_switches_preserve_capped_production_runs(precision, stop, method):
    from fixtures.prepared import assert_same

    source, condition, grid, _ = city_case(ONE_BUILDING)
    profile = condition["profile"].with_direction(225)
    control = dict(precision=precision, stop=stop, max_solve_seconds=60,
                   monitor=wind.MonitorSpec((0, 80, 0, 60)))
    if stop == "fixed":
        control["max_iterations"] = 64
    options = dict(grid, solver=wind.Solver(**control), turbulence=wind.Turbulence(method))
    expected = wind.run(source, profile, **options)
    with wind.prepare(source, profile, **options) as model:
        original = model.mixing_length(method)
        # Leave the native geometry cache holding the other method. Turbulence
        # must retain its prepared lengths through monitoring and final export.
        other = "height" if method == "wall_distance" else "wall_distance"
        edited = model.mixing_length(other)
        edited.values[:] = -100
        actual = model.run(profile)
        assert_same(actual, expected)
        assert actual.metadata["turbulence"]["cap"]["energy_capped_cells"] > 0
        support = actual.turbulence.computed
        np.testing.assert_array_equal(original.values[support], actual.turbulence.mixing_length[support])
        np.testing.assert_array_equal(model.mixing_length(method).values, original.values)


def test_concurrent_export_run_and_close_reject(monkeypatch):
    entered, release = threading.Event(), threading.Event()
    original = _qes.WindRunner

    class Runner:
        def __init__(self):
            self.native = original()

        def prepare(self, *args, **kwargs):
            return self.native.prepare(*args, **kwargs)

        def mixing_length(self, *args):
            entered.set()
            assert release.wait(10)
            return self.native.mixing_length(*args)

    monkeypatch.setattr(_qes, "WindRunner", Runner)
    with wind.prepare(City(), speed=5, direction=270, bounds=(0, 0, 0, 20, 20, 20)) as model:
        with ThreadPoolExecutor(1) as pool:
            pending = pool.submit(model.mixing_length)
            try:
                assert entered.wait(10)
                for operation in (model.mixing_length, model.close, lambda: model.run(speed=5, direction=270)):
                    with pytest.raises(RuntimeError, match="already in use"):
                        operation()
            finally:
                release.set()
            assert np.isfinite(pending.result().values).all()
