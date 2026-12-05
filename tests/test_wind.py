"""wind.run end to end: the frozen reference archives, convergence handling, bounds, invalid options and logging."""
from fixtures.oracles import assert_wind_archive
import copy
import gc
import json
import logging
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
from dtcc_core.model import Bounds
from dtcc_qes import _qes, wind

from fixtures.cities import city_case
from fixtures.cases import CASES, FLAT, ONE_BUILDING, reference_path
from fixtures.specs import reference_parameterizations

pytestmark = pytest.mark.usefixtures("dtcc_logger")


@pytest.mark.parametrize("case", CASES.values(), ids=CASES)
@pytest.mark.parametrize("translation", [(0, 0, 0), (1e9, -2e9, 100)])
def test_public_api_matches_references(case, translation):
    city, condition, grid, solver = city_case(case, translation)
    before = [building.lod0.vertices.copy() for building in city.buildings]
    # The frozen archives are of the model of earlier releases (without the default package).
    result = wind.run(city, **condition, **grid, **solver, parameterizations=reference_parameterizations())
    with np.load(reference_path(case)) as reference:
        assert_wind_archive(result,reference)
    assert result.origin == translation
    assert result.diagnostics.converged
    assert result.metadata["domain"]["effective_bounds"] == grid["bounds"]
    assert result.metadata["versions"]["qes"]["revision"]
    assert result.metadata["versions"]["native_build"]["openmp_enabled"] is _qes.openmp_enabled
    assert result.metadata["model"]["backend"] == _qes.cpu_backend
    assert result.metadata["versions"]["dtcc_core"]["version"]
    assert result.metadata["model"]["sensor"] == (case.wind.sensor_x, case.wind.sensor_y)
    saved_velocity = result.velocity.copy()
    gc.collect()
    assert result.velocity.flags.c_contiguous and result.velocity.flags.writeable
    assert result.velocity.dtype == np.float32
    np.testing.assert_array_equal(result.velocity, saved_velocity)
    for old, building in zip(before, city.buildings):
        np.testing.assert_array_equal(building.lod0.vertices, old)
    json.dumps(result.metadata, allow_nan=False)


def test_automatic_bounds_are_translation_invariant():
    outputs = []
    for translation in ((0, 0, 0), (1e9, -2e9, 100)):
        city, condition, _, solver = city_case(ONE_BUILDING, translation)
        outputs.append(wind.run(city, **condition, **solver))
    np.testing.assert_array_equal(outputs[0].velocity, outputs[1].velocity)
    np.testing.assert_array_equal(outputs[0].cell_flags, outputs[1].cell_flags)
    np.testing.assert_array_equal(np.asarray(outputs[1].origin) - outputs[0].origin, (1e9, -2e9, 100))
    assert outputs[0].metadata["domain"]["effective_horizontal_padding"] == 20


def test_empty_city_requires_bounds():
    city, condition, _, _ = city_case(FLAT)
    with pytest.raises(ValueError, match="empty city.*explicit"):
        wind.run(city, **condition)


def test_limits_checked_before_native_allocation(monkeypatch):
    from dtcc_qes import _qes

    monkeypatch.setattr(_qes, "WindRunner", lambda: pytest.fail("Native allocation occurred"))
    city, condition, _, _ = city_case(FLAT)
    with pytest.raises(ValueError, match="max_cells"):
        wind.run(city, **condition, bounds=(0, 0, 0, 80, 60, 40), max_cells=100)
    with pytest.raises(ValueError, match="10000"):
        wind.run(city, **condition, bounds=(0, 0, 0, 1e6, 60, 40))


def test_nonconvergence_warns_by_default(caplog):
    city, condition, grid, _ = city_case(ONE_BUILDING)
    result = wind.run(city, **condition, **grid, solver=wind.Solver(stop="multiplier_change", max_iterations=1))
    assert not result.diagnostics.converged and result.diagnostics.iterations == 1
    assert result.velocity.shape == result.cell_flags.shape + (3,)
    assert np.isfinite(result.velocity).all()
    warnings = [record for record in caplog.records if record.levelno == logging.WARNING]
    assert len(warnings) == 1 and "did not converge" in warnings[0].message
    assert "after 1 iterations" in warnings[0].message
    assert "maximum Lagrange multiplier change" in warnings[0].message
    assert not any(record.levelno >= logging.ERROR for record in caplog.records)


def test_nonconvergence_can_raise_and_the_exception_does_not_retain_the_native_domain(monkeypatch):
    from dtcc_qes import _qes

    original = _qes.WindRunner
    active = []

    class TrackedRunner:
        def __init__(self):
            self.native = original()
            active.append(True)

        def prepare(self, *args, **kwargs):
            self.native.prepare(*args, **kwargs)

        def solve(self, *args, **kwargs):
            return self.native.solve(*args, **kwargs)

        def __del__(self):
            active.pop()

    monkeypatch.setattr(_qes, "WindRunner", TrackedRunner)
    city, condition, grid, _ = city_case(ONE_BUILDING)
    with pytest.raises(wind.ConvergenceError, match="maximum Lagrange multiplier change") as retained:
        wind.run(city, **condition, **grid, solver=wind.Solver(stop="multiplier_change", max_iterations=1, raise_on_failure=True))
    assert retained.value.diagnostics.iterations == 1 and not retained.value.diagnostics.converged
    assert not active


def test_bounds_expand_upper_edges_and_preserve_lower_origin():
    city, condition, _, _ = city_case(FLAT)
    grid = dict(bounds=Bounds(xmin=10, ymin=20, zmin=30, xmax=17, ymax=29, zmax=35))
    result = wind.run(city, **condition, **grid)
    assert result.origin == (10, 20, 30)
    assert result.velocity.shape == (3, 5, 4, 3)
    assert result.metadata["domain"]["effective_bounds"] == (10, 20, 30, 18, 30, 36)
    # A bound a rounding error above a cell face is never rounded inward.
    xmax = 80 + 1e-11
    result = wind.run(city, **condition, bounds=(0, 0, 0, xmax, 60, 40))
    assert result.metadata["domain"]["effective_bounds"][3] >= xmax
    assert len(result.x) == 41


@pytest.mark.parametrize("profile,options", [
    (dict(speed=-1), {}), (dict(direction=360), {}), (dict(direction=float("nan")), {}), (dict(speed=True), {}),
    (dict(roughness_length=0), {}), (dict(reference_height=1e-20), {}),
    (dict(reference_height=1e38, roughness_length=1e-38), {}), (dict(speed=10**1000), {}), (dict(speed=1e300), {}),
    ({}, dict(resolution=0)), ({}, dict(resolution=1e-100)),
    ({}, dict(horizontal_padding=-1)), ({}, dict(vertical_clearance=-1)),
    ({}, dict(max_cells=True)), ({}, dict(bounds=(0, 0, 0, 1, 2))), ({}, dict(bounds=(0, 0, 0, 0, 2, 3))),
    ({}, dict(solver=dict(tolerance=1e-12))), ({}, dict(solver=dict(max_iterations=0))),
    ({}, dict(solver=dict(raise_on_failure="false"))), ({}, dict(terrain=float("inf"))),
])
def test_options_reject_invalid_values_before_native_allocation(profile, options, monkeypatch):
    monkeypatch.setattr(_qes, "WindRunner", lambda: pytest.fail("Native allocation occurred"))
    city, condition, grid, _ = city_case(ONE_BUILDING)
    base = condition["profile"]
    profile = dict(speed=base.speed, direction=base.direction, reference_height=base.reference_height,
                   roughness_length=base.roughness_length) | profile
    with pytest.raises(ValueError):
        if "solver" in options:
            options = dict(options, solver=wind.Solver(**options["solver"]))
        wind.run(city, wind.LogProfile(**profile), **(grid | options))


def test_bounds_are_snapshotted_without_mutating_the_input():
    city, condition, _, _ = city_case(FLAT)
    bounds = Bounds(xmin=0, ymin=0, zmin=0, xmax=10, ymax=10, zmax=10)
    result = wind.run(city, **condition, bounds=bounds)
    assert bounds.xmax == 10
    bounds.xmax = 99
    assert result.metadata["domain"]["requested_bounds"] == (0, 0, 0, 10, 10, 10)


def test_public_success_failures_and_shutdown_are_silent_with_logging_disabled():
    script = f"""
import sys, logging
sys.path.insert(0, {str(Path(__file__).parent)!r})
from dtcc_core.common import get_python_logger
from dtcc_qes import wind
from fixtures.cases import ONE_BUILDING
from fixtures.cities import city_case
logger = get_python_logger('dtcc-qes')
logger.handlers = [logging.NullHandler()]
city, condition, grid, solver = city_case(ONE_BUILDING)
for repeat in range(3):
    assert wind.run(city, **condition, **grid).diagnostics.converged
    city.buildings[0].measured_height = 0
    try:
        wind.run(city, **condition, **grid)
    except ValueError as error:
        assert "Building '0'" in str(error)
    else:
        raise AssertionError('Missing height validation')
    city.buildings[0].measured_height = 8
    result = wind.run(city, **condition, **grid, solver=wind.Solver(stop="multiplier_change", max_iterations=1))
    assert not result.diagnostics.converged
assert wind.run(city, **condition, **grid).diagnostics.converged
"""
    completed = subprocess.run([sys.executable, "-c", script], capture_output=True, timeout=60)
    assert completed.returncode == 0, completed.stderr.decode(errors="replace")
    assert completed.stdout == completed.stderr == b""


def test_repeated_public_calls_preserve_all_city_state_and_own_results():
    city, condition, grid, _ = city_case(ONE_BUILDING)
    building = city.buildings[0]
    city._bounds = Bounds(xmin=0, ymin=0, zmin=0, xmax=80, ymax=60, zmax=40)
    building.attributes["source"] = {"values": [1, 2]}
    before = copy.deepcopy(city)
    first = wind.run(city, **condition, **grid)
    second = wind.run(city, profile=wind.LogProfile(condition["profile"].speed,90,reference_height=condition["profile"].reference_height,roughness_length=condition["profile"].roughness_length), **grid)
    third = wind.run(city, **condition, **grid)
    np.testing.assert_array_equal(first.velocity, third.velocity)
    assert not np.array_equal(first.velocity, second.velocity)
    assert not np.shares_memory(first.velocity, third.velocity)
    assert building.attributes == before.buildings[0].attributes
    assert vars(city._bounds) == vars(before._bounds)
    np.testing.assert_array_equal(building.lod0.vertices, before.buildings[0].lod0.vertices)
    for current, old in ((city, before), (building, before.buildings[0]), (building.lod0, before.buildings[0].lod0)):
        np.testing.assert_array_equal(current.transform.affine, old.transform.affine)


def test_impossible_padding_fails_without_numpy_overflow():
    city, condition, _, _ = city_case(ONE_BUILDING)
    with pytest.raises(ValueError, match="padding.*10000"):
        wind.run(city, **condition, horizontal_padding=1e308)


def test_permissive_tolerance_still_measures_a_solve():
    city, condition, grid, _ = city_case(ONE_BUILDING)
    result = wind.run(city, **condition, **grid, solver=wind.Solver(tolerance=2))
    assert result.diagnostics.iterations > 0
    assert np.isfinite(result.diagnostics.max_lagrange_multiplier_change)
