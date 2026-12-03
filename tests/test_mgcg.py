"""Multigrid-preconditioned conjugate gradient (MGCG) solver tests."""
import json
import numpy as np
import pytest

from dtcc_core.model import Building, City, GeometryType, Surface
from dtcc_qes import wind
from fixtures.cases import ONE_BUILDING
from fixtures.cities import city_case


def _make_city(buildings):
    city = City()
    for idx, (pts, height) in enumerate(buildings, 1):
        b = Building(id=str(idx))
        b.measured_height = height
        verts = np.c_[np.asarray(pts, dtype=float), np.zeros(len(pts))]
        b.add_geometry(Surface(vertices=verts), GeometryType.LOD0)
        city.add_building(b)
    return city


def test_solver_method_validation_and_serialization():
    default = wind.Solver()
    assert default.method == "sor"
    assert "method" not in default.to_dict()

    mg = wind.Solver(method="mgcg")
    payload = mg.to_dict()
    assert payload["method"] == "mgcg"
    assert wind.Solver.from_dict(json.loads(json.dumps(payload))) == mg

    with pytest.raises(ValueError, match="method"):
        wind.Solver(method="cg")

    with pytest.raises(ValueError, match="method"):
        wind.Solver(policy="pedestrian-v1", method="mgcg")

    with pytest.raises(ValueError, match="mgcg"):
        wind.Solver(max_solve_seconds=10.0, method="mgcg")

    with pytest.raises(ValueError, match="mgcg"):
        wind.Solver(monitor=wind.MonitorSpec((0, 40, 0, 40)), method="mgcg")


@pytest.mark.parametrize("precision", ["float32", "float64"])
def test_mgcg_matches_converged_sor_single_building(precision):
    city, condition, grid, _ = city_case(ONE_BUILDING)
    ref = wind.run(
        city, **condition, **grid,
        solver=wind.Solver(precision="float64", stop="velocity", velocity_tolerance=1e-6, max_iterations=2000),
    )
    mg = wind.run(
        city, **condition, **grid,
        solver=wind.Solver(method="mgcg", precision=precision, stop="velocity", velocity_tolerance=5e-4),
    )
    assert mg.diagnostics.converged
    assert mg.diagnostics.iterations < 50
    assert mg.solver["spec"]["method"] == "mgcg"
    assert mg.diagnostics.max_divergence < 1e-2

    fluid = (mg.cell_flags != 0) & (mg.cell_flags != 2)
    diff = np.linalg.norm(mg.velocity[fluid] - ref.velocity[fluid], axis=-1)
    rms = float(np.sqrt(np.mean(diff * diff)))
    assert rms < 5e-3


def test_mgcg_stretched_vertical_grid_auto():
    city, condition, grid, _ = city_case(ONE_BUILDING)
    vg = wind.VerticalGrid.auto()
    ref = wind.run(
        city, **condition, **grid, vertical_grid=vg,
        solver=wind.Solver(precision="float64", stop="velocity", velocity_tolerance=1e-6, max_iterations=2500),
    )
    mg = wind.run(
        city, **condition, **grid, vertical_grid=vg,
        solver=wind.Solver(method="mgcg", precision="float32", stop="velocity", velocity_tolerance=5e-4),
    )
    assert mg.diagnostics.converged
    assert mg.diagnostics.iterations < 60
    fluid = (mg.cell_flags != 0) & (mg.cell_flags != 2)
    diff = np.linalg.norm(mg.velocity[fluid] - ref.velocity[fluid], axis=-1)
    rms = float(np.sqrt(np.mean(diff * diff)))
    assert rms < 5e-3


def test_mgcg_narrow_alley_and_courtyard():
    # Two buildings separated by a 1-cell alley (2 m at 2 m resolution) plus an enclosed courtyard.
    buildings = [
        ([(20, 20), (32, 20), (32, 40), (20, 40)], 14.0),
        ([(34, 20), (46, 20), (46, 40), (34, 40)], 14.0),
        ([(20, 50), (46, 50), (46, 54), (20, 54)], 10.0),
        ([(20, 66), (46, 66), (46, 70), (20, 70)], 10.0),
        ([(20, 54), (24, 54), (24, 66), (20, 66)], 10.0),
        ([(42, 54), (46, 54), (46, 66), (42, 66)], 10.0),
    ]
    city = _make_city(buildings)
    grid = dict(resolution=2.0, bounds=(0, 0, 0, 68, 90, 36))
    ref = wind.run(
        city, speed=5.0, direction=240.0, **grid, footprints=wind.Footprints(),
        solver=wind.Solver(precision="float64", stop="velocity", velocity_tolerance=1e-6, max_iterations=2500),
    )
    mg = wind.run(
        city, speed=5.0, direction=240.0, **grid, footprints=wind.Footprints(),
        solver=wind.Solver(method="mgcg", precision="float32", stop="velocity", velocity_tolerance=5e-4),
    )
    assert mg.diagnostics.converged
    assert mg.diagnostics.iterations < 50
    fluid = (mg.cell_flags != 0) & (mg.cell_flags != 2)
    diff = np.linalg.norm(mg.velocity[fluid] - ref.velocity[fluid], axis=-1)
    assert float(np.sqrt(np.mean(diff * diff))) < 5e-3


def test_mgcg_stop_rules_and_calm_wind():
    city, condition, grid, _ = city_case(ONE_BUILDING)

    legacy = wind.run(
        city, **condition, **grid,
        solver=wind.Solver(method="mgcg", stop="multiplier_change", tolerance=1e-5, max_iterations=200),
    )
    assert legacy.diagnostics.converged
    assert legacy.diagnostics.iterations < 60

    fixed = wind.run(
        city, **condition, **grid,
        solver=wind.Solver(method="mgcg", stop="fixed", max_iterations=5),
    )
    assert fixed.diagnostics.iterations == 5
    assert fixed.diagnostics.converged

    calm = wind.run(
        city, speed=0.0, direction=270.0, **grid,
        solver=wind.Solver(method="mgcg"),
    )
    assert calm.diagnostics.converged
    assert np.all(calm.velocity == 0.0)


def test_mgcg_prepared_model_reuses_hierarchy():
    city, condition, grid, _ = city_case(ONE_BUILDING)
    solver = wind.Solver(method="mgcg", precision="float32", stop="velocity", velocity_tolerance=5e-4)
    with wind.prepare(city, **condition, **grid, solver=solver) as model:
        r1 = model.run(speed=5.0, direction=270.0)
        r2 = model.run(speed=5.0, direction=90.0)
        r3 = model.run(speed=5.0, direction=270.0)
    assert r1.diagnostics.converged and r2.diagnostics.converged and r3.diagnostics.converged
    np.testing.assert_allclose(r1.velocity, r3.velocity, atol=1e-6)
    # Second solve reuses cached hierarchy so workspace build time is negligible.
    assert r2.metadata["timings"]["native"]["workspace_seconds"] < 1e-3


def test_mgcg_method_round_trips_through_dataset_payload():
    from dtcc_qes.datasets import QESWindArgs
    payload = wind.Solver(method="mgcg").to_dict()
    assert payload["method"] == "mgcg"
    args = QESWindArgs(bounds=[0, 0, 24, 24], solver=payload)
    assert args.wind_options()["solver"] == wind.Solver(method="mgcg")
