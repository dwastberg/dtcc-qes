"""Multigrid-preconditioned conjugate gradient (MGCG) solver tests."""
import json
import numpy as np
import pytest

from dtcc_core.model import Building, City, GeometryType, Surface
from dtcc_qes import wind
from fixtures.cases import FLAT, ONE_BUILDING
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
    assert default.method == "mgcg" and default.to_dict()["method"] == "mgcg"
    assert "method" not in wind.Solver(method="sor").to_dict()  # the former default

    mg = wind.Solver(method="mgcg")
    payload = mg.to_dict()
    assert payload["method"] == "mgcg"
    assert wind.Solver.from_dict(json.loads(json.dumps(payload))) == mg

    with pytest.raises(ValueError, match="method"):
        wind.Solver(method="cg")

    with pytest.raises(ValueError, match="relaxation"):
        wind.Solver(method="mgcg", relaxation=1.9)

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
        solver=wind.Solver(method="mgcg", stop="multiplier_change", tolerance=1e-4, max_iterations=200),
    )
    assert legacy.diagnostics.converged
    assert legacy.diagnostics.iterations < 60
    assert legacy.solver["stop_estimate"]["termination"] == "legacy_tolerance"

    # Fixed work reports the multiplier rule, as SOR does: five steps leave a large change.
    fixed = wind.run(
        city, **condition, **grid,
        solver=wind.Solver(method="mgcg", stop="fixed", max_iterations=5),
    )
    assert fixed.diagnostics.iterations == 5
    assert fixed.solver["stop_estimate"]["termination"] == "fixed_work"
    assert not fixed.diagnostics.converged
    assert fixed.solver["stop_estimate"]["change"][-1] > 0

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


_RULES = {
    "velocity_5e-4": dict(stop="velocity", velocity_tolerance=5e-4),
    "velocity_1e-6": dict(stop="velocity", velocity_tolerance=1e-6, max_iterations=200),
    "multiplier_1e-5": dict(stop="multiplier_change", tolerance=1e-5, max_iterations=200),
    "multiplier_2e-7": dict(stop="multiplier_change", tolerance=2e-7, max_iterations=200),
    "fixed_5": dict(stop="fixed", max_iterations=5),
    "fixed_40": dict(stop="fixed", max_iterations=40),
}


@pytest.mark.parametrize("rule", list(_RULES))
@pytest.mark.parametrize("precision", ["float32", "float64"])
@pytest.mark.parametrize("case", ["flat", "one_building"])
def test_mgcg_reported_outcome_satisfies_rule(case, precision, rule):
    """Whatever MGCG reports must hold for the values it reports."""
    city, condition, grid, _ = city_case(FLAT if case == "flat" else ONE_BUILDING)
    spec = wind.Solver(method="mgcg", precision=precision, **_RULES[rule])
    result = wind.run(city, **condition, **grid, solver=spec)
    d = result.diagnostics
    stop = result.solver["stop_estimate"]
    termination = stop["termination"]
    exact = termination == "exact_solution"
    within = d.max_lagrange_multiplier_change <= d.tolerance

    assert result.qualification["solver"]["termination_reason"] == termination
    assert result.qualification["solver"]["legacy_converged"] == (exact or within)
    if spec.stop != "velocity":
        assert d.converged == (exact or within)
    if termination == "legacy_tolerance":
        assert spec.stop == "multiplier_change" and within
    if termination == "fixed_work":
        assert spec.stop == "fixed" and d.iterations == spec.max_iterations
    if termination == "velocity_estimate":
        assert spec.stop == "velocity" and d.converged
        assert stop["estimate"][-1] <= spec.velocity_tolerance
    if termination == "precision_floor":
        assert stop["floor_trigger"] == "residual"
        assert d.iterations < spec.max_iterations
        assert d.converged == (spec.stop == "velocity" or within)
    if termination == "iteration_limit":
        assert d.iterations == spec.max_iterations and not d.converged
    if case == "flat":  # log inflow over flat ground is divergence-free
        assert exact and d.iterations == 0 and d.converged
    else:
        assert not exact and d.iterations >= 1


def test_mgcg_multiplier_rule_at_cap_reports_its_rule():
    """A change within tolerance at the iteration cap is the rule's stop, as with SOR."""
    city, condition, grid, _ = city_case(ONE_BUILDING)
    result = wind.run(city, **condition, **grid, solver=wind.Solver(
        method="mgcg", stop="multiplier_change", tolerance=100.0, max_iterations=1))
    d = result.diagnostics
    assert d.iterations == 1 and d.max_lagrange_multiplier_change <= 100.0 and d.converged
    assert result.solver["stop_estimate"]["termination"] == "legacy_tolerance"
    assert result.qualification["solver"]["execution"] == "completed"


def test_mgcg_floor_stop_message_names_the_floor():
    city, condition, grid, _ = city_case(ONE_BUILDING)
    with pytest.raises(wind.ConvergenceError, match="precision_floor.*float64") as caught:
        wind.run(city, **condition, **grid, solver=wind.Solver(
            method="mgcg", precision="float32", stop="multiplier_change", tolerance=2e-7,
            max_iterations=200, raise_on_failure=True))
    assert "max_iterations" not in str(caught.value)
    # Unconverged: the float32 floor lies above the requested multiplier change.
    assert not caught.value.diagnostics.converged
    assert caught.value.diagnostics.max_lagrange_multiplier_change > 2e-7


def test_mgcg_is_reproducible_across_runs_and_thread_teams():
    """Inner products are summed per row in a fixed order, so neither repetition nor
    the OpenMP team changes the iterates (an OpenMP reduction combines in any order)."""
    import hashlib, os, subprocess, sys
    script = (
        "import hashlib, sys; sys.path.insert(0, 'tests')\n"
        "from dtcc_qes import wind\n"
        "from fixtures.cities import city_case\n"
        "from fixtures.cases import ONE_BUILDING\n"
        "city, condition, grid, _ = city_case(ONE_BUILDING)\n"
        "for precision in ('float32', 'float64'):\n"
        "    for _ in range(2):\n"
        "        r = wind.run(city, **condition, **grid, solver=wind.Solver(method='mgcg', precision=precision))\n"
        "        print(precision, repr(r.diagnostics.max_lagrange_multiplier_change), r.diagnostics.iterations,\n"
        "              hashlib.sha256(r.velocity.tobytes()).hexdigest())\n")
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    outputs = []
    for threads in ("1", "3"):
        out = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=True, cwd=root,
                             timeout=120, env=os.environ | {"OMP_NUM_THREADS": threads, "OMP_DYNAMIC": "FALSE"})
        lines = out.stdout.split("\n")
        assert lines[0] == lines[1] and lines[2] == lines[3]  # repeated solves
        outputs.append(out.stdout)
    assert outputs[0] == outputs[1]  # thread teams
