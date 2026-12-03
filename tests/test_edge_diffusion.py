"""Shear-layer diffusion of the parameterized perturbation (``Parameterizations.edge_diffusion``)."""
import numpy as np
import pytest
from dtcc_qes import _qes, wind
from fixtures.geometry import tower_city
from fixtures.specs import pedestrian_solver
from fixtures.wake import SINGLE, single

LEE = 110.0  # lee face of the single 20 x 30 x 20 m building (x from 90 to 110, y from 85 to 115)


def test_round_trip_and_default():
    assert wind.Parameterizations().edge_diffusion == _qes.ModelSettings().edge_diffusion == 0.
    assert wind.Parameterizations().edge_diffusion_floor == _qes.ModelSettings().edge_diffusion_floor == 0.
    assert wind.Parameterizations().edge_diffusion_keep_far_wake is _qes.ModelSettings().edge_diffusion_keep_far_wake is False
    spec = wind.Parameterizations(edge_diffusion=.072, edge_diffusion_floor=.5, edge_diffusion_keep_far_wake=True)
    assert wind.Parameterizations.from_dict(spec.to_dict()) == spec
    old = spec.to_dict()
    del old["edge_diffusion"], old["edge_diffusion_floor"], old["edge_diffusion_keep_far_wake"]
    assert wind.Parameterizations.from_dict(old) == wind.Parameterizations()


@pytest.mark.parametrize("value", [-.01, .51, float("nan"), float("inf"), "x", True])
def test_invalid_rate(value):
    with pytest.raises(ValueError, match="edge_diffusion"):
        wind.Parameterizations(edge_diffusion=value)


@pytest.mark.parametrize("changes", [dict(edge_diffusion=.072, edge_diffusion_floor=1.5),
                                     dict(edge_diffusion=.072, edge_diffusion_floor=-.1),
                                     dict(edge_diffusion_floor=.5)])
def test_invalid_floor(changes):
    with pytest.raises(ValueError, match="edge_diffusion_floor"):
        wind.Parameterizations(**changes)


@pytest.mark.parametrize("changes, match", [(dict(edge_diffusion_keep_far_wake=True), "requires edge_diffusion"),
                                            (dict(edge_diffusion=.072, edge_diffusion_keep_far_wake=1), "must be a bool")])
def test_invalid_keep_far_wake(changes, match):
    with pytest.raises(ValueError, match=match):
        wind.Parameterizations(**changes)


@pytest.mark.parametrize("changes", [dict(wake=3), dict(wake_blend=.072)])
def test_not_combined_with_other_wake_spreading(changes):
    with pytest.raises(ValueError, match="edge_diffusion cannot be combined"):
        wind.Parameterizations(edge_diffusion=.072, **changes)
    model = _qes.ModelSettings()
    model.wake_flag = changes.get("wake", 2)
    model.wake_blend = changes.get("wake_blend", 0.)
    model.edge_diffusion = .072
    with pytest.raises(ValueError, match="edge_diffusion"):
        _qes.WindRunner().prepare(_qes.GridConfig(), model, vertices=np.empty((0, 2)),
                                  offsets=np.zeros(1, np.int64), heights=np.empty(0),
                                  base_heights=np.empty(0), ids=np.empty(0, np.int64))


def test_default_identity():
    baseline = wind.run(single(), speed=5, direction=270, **SINGLE)
    explicit = wind.run(single(), speed=5, direction=270, **SINGLE,
                        parameterizations=wind.Parameterizations(edge_diffusion=0))
    np.testing.assert_array_equal(explicit.velocity, baseline.velocity)
    np.testing.assert_array_equal(explicit.cell_flags, baseline.cell_flags)


def test_recorded_and_flags_unchanged():
    baseline = wind.run(single(), speed=5, direction=270, **SINGLE)
    spread = wind.run(single(), speed=5, direction=270, **SINGLE,
                      parameterizations=wind.Parameterizations(edge_diffusion=.072, edge_diffusion_floor=.5,
                                                               edge_diffusion_keep_far_wake=True))
    model = spread.metadata["model"]
    assert model["edge_diffusion_keep_far_wake"] is model["parameterizations"]["edge_diffusion_keep_far_wake"] is True
    assert model["edge_diffusion"] == model["parameterizations"]["edge_diffusion"] == pytest.approx(.072)
    assert model["edge_diffusion_floor"] == model["parameterizations"]["edge_diffusion_floor"] == pytest.approx(.5)
    np.testing.assert_array_equal(spread.cell_flags, baseline.cell_flags)
    assert not np.array_equal(spread.velocity, baseline.velocity)


def test_outside_policy():
    preview = wind.preview_grid(tower_city(), speed=5, direction=270, bounds=(0, 0, 0, 160, 160, 64),
                                solver=pedestrian_solver(),
                                parameterizations=wind.Parameterizations(edge_diffusion=.072))
    assert "unqualified_model_settings" in preview.eligibility["exclusions"]


def _initial(parameterizations, cells, resolution=1.0):
    """Cell-centred velocity of the composed initial field (before projection) at native cells."""
    model = wind.prepare(single(), speed=5, direction=270, resolution=resolution, bounds=(0, 0, 0, 200, 200, 60),
                         solver=wind.Solver(stop="multiplier_change", max_iterations=1),
                         parameterizations=parameterizations)
    condition = _qes.WindCondition()
    condition.speed, condition.direction, condition.reference_height = 5, 270, 10
    options = _qes.SolverOptions()
    options.max_iterations = 1
    try:
        experiment = model._runner._solve_experiment(condition, options, cells=cells)["experiment"]
    finally:
        model.close()
    stages = list(experiment["stages"])
    stage = "edge_diffusion" if parameterizations.edge_diffusion else "solid_mask"
    return np.asarray(experiment["stage_velocity"])[stages.index(stage)]


def test_beside_a_wall_parallel_to_the_wind_is_monotone():
    # Beside the long side wall (y = 115) the sidewall zone is slow and the free stream fast. A
    # shear layer cannot be wider than its distance from the wall, and nothing diffuses through
    # the wall, so the spread profile rises monotonically from the wall: no ridge next to the zone.
    cells = [(100, j, 1) for j in range(115, 130)]
    control = _initial(wind.Parameterizations(), cells)[:, 0]
    spread = _initial(wind.Parameterizations(edge_diffusion=.072), cells)[:, 0]
    assert np.all(np.diff(spread) >= -1e-4), spread
    assert spread.max() <= control.max() + 1e-4
    assert abs(spread[0] - control[0]) < .1 * abs(control[0])  # the wall-adjacent row keeps its zone


def test_upwind_cavity_is_kept():
    # One cell in front of the windward face the youngest shear layer is half a cell old, so
    # sigma is far below the 0.3-cell threshold and the upwind cavity is unchanged there.
    cells = [(89, j, 1) for j in (95, 100, 105)] + [(89, j, 5) for j in (95, 100, 105)]
    np.testing.assert_array_equal(_initial(wind.Parameterizations(edge_diffusion=.072), cells),
                                  _initial(wind.Parameterizations(), cells))


def _edge_gradient(rate, resolution):
    result = wind.run(single(), speed=5, direction=270, resolution=resolution, bounds=(0, 0, 0, 300, 200, 60),
                      solver=wind.Solver(stop="velocity"),
                      parameterizations=wind.Parameterizations(edge_diffusion=rate))
    assert result.diagnostics.converged
    plane = result.sample(2.0, "linear")
    speed = np.where(plane.valid, plane.speed / 5.0, np.nan)
    x, y = np.asarray(plane.x) + result.origin[0], np.asarray(plane.y) + result.origin[1]
    column = speed[(y > 100) & (y < 140), np.abs(x - (LEE + 41)).argmin()]
    return np.nanmax(np.abs(np.diff(column))) / resolution


def test_far_wake_edge_gradient_converges():
    control = [_edge_gradient(0., r) for r in (2., 1.)]
    spread = [_edge_gradient(.072, r) for r in (2., 1.)]
    print(f"far-wake edge gradient 2 m / 1 m: control {control}, edge_diffusion 0.072 {spread}")
    assert control[1] >= 1.5 * control[0]   # the zone edge sharpens with the grid
    assert spread[1] <= 1.25 * spread[0]    # the spread edge has a physical width
    assert spread[1] < .5 * control[1]


def _centreline(parameterizations, resolution):
    result = wind.run(single(), speed=5, direction=270, resolution=resolution, bounds=(0, 0, 0, 300, 200, 60),
                      solver=wind.Solver(stop="velocity"), parameterizations=parameterizations)
    plane = result.sample(2.0, "linear")
    x, y = np.asarray(plane.x) + result.origin[0], np.asarray(plane.y) + result.origin[1]
    row = np.where(plane.valid, plane.speed / 5.0, np.nan)[np.abs(y - 100).argmin()]
    return x, row


@pytest.mark.parametrize("keep, limit", [(False, None), (True, .005)])
def test_far_wake_centreline(keep, limit):
    # The code-2 far wake narrows towards its end at three cavity lengths (39.7 m here). Spreading it
    # across the wind raises the centreline there; keeping it leaves the empirical decay.
    window = lambda x: (x >= LEE + 1.2 * 39.7) & (x <= LEE + 2.4 * 39.7)
    x, control = _centreline(wind.Parameterizations(), 2.)
    _, spread = _centreline(wind.Parameterizations(edge_diffusion=.072, edge_diffusion_keep_far_wake=keep), 2.)
    change = np.nanmax(np.abs(spread - control)[window(x)])
    print(f"keep_far_wake={keep}: largest centreline change {change:.4f}")
    if limit is None:
        assert change > .02
    else:
        assert change <= limit
