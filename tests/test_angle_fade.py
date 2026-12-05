"""``Parameterizations.angle_fade``: the sidewall and upwind-cavity zones fade with angle instead of switching at 10 degrees."""
import numpy as np
import pytest
from dtcc_qes import wind
from fixtures.specs import reference_parameterizations
from fixtures.wake import single

pytestmark = pytest.mark.usefixtures("dtcc_logger")
BOUNDS = (0, 0, 0, 200, 200, 60)


def solve(direction, fade, solver=wind.Solver(max_iterations=400), **changes):
    # The reference model, so the fade is tested alone.
    return wind.run(single(), speed=5.0, direction=float(direction), resolution=2.0, bounds=BOUNDS, solver=solver,
                    parameterizations=reference_parameterizations(angle_fade=fade, **changes))


def plane(result):
    sample = result.sample(2.0, "linear")
    return np.where(sample.valid, np.linalg.norm(sample.velocity, axis=-1) / result.reference_speed, np.nan)


@pytest.mark.parametrize("value", [-0.1, 10.5, float("nan"), "2.5", True])
def test_invalid_half_widths_are_rejected(value):
    with pytest.raises(ValueError, match="angle_fade"):
        wind.Parameterizations(angle_fade=value)


@pytest.mark.parametrize("direction,changed", [(270, False), (264, False), (279, True), (281, True), (284, False)])
def test_the_weight_acts_only_inside_the_ramp_and_keeps_the_cell_flags(direction, changed):
    # the switch is at 10 degrees from alignment; a 2.5 degree half-width fades from 7.5 to 12.5 degrees
    # (270 is a wall aligned with the wind). Later zones and the turbulence model read the flags, so the
    # fade must not move them.
    switch, fade = solve(direction, 0.0), solve(direction, 2.5)
    difference = np.nanmax(np.abs(switch.velocity - fade.velocity))
    assert (difference > 0.05) if changed else (difference == 0)
    np.testing.assert_array_equal(switch.cell_flags, fade.cell_flags)


def test_the_direction_step_at_the_switch_is_removed():
    # the gate of experiments/validation/docs/ACCURACY_RESULTS.md, section 1: wake code 3 and the sweep's solver settings
    sweep = wind.Solver(tolerance=1e-6, max_iterations=3000, stop="multiplier_change")
    steps = {}
    for fade in (0.0, 2.5):
        planes = np.array([plane(solve(direction, fade, sweep, wake=3)) for direction in (278, 279, 280, 281, 282)])
        steps[fade] = np.sqrt(np.nanmean(np.diff(planes, axis=0) ** 2, axis=(1, 2)))
    assert steps[0.0].max() > 0.025  # the switch, between 279 and 280 degrees
    assert steps[2.5].max() < 0.016


def test_it_works_with_the_spreading_wake_and_is_recorded():
    result = solve(279, 2.5, wake=3)
    model = result.metadata["model"]
    assert model["angle_fade"] == 2.5 and model["parameterizations"]["angle_fade"] == 2.5
    assert np.nanmax(np.abs(result.velocity - solve(279, 0.0, wake=3).velocity)) > 0.05
