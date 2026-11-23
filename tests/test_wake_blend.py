"""Public contract and solved-field refinement for the code-2 shear-layer option."""
import numpy as np
import pytest
from dtcc_qes import _qes, wind
from fixtures.geometry import tower_city
from fixtures.specs import pedestrian_solver
from fixtures.wake import SINGLE, single


def test_round_trip_and_default():
    assert wind.Parameterizations().wake_blend == _qes.ModelSettings().wake_blend == 0.
    spec = wind.Parameterizations(wake_blend=.072)
    assert wind.Parameterizations.from_dict(spec.to_dict()) == spec
    old = spec.to_dict()
    del old["wake_blend"]
    assert wind.Parameterizations.from_dict(old).wake_blend == 0.


@pytest.mark.parametrize("value", [-.01, .51, float("nan"), float("inf"), "x", True])
def test_invalid_width(value):
    with pytest.raises(ValueError, match="wake_blend"):
        wind.Parameterizations(wake_blend=value)


@pytest.mark.parametrize("code", [1, 3])
def test_requires_code_two(code):
    with pytest.raises(ValueError, match="wake_blend requires wake=2"):
        wind.Parameterizations(wake=code, wake_blend=.072)
    model = _qes.ModelSettings()
    model.wake_flag = code
    model.wake_blend = .072
    with pytest.raises(ValueError, match="wake_blend"):
        _qes.WindRunner().prepare(_qes.GridConfig(), model, vertices=np.empty((0, 2)),
                                  offsets=np.zeros(1, np.int64), heights=np.empty(0),
                                  base_heights=np.empty(0), ids=np.empty(0, np.int64))


def test_default_identity():
    baseline = wind.run(single(), speed=5, direction=270, **SINGLE)
    explicit = wind.run(single(), speed=5, direction=270, **SINGLE,
                        parameterizations=wind.Parameterizations(wake_blend=0))
    np.testing.assert_array_equal(explicit.velocity, baseline.velocity)
    np.testing.assert_array_equal(explicit.cell_flags, baseline.cell_flags)


def test_outside_policy():
    preview = wind.preview_grid(tower_city(), speed=5, direction=270, bounds=(0, 0, 0, 160, 160, 64),
                                solver=pedestrian_solver(), parameterizations=wind.Parameterizations(wake_blend=.072))
    assert "unqualified_model_settings" in preview.eligibility["exclusions"]


def test_final_field_lateral_gradient_converges():
    grid = wind.VerticalGrid.from_faces([*range(25), *range(26, 61, 2)])
    peaks = {}
    for spacing in (1., .5):
        planes = []
        for blend in (0., .072):
            result = wind.run(single(), speed=5, direction=270, resolution=spacing, bounds=SINGLE["bounds"],
                              solver=wind.Solver(stop="velocity"), vertical_grid=grid,
                              parameterizations=wind.Parameterizations(wake_blend=blend))
            assert result.diagnostics.converged
            model = result.metadata["model"]
            assert model["wake_blend"] == model["parameterizations"]["wake_blend"] == pytest.approx(blend)
            plane = result.sample(1.5, "nearest")
            assert plane.sampled_height == 1.5
            x = plane.x + result.origin[0]
            planes.append(np.where(plane.valid, plane.speed, np.nan))
        valid = np.isfinite(planes[0]) & np.isfinite(planes[1])
        for blend, speed in zip((0., .072), planes):
            gradient = abs(np.diff(np.where(valid, speed, np.nan), axis=0)) / spacing
            peaks[blend, spacing] = np.nanmax(gradient[:, (x >= 150) & (x <= 170)])
            print(f"wake_blend={blend:g} dx={spacing:g}: far {peaks[blend, spacing]:.6f}, "
                  f"wide {np.nanmax(gradient[:, (x >= 120) & (x <= 170)]):.6f}")
    assert peaks[0., .5] >= 1.6 * peaks[0., 1.]
    assert peaks[.072, .5] <= 1.25 * peaks[.072, 1.]
    assert peaks[.072, .5] < peaks[0., .5]
