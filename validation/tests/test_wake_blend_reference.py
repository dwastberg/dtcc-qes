"""Executable reference cases for WAKE_EDGE_BLEND_PLAN.md (run command in the plan)."""

from dataclasses import replace
from math import ceil, erf, erfc, sqrt

import numpy as np
import pytest
from scipy.ndimage import median_filter


def gaussian_row(row, sigma_in_strips, eligible=None):
    """Cell-integrated Gaussian at strip centres, with zero extension at barriers."""
    if sigma_in_strips == 0:
        return row.copy() if eligible is None else np.where(eligible, row, 0)
    radius = ceil(6 * sigma_in_strips)
    offsets = np.arange(-radius, radius + 1)
    scale = sqrt(2) * sigma_in_strips
    weights = np.array(
        [0.5 * (erf((j + 0.5) / scale) - erf((j - 0.5) / scale)) for j in offsets]
    )
    weights /= weights.sum()
    if eligible is None:
        eligible = np.ones(len(row), dtype=bool)
    result = np.zeros(len(row))
    edges = np.flatnonzero(np.diff(np.r_[False, eligible, False]))
    for begin, end in edges.reshape(-1, 2):
        extended = np.pad(row[begin:end], radius)
        result[begin:end] = np.convolve(extended, weights, mode="valid")
    return result


@pytest.mark.parametrize("ratio", [0.125, 0.25, 0.5, 0.99, 1.0, 1.01, 2.0, 4.0, 8.0])
def test_gaussian_strip_profile(ratio):
    row = np.zeros(256)
    row[118:138] = 1
    actual = gaussian_row(row, ratio).astype(np.float32)
    expected = np.array(
        [
            0.5
            * (
                erf((i - 117.5) / (sqrt(2) * ratio))
                - erf((i - 137.5) / (sqrt(2) * ratio))
            )
            for i in range(len(row))
        ]
    )
    assert np.max(abs(actual - expected)) < 1e-6
    assert abs(actual.sum(dtype=float) - 20) < 1e-5


def test_original_blur_fixture_and_continuous_width():
    row = np.zeros(100)
    row[40:60] = 1.0
    actual = gaussian_row(row, 8)
    expected = [
        0.5 * (erfc((39.5 - i) / (sqrt(2) * 8)) - erfc((59.5 - i) / (sqrt(2) * 8)))
        for i in range(100)
    ]
    np.testing.assert_allclose(actual, expected, atol=1e-6, rtol=0)
    assert abs(actual.sum() - 20) < 1e-5
    np.testing.assert_array_equal(gaussian_row(row, 0), row)
    for ratio in (0.5, 1, 2):
        assert (
            np.max(
                abs(gaussian_row(row, ratio - 1e-5) - gaussian_row(row, ratio + 1e-5))
            )
            < 2e-5
        )


def test_face_update_equals_weighted_velocity():
    # Fields can represent contributions from multiple strips with different raw values.
    weights = np.array([0.2, 0.3, 0.5])
    cavity = np.array([1.0, 0.5, 0.0])
    far = np.array([0.0, 0.5, 0.75])
    raw_cavity = np.array([-0.8, -0.1, 0.0])
    raw_deficit = np.array([0.0, 0.8, 0.3])
    old, roof = 3.0, 5.0
    x = weights @ cavity
    c = weights @ (cavity * raw_cavity)
    d = weights @ (far * raw_deficit)
    explicit = weights @ (
        cavity * roof * raw_cavity
        + far * old * (1 - raw_deficit)
        + (1 - cavity - far) * old
    )
    assert roof * c + old * (1 - x - d) == pytest.approx(explicit)
    assert 1 - 0.5 - 0.5 * 0.8 == pytest.approx(0.1)


def test_far_end_recovers_vertical_background():
    ratio = np.linspace(2.5, 3.5, 101)
    t = ratio - 2.5
    occupancy = 1 - t * t * (3 - 2 * t)
    old_w = -2.0
    w = (1 - occupancy) * old_w
    assert w[0] == 0 and w[-1] == old_w
    assert np.max(abs(np.diff(w))) < 0.03


def test_barrier_separates_donors_and_receivers():
    row = np.zeros(80)
    row[20:40] = 1
    blocked = np.ones(80, dtype=bool)
    blocked[40:42] = False
    assert gaussian_row(row, 4)[43] > 0.1
    assert np.all(gaussian_row(row, 4, blocked)[40:] == 0)
    # Past the trailing face of a passable low block the receiving segment reopens.
    assert gaussian_row(row, 4, np.ones(80, dtype=bool))[43] > 0.1


def test_frozen_masks_detect_relabelling_and_displacement():
    base = np.zeros((16, 24))
    base[:, 12:] = 2.0
    wake = np.zeros_like(base, dtype=bool)
    wake[:, 11] = True
    pairs = wake[:, :-1] | wake[:, 1:]

    def counts(speed):
        edges = abs(np.diff(speed, axis=1)) > 1
        return (edges & pairs).sum(), edges.sum()

    assert counts(base) == (16, 16)
    shifted = np.zeros_like(base)
    shifted[:, 14:] = 2.0
    assert counts(shifted) == (0, 16)
    ridge = np.zeros_like(base)
    ridge[6:8, 4:20] = 1
    interior = np.s_[2:-2, 2:-2]
    residual = ridge - median_filter(ridge, size=5)
    assert (residual[interior] > 0.5).mean() == 32 / 240


def test_validation_matrix_uses_distinct_model_keys():
    # Exercise the real RunSpec, canonicalization and fast/full matrix with a shipped option.
    import run_full_validation as full
    from dtcc_qes import wind

    field, value = "angle_fade", 2.5
    if hasattr(wind.Parameterizations(), "wake_blend"):
        field, value = "wake_blend", 0.072
    for fast, count in ((True, 22), (False, 92)):
        resolutions = full.FAST_RESOLUTIONS if fast else full.RESOLUTIONS
        baseline = [spec for h in resolutions for spec in full.specs(h, fast)]
        candidate = [
            replace(spec, parameterizations={field: value}) for spec in baseline
        ]
        old_keys = {spec.key for spec in baseline}
        new_keys = {spec.key for spec in candidate}
        assert len(old_keys) == len(new_keys) == count
        assert old_keys.isdisjoint(new_keys)
        assert all(
            getattr(spec.parameterization_spec(), field) == value for spec in candidate
        )
        assert all(
            replace(spec, parameterizations={field: 0}).key == spec.key
            for spec in baseline
        )


def test_current_code_two_far_wake_fixture():
    from dtcc_qes import wind
    from aij import cityutil
    from aij.runspec import REFERENCE_PARAMETERIZATIONS
    from shapely.geometry import box

    city = cityutil.new_city()
    city.add_building(cityutil.make_building("b", box(90, 85, 110, 115), 20.0))
    city = cityutil.qes_city(city)

    # The bare code-2 wake of the reference model: the default package's edge diffusion smooths this step.
    settings = wind.Parameterizations(**{**REFERENCE_PARAMETERIZATIONS, "wake": 2})
    if hasattr(settings, "wake_blend"):
        assert settings.wake_blend == 0
    grid = wind.VerticalGrid.from_faces([*range(25), *range(26, 61, 2)])
    maxima = []
    for h in (1.0, 0.5):
        result = wind.run(
            city,
            speed=5,
            direction=270,
            resolution=h,
            bounds=(0, 0, 0, 200, 200, 60),
            solver=wind.Solver(stop="velocity"),
            vertical_grid=grid,
            parameterizations=settings,
        )
        assert result.diagnostics.converged
        plane = result.sample(1.5, "nearest")
        assert plane.sampled_height == 1.5
        x = plane.x + result.origin[0]
        speed = np.where(plane.valid, plane.speed, np.nan)
        maxima.append(
            np.nanmax(abs(np.diff(speed[:, (x >= 150) & (x <= 170)], axis=0))) / h
        )
    assert maxima[1] / maxima[0] >= 1.6


def test_aij_solved_and_cached_parameterizations(tmp_path):
    from aij import campaigns, runner
    from dtcc_qes import wind

    field, candidate = "angle_fade", 2.5
    if hasattr(wind.Parameterizations(), "wake_blend"):
        field, candidate = "wake_blend", 0.072
    base = campaigns.ab_baseline(4.0)[0]
    specs = [base, replace(base, parameterizations={field: candidate})]
    assert specs[0].key != specs[1].key

    def verify(record, spec):
        assert record["key"] == spec.key
        assert record["spec"] == spec.to_dict()
        assert record["fingerprint"] == runner.fingerprint()
        model = record["provenance"]["model"]
        assert model["wake_flag"] == 2
        expected = getattr(spec.parameterization_spec(), field)
        assert model[field] == pytest.approx(expected, rel=0, abs=1e-7)
        assert model["parameterizations"][field] == pytest.approx(
            expected, rel=0, abs=1e-7
        )

    for spec in specs:
        row, arrays = runner.run(spec)
        verify(row, spec)
        runner.write(row, arrays, tmp_path)
        verify(runner.load(tmp_path, spec.key), spec)
    wrong = runner.load(tmp_path, base.key)
    wrong["key"] = specs[1].key
    wrong["spec"] = specs[1].to_dict()
    with pytest.raises(AssertionError):
        verify(wrong, specs[1])
