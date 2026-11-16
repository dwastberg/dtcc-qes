"""Gaussian mean-speed limits and a Monte Carlo comparison."""
import numpy as np
import pytest

pytest.importorskip('scipy')
from tools.experiment_tools import speed as data


def test_mean_speed_limits():
    assert np.isclose(data.mean_speed(3.0, 0.0), 3.0)
    sigma = np.sqrt(2 * 1.5 / 3)
    assert np.isclose(data.mean_speed(0.0, 1.5), 2 * sigma * np.sqrt(2 / np.pi))
    rng = np.random.default_rng(1)
    for m, k in ((1.0, 0.3), (0.2, 1.0), (2.0, 0.1)):
        sample = rng.normal(0, np.sqrt(2 * k / 3), (400000, 3)) + [m, 0, 0]
        assert abs(data.mean_speed(m, k) - np.linalg.norm(sample, axis=1).mean()) < 5e-3
        assert data.mean_speed(m, k) <= np.sqrt(m * m + 2 * k) + 1e-12
