"""Post-processing preserves fluid constants and samples manufactured planes."""
import numpy as np
import pytest

pytest.importorskip('scipy')
from tools.experiment_tools.planes import sample, smooth


def test_masked_smoothing_preserves_constant_without_solid_contamination():
    valid = np.ones((5, 5), dtype=bool)
    valid[2, 2] = False
    field = np.full((5, 5), 3.)
    field[2, 2] = 9999.
    result = smooth(field, valid, 1.)
    np.testing.assert_allclose(result[valid], 3.)
    assert np.isnan(result[2, 2])


def test_bilinear_plane_sampling_reproduces_linear_field():
    x = np.arange(4., dtype=float)
    y = np.arange(4., dtype=float)
    field = x[None, :] + 2 * y[:, None]
    points = np.array([[.5, .5], [2., 1.], [1.25, 2.5]])
    np.testing.assert_allclose(sample(field, x, y, points), points[:, 0] + 2 * points[:, 1])
