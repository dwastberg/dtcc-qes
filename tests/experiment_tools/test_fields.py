"""Physical diagnostics detect local errors hidden by zero net boundary flux."""
import numpy as np

from tools.experiment_tools.fields import mass_diagnostics, probe_difference


def test_zero_net_flux_does_not_hide_internal_divergence_or_wall_leakage():
    faces = [np.zeros((2, 2, 3)), np.zeros((2, 3, 2)), np.zeros((3, 2, 2))]
    fluid = np.ones((2, 2, 2), dtype=bool)
    assert mass_diagnostics(faces, fluid, 1., 1., np.array([0., 1., 3.]), 1.)['passed']
    faces[0][:, :, 1] = 1.
    result = mass_diagnostics(faces, fluid, 1., 1., np.array([0., 1., 3.]), 1.)
    assert result['boundary_net_flux'] == 0
    assert result['maximum'] > 0 and not result['passed']
    fluid[0, 0, 0] = False
    assert mass_diagnostics(faces, fluid, 1., 1., np.array([0., 1., 3.]), 1.)['solid_normal_max'] == 1


def test_probe_comparison_exposes_lost_coverage():
    parent = np.array([[1., 0., 0.], [2., 0., 0.]])
    candidate = parent.copy()
    candidate[1] = np.nan
    result = probe_difference(parent, candidate, 1.)
    assert result['common_probes'] == 1 and result['maximum'] == 0
    assert not result['masks_identical']
