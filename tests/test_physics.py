"""Physical assertions independent of the executable regression arrays."""

import numpy as np
import pytest
from dtcc_qes import wind

from fixtures.cities import city_case
from fixtures.cases import FLAT, ONE_BUILDING

pytestmark = pytest.mark.usefixtures("dtcc_logger")


@pytest.mark.parametrize("direction, unit", [(0, (0, -1, 0)), (90, (-1, 0, 0)),
                                             (180, (0, 1, 0)), (270, (1, 0, 0))])
@pytest.mark.parametrize("roughness", [0.1, 0.5])
def test_flat_neutral_profile_and_meteorological_cardinal_directions(direction, unit, roughness):
    city, _, grid, _ = city_case(FLAT)
    condition = dict(profile=wind.LogProfile(5, direction, roughness_length=roughness))
    result = wind.run(city, **condition, **grid)
    expected_speed = 5 * np.log((result.z.astype(float) + roughness) / roughness)
    expected_speed /= np.log((10 + roughness) / roughness)
    expected = np.broadcast_to(expected_speed[:, None, None, None] * np.asarray(unit), result.velocity.shape)
    np.testing.assert_allclose(result.velocity, expected, rtol=2e-6, atol=2e-6)
    assert np.isfinite(result.velocity).all()
    assert not result.solid_mask.any()
    assert np.all(result.x > 0) and np.all(result.y > 0) and np.all(result.z > 0)


def test_building_occupancy_and_zero_solid_velocity():
    city, condition, grid, _ = city_case(ONE_BUILDING)
    # This diagnostic threshold was qualified at the historical explicit
    # tolerance; default selection has its own pedestrian-error study.
    # The velocity rule bounds velocity, not divergence; the threshold was set with SOR.
    result = wind.run(city, **condition, **grid,solver=wind.Solver(method="sor",tolerance=1e-5,max_iterations=500))
    z, y, x = np.meshgrid(result.z, result.y, result.x, indexing="ij")
    expected = (x >= 30) & (x < 40) & (y >= 25) & (y < 35) & (z < 8)
    np.testing.assert_array_equal(result.solid_mask, expected)
    assert np.count_nonzero(expected) == 100
    np.testing.assert_array_equal(result.velocity[expected], 0)
    assert np.isfinite(result.velocity).all()
    assert result.diagnostics.max_divergence < 1e-5
    assert result.diagnostics.rms_divergence < 1e-6
    assert result.diagnostics.top_band_max_divergence > 1e-3
    assert result.diagnostics.divergence_cell_count > 1000
    assert result.metadata["divergence_diagnostic"]["highest_physical_layer"] == "unassessed"


def test_concave_footprint_solves_on_code_2():
    city, _, grid, _ = city_case(ONE_BUILDING)
    city.buildings[0].lod0.vertices = np.array([
        [30, 25, 0], [30, 35, 0], [35, 35, 0], [35, 30, 0], [40, 30, 0], [40, 25, 0],
    ], dtype=float)
    result = wind.run(city, speed=5, direction=270, **grid)
    assert result.diagnostics.converged and np.isfinite(result.velocity).all()
    assert result.solid_mask.any()
