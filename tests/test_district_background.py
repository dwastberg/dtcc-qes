"""``Parameterizations.district_background``: the slower background inside dense districts."""
import numpy as np
import pytest
from dtcc_qes import wind
from fixtures.footprints import boxes as city
from fixtures.specs import reference_parameterizations

pytestmark = pytest.mark.usefixtures("dtcc_logger")
ON, OFF = reference_parameterizations(district_background=True), reference_parameterizations()


def array(pitch, size=10.0, height=10.0, extent=200.0, origin=100.0):
    n = int(extent // pitch)
    return city([(origin + i * pitch, origin + j * pitch, origin + i * pitch + size, origin + j * pitch + size, height)
                 for i in range(n) for j in range(n)])


def solve(model, parameterizations, extent=400.0, **options):
    options.setdefault("solver", wind.Solver(max_iterations=50))
    return wind.run(model, speed=5.0, direction=270.0, resolution=2.0, bounds=(0, 0, 0, extent, extent, 60),
                    parameterizations=parameterizations, **options)


def test_only_a_bool_is_accepted():
    # Package resolution and old records: test_parameterizations.py.
    with pytest.raises(ValueError, match="district_background"):
        wind.Parameterizations(district_background=1)


def test_sparse_layouts_are_unchanged():
    # lambda_f = 10 * 10 / 40^2 = 0.06 for blocks on a 40 m pitch: below the band, so w = 0 everywhere
    for model in (city([(190, 190, 210, 210, 20)]), array(40.0)):
        np.testing.assert_array_equal(solve(model, ON).velocity, solve(model, OFF).velocity)


def test_a_dense_district_is_slower_below_the_blending_height_only():
    # lambda_f = 10 * 10 / 14^2 = 0.51 inside the array; a 360 m array fills most of a 200 m neighbourhood
    # at its centre (lambda_f about 0.4 there, w = 1). A smaller array is diluted by the open ground around it.
    model = array(14.0, extent=360.0)
    off = solve(model, OFF, extent=560.0, solver=wind.Solver(max_iterations=1))
    on = solve(model, ON, extent=560.0, solver=wind.Solver(max_iterations=1))
    centre = (np.abs(np.asarray(off.y) + off.origin[1] - 280).argmin(), np.abs(np.asarray(off.x) + off.origin[0] - 280).argmin())
    z = np.asarray(off.z)
    low, high = np.abs(z - 3.0).argmin(), np.abs(z - 40.0).argmin()  # z_b = 1.8 * 10 = 18 m
    speed_off = np.linalg.norm(off.velocity[low, ..., :2], axis=-1)
    speed_on = np.linalg.norm(on.velocity[low, ..., :2], axis=-1)
    # Open (not solid) cells near the centre that move in the reference run.
    open_low = (np.asarray(off.cell_flags)[low] != 0) & (speed_off > 0)
    near = (np.abs(np.arange(off.velocity.shape[1])[:, None] - centre[0]) < 20) & \
        (np.abs(np.arange(off.velocity.shape[2])[None, :] - centre[1]) < 20)
    ratio = np.median(speed_on[open_low & near] / speed_off[open_low & near])
    assert ratio < 0.85
    far = (slice(None), slice(0, 10))  # the inflow edge, far from the district
    np.testing.assert_allclose(on.velocity[high][far], off.velocity[high][far], rtol=0, atol=0.05)
    model_record = on.metadata["model"]
    assert model_record["district_background"] is model_record["parameterizations"]["district_background"] is True


def test_courtyard_district_is_translation_invariant():
    from shapely.geometry import Polygon, box as sbox
    from fixtures.footprints import building as make_building, city as make_city

    def build_district(shift_x):
        buildings = []
        idx = 0
        # 11x11 dense grid (264 m extent) of 20x20 courtyard blocks (asymmetric 8x8 hole -> area 336 m^2,
        # H=12 m) interspersed with taller 12x12 solid blocks (area 144 m^2, H=30 m), shifted along +x
        # inside a fixed domain so local coordinates genuinely translate.
        for j in range(11):
            for i in range(11):
                x0, y0 = shift_x + 40.0 + i * 24.0, 40.0 + j * 24.0
                if (i + j) % 2 == 0:
                    poly = Polygon(
                        [(x0, y0), (x0 + 20, y0), (x0 + 20, y0 + 20), (x0, y0 + 20)],
                        [[(x0 + 6, y0 + 10), (x0 + 14, y0 + 10), (x0 + 14, y0 + 18), (x0 + 6, y0 + 18)]],
                    )
                    buildings.append(make_building(f"c{idx}", poly, 12.0))
                else:
                    buildings.append(make_building(f"s{idx}", sbox(x0 + 4, y0 + 4, x0 + 16, y0 + 16), 30.0))
                idx += 1
        return make_city(*buildings)

    bounds = (0, 0, 0, 560, 360, 80)
    footprints = wind.Footprints(min_detail=0.01)
    a = wind.run(build_district(0.0), speed=5.0, direction=270.0, resolution=4.0,
                 bounds=bounds, footprints=footprints, solver=wind.Solver(method="sor", max_iterations=1), parameterizations=ON)
    off = wind.run(build_district(0.0), speed=5.0, direction=270.0, resolution=4.0,
                   bounds=bounds, footprints=footprints, solver=wind.Solver(method="sor", max_iterations=1), parameterizations=OFF)
    b = wind.run(build_district(200.0), speed=5.0, direction=270.0, resolution=4.0,
                 bounds=bounds, footprints=footprints, solver=wind.Solver(method="sor", max_iterations=1), parameterizations=ON)
    # 200 m shift at 4 m resolution = 50 cells in x; compare the central district street layer.
    patch_a = a.velocity[0, 30:60, 30:60]
    patch_off = off.velocity[0, 30:60, 30:60]
    patch_b = b.velocity[0, 30:60, 80:110]
    assert float(np.max(np.abs(patch_a - patch_off))) > 0.5
    np.testing.assert_allclose(patch_a, patch_b, rtol=0, atol=1e-5)

