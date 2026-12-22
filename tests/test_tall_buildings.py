"""``Parameterizations.tall_buildings``: the tall-building zone, with root-sum-of-squares shelter on wake code 3
(docs/tall-buildings.md)."""
import numpy as np
import pytest
from dtcc_qes import _qes, wind
from fixtures.footprints import boxes as city
from fixtures.specs import reference_parameterizations

pytestmark = pytest.mark.usefixtures("dtcc_logger")
OFF, ON = wind.Parameterizations(wake=3), wind.Parameterizations(wake=3, tall_buildings=1)
# wake code 2, without the rest of the default package, so the zone is tested alone
OFF2, ON2 = reference_parameterizations(), reference_parameterizations(tall_buildings=1)


def array(centre_height=10.0, rows=range(-2, 3)):
    """5 x 5 blocks of 10 m on a 20 m pitch around (100, 100); walls on the faces of a 2 m grid."""
    return city([(100 + 20 * i - 5, 100 + 20 * j - 5, 100 + 20 * i + 5, 100 + 20 * j + 5,
                  centre_height if i == j == 0 else 10.0) for i in rows for j in range(-2, 3)])


def solve(model, parameterizations, direction=270.0, **options):
    # odd bounds put the cell faces on the walls, which keeps the layout mirror-symmetric
    options.setdefault("solver", wind.Solver(max_iterations=400))
    return wind.run(model, speed=5.0, direction=direction, resolution=2.0, bounds=(-1, -1, 0, 201, 201, None),
                    parameterizations=parameterizations, **options)


def scalar(result, height=2.0):
    sample = result.sample(height, "nearest")
    return np.where(sample.valid, sample.scalar_speed, np.nan)


def test_spreading_wake_round_trip_and_invalid_codes():
    # Resolution with the default package and old records: test_parameterizations.py.
    assert wind.Parameterizations.from_dict(ON.to_dict()) == ON
    for changes in (dict(tall_buildings=1, wake=1), dict(tall_buildings=2, wake=3), dict(tall_buildings=True, wake=3)):
        with pytest.raises(ValueError, match="tall_buildings"):
            wind.Parameterizations(**changes)


def test_an_isolated_building_is_unchanged():
    tower = city([(90, 90, 110, 110, 60)])
    off, on = solve(tower, OFF), solve(tower, ON)
    np.testing.assert_array_equal(off.velocity, on.velocity)
    np.testing.assert_array_equal(off.wake.tke, on.wake.tke)


def test_an_equal_height_array_gets_the_shelter_rule_but_no_zone():
    off, on = solve(array(), OFF), solve(array(), ON)
    assert np.nanmax(np.abs(off.wake.deficit - on.wake.deficit)) > 0.05  # overlapping wakes add up
    np.testing.assert_array_equal(off.wake.tke, on.wake.tke)  # no zone: no added turbulence
    assert float(on.wake.deficit.max()) <= 1.0
    assert (on.wake.deficit >= off.wake.deficit - 1e-6).all()


def test_the_deficit_does_not_fall_with_added_upwind_rows():
    behind = np.array([[151.0, 101.0, 2.0], [161.0, 101.0, 2.0], [181.0, 101.0, 2.0]])
    values = [solve(array(rows=range(2 - n, 3)), ON).sample_points(behind, "nearest", frame="global").wake_deficit
              for n in (0, 2, 4)]
    assert (values[1] >= values[0] - 1e-6).all() and (values[2] >= values[1] - 1e-6).all()
    assert values[2][0] > values[0][0] + 0.02


def test_a_tower_among_low_blocks_speeds_up_the_ground_around_it():
    off, on = solve(array(60.0), OFF, 225.0), solve(array(60.0), ON, 225.0)
    sample = off.sample(2.0, "nearest")
    x, y = np.meshgrid(sample.x + off.origin[0], sample.y + off.origin[1])
    distance = np.maximum(np.maximum(np.abs(x - 100) - 5, np.abs(y - 100) - 5), 0)  # to the tower's footprint
    near, far = (distance > 0) & (distance < 15), distance > 60
    change = scalar(on) - scalar(off)  # m/s, at an inflow of 5 m/s at 10 m
    assert np.nanmean(change[near]) > 0.2 and np.nanmax(change[near]) > 1.0
    assert np.nanmean(np.abs(change[far])) < 0.25
    assert np.nanmax(np.abs(on.wake.tke - off.wake.tke)) > 0.1  # the turbulent share of the zone


def test_the_zone_keeps_the_mirror_symmetry_and_the_mass_balance():
    off, on = solve(array(60.0), OFF), solve(array(60.0), ON)
    mirror = lambda result: np.nanmax(np.abs(scalar(result) - scalar(result)[::-1]))  # noqa: E731
    assert mirror(on) < 1.5 * mirror(off)  # the released layout carries about 2e-3 m/s at this iteration count
    assert on.diagnostics.max_divergence < 2 * off.diagnostics.max_divergence


def test_zone_scalar_speed_agrees_between_float32_and_float64():
    single = solve(array(60.0), ON)
    double = solve(array(60.0), ON, solver=wind.Solver(max_iterations=400, precision="float64"))
    assert np.nanmax(np.abs(scalar(single) - scalar(double))) < 0.05


def test_it_is_recorded():
    model = solve(array(60.0), ON).metadata["model"]
    assert model["tall_buildings_flag"] == 1 and model["parameterizations"]["tall_buildings"] == 1


# Wake code 2: the zone alone; the code-2 far wake is in the mean flow, so there is no shelter rule.

def test_code2_isolated_building_and_equal_height_array_are_unchanged():
    for model in (city([(90, 90, 110, 110, 60)]), array()):
        off, on = solve(model, OFF2), solve(model, ON2)
        np.testing.assert_array_equal(off.velocity, on.velocity)
        assert off.wake is None
        assert on.wake is not None and not on.wake.deficit.any() and not on.wake.tke.any()


def test_code2_tower_among_low_blocks_speeds_up_the_ground_around_it():
    off, on = solve(array(60.0), OFF2, 225.0), solve(array(60.0), ON2, 225.0)
    sample = on.sample(2.0, "nearest")
    x, y = np.meshgrid(sample.x + on.origin[0], sample.y + on.origin[1])
    distance = np.maximum(np.maximum(np.abs(x - 100) - 5, np.abs(y - 100) - 5), 0)
    near, far = (distance > 0) & (distance < 15), distance > 60
    # The control has no wake fields: its scalar speed carries the same inflow turbulence and no k_w.
    k_inflow = on.metadata["wake"]["inflow_tke"]["value"]
    off_sample = off.sample(2.0, "nearest")
    change = scalar(on) - np.where(off_sample.valid, np.sqrt(off_sample.speed ** 2 + 2 * k_inflow), np.nan)
    assert np.nanmean(change[near]) > 0.1 and np.nanmax(change[near]) > 1.0
    assert np.nanmean(np.abs(change[far])) < 0.05
    assert on.wake.deficit.max() == 0 and on.wake.tke.max() > 0.1
    model = on.metadata["model"]
    assert model["wake_flag"] == 2 and model["tall_buildings_flag"] == 1
    assert on.metadata["wake"]["model"] == "code2-tall-building-zone"


def test_code2_cavity_cells_are_left_alone():
    # Behind the tower (in its cavity) the zone fades out by angle; any cell flagged as a cavity keeps its
    # code-2 value in the initial field.
    model = wind.prepare(array(60.0), speed=5.0, direction=270.0, resolution=2.0, bounds=(-1, -1, 0, 201, 201, None),
                         solver=wind.Solver(max_iterations=1), parameterizations=ON2)
    reference = wind.prepare(array(60.0), speed=5.0, direction=270.0, resolution=2.0, bounds=(-1, -1, 0, 201, 201, None),
                             solver=wind.Solver(max_iterations=1), parameterizations=OFF2)
    try:
        condition = _qes.WindCondition()
        condition.speed, condition.direction, condition.reference_height = 5.0, 270.0, 10.0
        options = _qes.SolverOptions()
        options.max_iterations = 1
        flags = np.asarray(reference.run(speed=5.0, direction=270.0).cell_flags)
        cells = [(int(i), int(j), 0) for j, i in zip(*np.nonzero(flags[0] == 4))][:256]
        assert cells
        on_initial = np.asarray(model._runner._solve_experiment(condition, options, cells=cells)["experiment"]["stage_velocity"])
        off_initial = np.asarray(reference._runner._solve_experiment(condition, options, cells=cells)["experiment"]["stage_velocity"])
        # the last pre-projection stage of each: tall_buildings for the zone run, solid_mask for the reference
        np.testing.assert_array_equal(on_initial[-2], off_initial[-2])
    finally:
        model.close()
        reference.close()


@pytest.mark.parametrize("method", ["sor", "mgcg"])
@pytest.mark.parametrize("parameterizations", [ON, ON2], ids=["wake3", "wake2"])
def test_single_layer_extraction_matches_full_solve_with_tall_buildings(method, parameterizations):
    # A 60 m tower among 10 m blocks populates tallBuildingWeight up to 30 m (many layers above layer 0).
    # Single-layer extraction must stay in-bounds and match the full-volume slice identically.
    solver = wind.Solver(method=method, max_iterations=40)
    profile = wind.LogProfile(5.0, 225.0)
    with wind.prepare(array(60.0), profile=profile, resolution=2.0, bounds=(-1, -1, 0, 201, 201, None),
                      solver=solver, parameterizations=parameterizations) as model:
        full = model.run(profile)
        assert full.wake is not None
        for layer in (0, 2):
            plane, _, _ = model._run_plane_on_runner(model._runner, profile, extract_layer=layer)
            assert plane.velocity.shape == (1, *full.velocity.shape[1:])
            assert plane.cell_flags.shape == (1, *full.cell_flags.shape[1:])
            assert plane.wake is not None
            assert plane.wake.deficit.shape == (1, *full.wake.deficit.shape[1:])
            assert plane.wake.tke.shape == (1, *full.wake.tke.shape[1:])
            np.testing.assert_array_equal(plane.velocity[0], full.velocity[layer])
            np.testing.assert_array_equal(plane.cell_flags[0], full.cell_flags[layer])
            np.testing.assert_array_equal(plane.wake.deficit[0], full.wake.deficit[layer])
            np.testing.assert_array_equal(plane.wake.tke[0], full.wake.tke[layer])
            assert float(plane.wake.tke[0].max()) > 0.05


def test_courtyard_neighbours_are_translation_invariant():
    from shapely.geometry import Polygon, box as sbox
    from fixtures.footprints import building as make_building, city as make_city

    def build_scene(shift_x):
        # Asymmetric courtyard (24x24 outer, 12x12 hole offset so the jump edge is not diagonal)
        # shifted along +x inside a fixed domain; true area is 432 m^2 regardless of shift_x.
        # With H_courtyard=10 and H_midrise=30 (area 100), mean neighbour height is 13.76 m
        # (tower ratio 40/13.76 = 2.91 -> active zone).
        tower = make_building("tower", sbox(shift_x + 60, 60, shift_x + 70, 70), 40.0)
        courtyard = make_building(
            "courtyard",
            Polygon(
                [(shift_x + 28, 52), (shift_x + 52, 52), (shift_x + 52, 76), (shift_x + 28, 76)],
                [[(shift_x + 34, 60), (shift_x + 46, 60), (shift_x + 46, 72), (shift_x + 34, 72)]],
            ),
            10.0,
        )
        midrise = make_building("midrise", sbox(shift_x + 78, 60, shift_x + 88, 70), 30.0)
        return make_city(tower, courtyard, midrise)

    bounds = (0, 0, 0, 320, 140, 120)
    footprints = wind.Footprints(min_detail=0.01)
    a = wind.run(build_scene(0.0), speed=5.0, direction=225.0, resolution=2.0,
                 bounds=bounds, footprints=footprints, solver=wind.Solver(max_iterations=1), parameterizations=ON2)
    b = wind.run(build_scene(160.0), speed=5.0, direction=225.0, resolution=2.0,
                 bounds=bounds, footprints=footprints, solver=wind.Solver(max_iterations=1), parameterizations=ON2)
    # Compare local window around the tower (160 m shift = 80 cells in x).
    patch_a = a.wake.tke[:6, 20:50, 15:55]
    patch_b = b.wake.tke[:6, 20:50, 95:135]
    assert float(patch_a.max()) > 0.05
    np.testing.assert_allclose(patch_a, patch_b, rtol=0, atol=1e-2)



def perimeter_block():
    """A 40 m perimeter block (60 x 60 m, 30 x 30 m courtyard) at (100, 100) among eight 10 m houses."""
    from shapely.geometry import box
    from fixtures.footprints import building as make_building, city as make_city

    block = make_building("block", box(70, 70, 130, 130).difference(box(85, 85, 115, 115)), 40.0)
    houses = [make_building(f"house{n}", box(100 + dx - 7, 100 + dy - 7, 100 + dx + 7, 100 + dy + 7), 10.0)
              for n, (dx, dy) in enumerate((dx, dy) for dx in (-55, 0, 55) for dy in (-55, 0, 55) if dx or dy)]
    return make_city(block, *houses)


def solve_block(parameterizations, direction):
    return wind.run(perimeter_block(), speed=5.0, direction=direction, resolution=2.0, bounds=(0, 0, 0, 200, 200, 100),
                    footprints=wind.Footprints(), solver=wind.Solver(max_iterations=400),
                    parameterizations=parameterizations)


def test_code2_zone_stays_out_of_the_towers_own_courtyard_and_centres_on_the_outer_ring():
    """The zone lies outside the building: its reach is measured from the outer ring, so the courtyard is not
    in it, and its sectors turn about the vertex mean of the outer ring, so mirrored winds give mirrored zones.
    Before, the courtyard got zone turbulence (k up to 0.17 m^2/s^2 here) and the sector origin sat at an
    interior point on one side of the ring (mirror mismatch 7.5 against 0.7 now, which is the solve's)."""
    off, on, mirrored = solve_block(OFF2, 270.0), solve_block(ON2, 270.0), solve_block(ON2, 90.0)
    x, y = np.meshgrid(on.x + on.origin[0], on.y + on.origin[1])
    courtyard = (np.abs(x - 100) < 15) & (np.abs(y - 100) < 15)
    k = on.wake.tke[0]
    assert k[~courtyard].max() > 1.0  # the zone is active around the block
    assert k[courtyard].max() == 0
    change = np.linalg.norm(np.asarray(on.velocity)[0] - np.asarray(off.velocity)[0], axis=-1)
    assert change[courtyard].mean() < 0.005
    assert np.abs(mirrored.wake.tke[0][:, ::-1] - k).max() < 0.15 * k.max()
