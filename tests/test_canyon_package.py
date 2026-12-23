"""Street canyon: the signed along-street tangent and the along-street bound (part of the default package).

The fixtures were frozen from the prototype of the signed tangent at its pinned revision: the idealized
street (two 16 m blocks, a 20 m gap) at 2 m.
"""
import json
from pathlib import Path

from dtcc_core.model import Building, City, GeometryType, Surface
import numpy as np
import pytest
from dtcc_qes import wind
from fixtures.wake import SINGLE, single

FIXTURE = Path(__file__).parent / "fixtures" / "reference" / "canyon_package"
PROVENANCE = json.loads((FIXTURE / "street_2m.json").read_text())
REFERENCE = np.load(FIXTURE / "street_2m.npz")
COMBINATIONS = [tuple(v) for v in PROVENANCE["combinations"].values()]  # (along_street_projection, vortex)
LEGACY_CANYON = dict(along_street_projection="legacy", canyon_search="legacy", along_street_profile="legacy")


def legacy_canyon(**changes):
    """The default package with the legacy street canyon, plus the given changes: the canyon settings joined
    the default package after these tests were written, so each test states every canyon setting it uses."""
    return wind.Parameterizations(**(LEGACY_CANYON | changes))


SIGNED = legacy_canyon(along_street_projection="signed")


def street(angle):
    case = PROVENANCE["cases"][f"{angle:+g}"]
    city = City()
    for i, solid in enumerate(case["buildings"]):
        building = Building(id=f"solid-{i}")
        building.estimated_height = solid["height"]
        ring = np.column_stack((solid["rings"][0], np.full(len(solid["rings"][0]), solid["height"])))
        building.add_geometry(Surface(vertices=ring), GeometryType.LOD0)
        city.add_building(building)
    p = case["profile"]
    profile = wind.MeasuredProfile(p["heights"], p["speeds"], direction=p["direction"],
                                   reference_height=p["reference_height"], roughness_length=p["roughness_length"],
                                   below=p["below"], above=p["above"], interpolation=p["interpolation"])
    return city, profile, case["domain"]


def prepare(angle, parameterizations):
    city, profile, domain = street(angle)
    resolution = PROVENANCE["resolution"]
    model = wind.prepare(city, profile, resolution=resolution, bounds=tuple(domain), terrain=domain[2],
                         footprints=wind.Footprints(fallback="tallest"), height_policy="allow_estimated",
                         parameterizations=parameterizations,
                         solver=wind.Solver(method="sor", raise_on_failure=True))  # the prototype references used SOR
    return model, profile


def window(result):
    """The fixture's cell-centre window."""
    x = result.x + float(result.origin[0])
    y = result.y + float(result.origin[1])
    i = np.flatnonzero((x > PROVENANCE["x_range"][0]) & (x < PROVENANCE["x_range"][1]))
    j = np.flatnonzero((y > PROVENANCE["y_range"][0]) & (y < PROVENANCE["y_range"][1]))
    k = np.array([int(np.argmin(np.abs(result.z - z))) for z in PROVENANCE["layers_m"]])
    np.testing.assert_allclose(result.z[k], PROVENANCE["layers_m"])
    return np.asarray(result.velocity)[np.ix_(k, j, i)]


def solve(angle, along):
    # The prototype predates the lee cavity setting, so the fixtures carry the legacy cavity; at 30 degrees the
    # default gated cavity would reflect the street walls' lee cavities.
    model, profile = prepare(angle, legacy_canyon(along_street_projection=along, lee_cavity="legacy"))
    with model:
        return model.run(profile)


@pytest.mark.parametrize("changes, match", [
    (dict(along_street_projection=True), "along_street_projection must be legacy or signed"),
    (dict(along_street_projection="signed", street_canyon=0), "along_street_projection requires street_canyon=1"),
    (dict(along_street_projection="signed", canyon_end_fade=True), "cannot be combined with canyon_end_fade"),
    (dict(along_street_projection="signed", wake=3), "cannot be combined with wake=3 or wake_blend"),
    (dict(along_street_projection="signed", wake_blend=0.072, edge_diffusion=0), "wake=3 or wake_blend"),
])
def test_invalid(changes, match):
    with pytest.raises(ValueError, match=match):
        legacy_canyon(**changes)


@pytest.mark.parametrize("field, value, match", [
    ("canyon_end_fade", True, "along_street_projection cannot be combined with canyon_end_fade"),
    ("street_canyon", 0, "along_street_projection requires street_canyon=1"),
])
def test_native_rejects_with_the_same_message(field, value, match):
    settings = legacy_canyon(along_street_projection="signed")
    object.__setattr__(settings, field, value)  # bypass the Python check
    with pytest.raises(ValueError, match=match):
        wind.run(single(), speed=5, direction=270, **SINGLE, parameterizations=settings)


def test_defaults_and_old_payloads_are_legacy():
    assert wind.Parameterizations().along_street_projection == "signed"
    payload = legacy_canyon().to_dict()
    del payload["along_street_projection"]
    assert wind.Parameterizations.from_dict(payload) == legacy_canyon()
    assert wind.Parameterizations.from_dict(SIGNED.to_dict()) == SIGNED


@pytest.mark.parametrize("angle", [30.0, 0.0])
@pytest.mark.parametrize("along, vortex", COMBINATIONS)
def test_matches_the_prototype(angle, along, vortex):
    result = solve(angle, along)
    np.testing.assert_allclose(window(result), REFERENCE[f"a{angle:+g}_{along}_{vortex}"], rtol=0, atol=1e-4)
    assert result.metadata["model"]["parameterizations"]["along_street_projection"] == along


def test_tangents_agree_without_obliquity():
    np.testing.assert_allclose(REFERENCE["a+0_signed_legacy"], REFERENCE["a+0_legacy_legacy"], atol=1e-4)


def test_signed_tangent_follows_the_wind():
    """At 30 degrees the wind has a northward component along the street (tangent +y): the signed
    tangent turns the gap's mid-height along-street flow northward, the legacy tangent southward."""
    gap = np.abs(PROVENANCE["x_range"][0] + 2 * np.arange(1, 17) - 1 - 120) < 6  # x within 6 m of the gap centre
    signed = REFERENCE["a+30_signed_legacy"][1][:, gap, 1]
    legacy = REFERENCE["a+30_legacy_legacy"][1][:, gap, 1]
    assert np.median(signed) > 0 > np.median(legacy)


def mirror_error(parameterizations):
    """|field(+30) - mirror(field(-30))|; the grid and the street are symmetric about y = 120 m."""
    city, profile, domain = street(30.0)
    fields = []
    for direction in (240.0, 300.0):  # 270 - 30 and 270 + 30
        turned = profile.with_direction(direction)
        with wind.prepare(city, turned, resolution=PROVENANCE["resolution"], bounds=tuple(domain), terrain=domain[2],
                          footprints=wind.Footprints(fallback="tallest"), height_policy="allow_estimated",
                          parameterizations=parameterizations, solver=wind.Solver(raise_on_failure=True)) as model:
            fields.append(np.asarray(model.run(turned).velocity))
    mirror = fields[1][:, ::-1].copy()
    mirror[..., 1] *= -1
    return np.abs(mirror - fields[0])


def test_mirrored_winds_give_mirrored_fields():
    """The legacy canyon search is not exactly mirror-symmetric (from its rounding); the signed tangent must
    be no less symmetric."""
    assert mirror_error(SIGNED).max() <= mirror_error(legacy_canyon()).max()


def test_flags_are_unchanged_and_runs_do_not_carry_over():
    legacy, profile = prepare(30.0, legacy_canyon())
    with legacy:
        flags = np.asarray(legacy.run(profile).cell_flags)
    model, profile = prepare(30.0, SIGNED)
    with model:
        first = model.run(profile)
        model.run(profile.with_direction(270.0))
        model.run(profile.with_direction(90.0))
        again = model.run(profile)
    np.testing.assert_array_equal(first.cell_flags, flags)
    np.testing.assert_array_equal(again.velocity, first.velocity)


def test_linear_in_inflow_speed():
    model, profile = prepare(30.0, SIGNED)
    with model:
        base = np.asarray(model.run(profile).velocity)
        double = np.asarray(model.run(profile.scaled(2.0)).velocity)
    np.testing.assert_allclose(double, 2 * base, rtol=0, atol=2e-3 * np.abs(base).max())


def test_no_canyon_no_change():
    base = wind.run(single(), speed=5, direction=270, **SINGLE, parameterizations=legacy_canyon())
    signed = wind.run(single(), speed=5, direction=270, **SINGLE, parameterizations=SIGNED)
    np.testing.assert_array_equal(signed.velocity, base.velocity)


# The along-street bound: canyon_search=street_axis_v1 with along_street_profile=mw_cap_v1.
BOUND = legacy_canyon(canyon_search="street_axis_v1", along_street_profile="mw_cap_v1")
GAP = dict(x=(112.0, 128.0), y=(80.0, 160.0))  # inside the 20 m gap, away from the street ends


def street_from(direction, parameterizations):
    """The idealized street with the wind from a given meteorological direction (180: along the street)."""
    city, profile, domain = street(0.0)
    profile = profile.with_direction(direction)
    with wind.prepare(city, profile, resolution=PROVENANCE["resolution"], bounds=tuple(domain), terrain=domain[2],
                      footprints=wind.Footprints(fallback="tallest"), height_policy="allow_estimated",
                      parameterizations=parameterizations, solver=wind.Solver(raise_on_failure=True)) as model:
        return model.run(profile)


def gap_cells(result, below):
    x = result.x + float(result.origin[0])
    y = result.y + float(result.origin[1])
    i = (x > GAP["x"][0]) & (x < GAP["x"][1])
    j = (y > GAP["y"][0]) & (y < GAP["y"][1])
    return np.ix_(np.flatnonzero(result.z < below), np.flatnonzero(j), np.flatnonzero(i))


@pytest.mark.parametrize("changes, match", [
    (dict(canyon_search="axis"), "canyon_search must be legacy or street_axis_v1"),
    (dict(along_street_profile="mw_v1"), "along_street_profile must be legacy or mw_cap_v1"),
    (dict(along_street_profile="mw_cap_v1"), "along_street_profile=mw_cap_v1 requires canyon_search=street_axis_v1"),
    (dict(canyon_search="street_axis_v1"), "canyon_search=street_axis_v1 requires along_street_profile=mw_cap_v1"),
    (dict(canyon_search="street_axis_v1", along_street_profile="mw_cap_v1", street_canyon=0),
     "canyon_search and along_street_profile require street_canyon=1"),
    (dict(canyon_search="street_axis_v1", along_street_profile="mw_cap_v1", canyon_end_fade=True),
     "cannot be combined with canyon_end_fade"),
    (dict(canyon_search="street_axis_v1", along_street_profile="mw_cap_v1", wake=3),
     "cannot be combined with wake=3 or wake_blend"),
])
def test_bound_invalid(changes, match):
    with pytest.raises(ValueError, match=match):
        legacy_canyon(**changes)


def test_bound_native_rejects_with_the_same_message():
    settings = legacy_canyon(canyon_search="street_axis_v1", along_street_profile="mw_cap_v1")
    object.__setattr__(settings, "canyon_end_fade", True)  # bypass the Python check
    with pytest.raises(ValueError, match="canyon_search and along_street_profile cannot be combined with canyon_end_fade"):
        wind.run(single(), speed=5, direction=270, **SINGLE, parameterizations=settings)
    settings = legacy_canyon()
    object.__setattr__(settings, "along_street_profile", "mw_cap_v1")  # bypass the Python check
    with pytest.raises(ValueError, match="along_street_profile=mw_cap_v1 requires canyon_search=street_axis_v1"):
        wind.run(single(), speed=5, direction=270, **SINGLE, parameterizations=settings)
    settings = legacy_canyon()
    object.__setattr__(settings, "canyon_search", "street_axis_v1")  # bypass the Python check
    with pytest.raises(ValueError, match="canyon_search=street_axis_v1 requires along_street_profile=mw_cap_v1"):
        wind.run(single(), speed=5, direction=270, **SINGLE, parameterizations=settings)


def test_bound_defaults_payloads_and_metadata():
    default = wind.Parameterizations()
    assert (default.canyon_search, default.along_street_profile) == ("street_axis_v1", "mw_cap_v1")
    # An explicit legacy value of one leaves the other legacy.
    for changes in (dict(canyon_search="legacy"), dict(along_street_profile="legacy")):
        p = wind.Parameterizations(**changes)
        assert (p.canyon_search, p.along_street_profile) == ("legacy", "legacy")
    payload = legacy_canyon().to_dict()
    del payload["canyon_search"], payload["along_street_profile"]
    assert wind.Parameterizations.from_dict(payload) == legacy_canyon()
    assert wind.Parameterizations.from_dict(BOUND.to_dict()) == BOUND
    model = street_from(180.0, BOUND).metadata["model"]["parameterizations"]
    assert (model["canyon_search"], model["along_street_profile"]) == ("street_axis_v1", "mw_cap_v1")


def test_bound_is_production_with_the_wind_normal_to_the_street():
    """The legacy canyon stage runs unchanged and the bound pass finds nothing else to cap."""
    production = street_from(270.0, legacy_canyon())
    bound = street_from(270.0, BOUND)
    assert np.array_equal(np.asarray(production.cell_flags), np.asarray(bound.cell_flags))
    assert np.array_equal(np.asarray(production.velocity), np.asarray(bound.velocity))


def test_bound_slows_the_street_parallel_to_the_wind_and_keeps_the_flags():
    """With the wind along the street the legacy search finds no canyon, and the along-street flow near the
    ground exceeds the profile in the gap, so the cap slows it; the flags stay the legacy ones and the flow
    keeps the wind's direction (+y for wind from 180)."""
    production = street_from(180.0, legacy_canyon())
    bound = street_from(180.0, BOUND)
    assert np.array_equal(np.asarray(production.cell_flags), np.asarray(bound.cell_flags))
    v_production, v_bound = (np.asarray(r.velocity)[..., 1][gap_cells(r, 3.0)] for r in (production, bound))
    assert v_production.mean() > 0 and v_bound.mean() > 0
    assert v_bound.mean() < 0.95 * v_production.mean()


def test_bound_failure_does_not_leak_into_the_next_condition():
    """A solve that fails inside the bound pass (here the canyon decision trace runs out mid-pass) must
    leave no capped candidates behind: the next condition on the same runner equals a fresh runner's."""
    from dtcc_qes import _qes
    from fixtures.condition_state import configuration, prepare as prepare_runner

    config = configuration(canyon_search=1, along_street_profile=2)  # a street along y between blocks 0 and 1
    monitor = wind.MonitorSpec((0, 100, 0, 80), heights=(), receptors=(wind.Receptor("p", 11, 21, 3),),
                               global_mass=True, turbulence=True, history_limit=20)
    control = wind.Solver(max_solve_seconds=10, checkpoint_interval=3, monitor=monitor)._native((0, 0, 0), None)
    options = _qes.SolverOptions()
    options.precision, options.max_iterations, options.tolerance = "float64", 12, 1e-12

    def condition(direction):
        value = _qes.WindCondition()
        value.direction = direction
        return value

    runner = prepare_runner(config, 0)
    traced = runner._solve_trace(condition(180.0), options, control=control, cells=[[5, 10, 1]],
                                 canyon_buildings=[0, 1, 2], maximum_decisions=100000)
    events = list(traced["trace"]["canyon_events"])
    assert "bound" in events
    limit = (events.index("bound") + len(events)) // 2  # well inside the bound pass
    with pytest.raises(ValueError, match="Canyon decision trace limit reached"):
        runner._solve_trace(condition(180.0), options, control=control, cells=[[5, 10, 1]],
                            canyon_buildings=[0, 1, 2], maximum_decisions=limit)
    after = runner.solve(condition(270.0), options, control=control)
    fresh = prepare_runner(config, 0).solve(condition(270.0), options, control=control)
    np.testing.assert_array_equal(after["velocity"], fresh["velocity"])


def oblique_street(rotation=20.0, length=80.0, depth=20.0, gap=16.0, height=18.0, centre=(100.0, 100.0)):
    """Two blocks with a 16 m street between them, turned against the grid."""
    turn = np.radians(rotation)
    rotate = np.array([[np.cos(turn), -np.sin(turn)], [np.sin(turn), np.cos(turn)]])
    city = City()
    for n, y0 in enumerate((-gap / 2 - depth, gap / 2)):
        corners = np.array([(-length / 2, y0), (-length / 2, y0 + depth), (length / 2, y0 + depth), (length / 2, y0)])
        building = Building(id=f"block-{n}")
        building.measured_height = height
        building.add_geometry(Surface(vertices=np.c_[corners @ rotate.T + np.asarray(centre), np.zeros(4)]),
                              GeometryType.LOD0)
        city.add_building(building)
    return city


@pytest.mark.parametrize("direction", [90.0, 157.5])
def test_bound_never_raises_or_reverses_a_face_on_an_oblique_street(direction):
    """On a street turned against the grid, capping the along-street part of a face's vector changes its own
    component by the along-street share of the cut, which could raise or reverse it (up to +0.49 m/s here
    before the clamp). Every capped face must move toward zero and keep its sign."""
    from dtcc_qes import _qes
    from dtcc_qes.wind import _native_solver

    profile = wind.LogProfile(5.0, direction, reference_height=10.0, roughness_length=0.1)
    monitor = wind.MonitorSpec((0, 200, 0, 200), heights=(), receptors=(wind.Receptor("p", 5, 5, 3),),
                               global_mass=True, turbulence=True, history_limit=20)
    bounded = wind.Solver(max_solve_seconds=60, checkpoint_interval=3, monitor=monitor)
    options = _native_solver(bounded)
    options.max_iterations = 1
    condition = _qes.WindCondition()
    condition.speed, condition.reference_height, condition.direction = 5.0, 10.0, direction
    with wind.prepare(oblique_street(), profile, resolution=2.0, bounds=(0, 0, 0, 200, 200, 60),
                      turbulence=wind.Turbulence()) as model:  # the default package: signed tangent with the bound
        trace = model._runner._solve_trace(condition, options, control=bounded._native(model._prepared.origin, None),
                                           cells=[[1, 1, 1]], canyon_buildings=[0, 1], maximum_decisions=100_000,
                                           building_frames=False)["trace"]
    # bound event columns (StreetCanyon.cpp): id, y_id, k, face, axis, own, value, a, B, legacy, ...
    rows = np.asarray(trace["canyon_values"])[np.asarray(trace["canyon_events"]) == "bound"]
    own, value = rows[:, 5], rows[:, 6]
    assert (np.abs(value - own) > 0.1).sum() > 1000  # the cap is active
    assert np.all(np.abs(value) <= np.abs(own)) and np.all(value * own >= 0)


SIGNED_BOUND = legacy_canyon(along_street_projection="signed", canyon_search="street_axis_v1",
                             along_street_profile="mw_cap_v1")


@pytest.mark.parametrize("direction, alone", [
    (270.0, legacy_canyon(along_street_projection="signed")),  # the bound finds nothing to cap
    (180.0, BOUND),  # no legacy canyon for the signed tangent to act on
])
def test_signed_bound_reduces_to_one_part(direction, alone):
    """With the wind normal to the street the combination is the signed tangent alone, with the wind along it
    the bound alone."""
    combined = street_from(direction, SIGNED_BOUND)
    single_part = street_from(direction, alone)
    assert np.array_equal(np.asarray(combined.cell_flags), np.asarray(single_part.cell_flags))
    assert np.array_equal(np.asarray(combined.velocity), np.asarray(single_part.velocity))


def test_the_default_is_the_validated_signed_bound():
    """The default package carries the signed tangent with the bound (and the gated lee cavity), the
    combination validated on AIJ (docs/validation.md)."""
    assert wind.Parameterizations() == SIGNED_BOUND
    assert SIGNED_BOUND.lee_cavity == "reflected_gated_v1"
