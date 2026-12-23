"""Street canyon: signed along-street tangent and closed-loop circulation (docs/SKEWED_VORTEX_PLAN.md).

The fixtures were frozen from the prototype, built from the pinned revision by
dtcc-sim-comparison/canyon_fixtures.py: the idealized street (two 16 m blocks, a 20 m gap) at 2 m.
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
COMBINATIONS = [tuple(v) for v in PROVENANCE["combinations"].values()]  # (along_street_projection, canyon_vortex)
LEGACY_CANYON = dict(along_street_projection="legacy", canyon_search="legacy", along_street_profile="legacy")


def legacy_canyon(**changes):
    """The default package with the legacy street canyon, plus the given changes: the canyon settings joined
    the default package after these tests were written, so each test states every canyon setting it uses."""
    return wind.Parameterizations(**(LEGACY_CANYON | changes))


PACKAGE = legacy_canyon(canyon_vortex="closed_loop_v1", along_street_projection="signed")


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
    """The fixture's cell-centre window (canyon_fixtures.window)."""
    x = result.x + float(result.origin[0])
    y = result.y + float(result.origin[1])
    i = np.flatnonzero((x > PROVENANCE["x_range"][0]) & (x < PROVENANCE["x_range"][1]))
    j = np.flatnonzero((y > PROVENANCE["y_range"][0]) & (y < PROVENANCE["y_range"][1]))
    k = np.array([int(np.argmin(np.abs(result.z - z))) for z in PROVENANCE["layers_m"]])
    np.testing.assert_allclose(result.z[k], PROVENANCE["layers_m"])
    return np.asarray(result.velocity)[np.ix_(k, j, i)]


def solve(angle, along, vortex):
    # The prototype predates the lee cavity setting, so the fixtures carry the legacy cavity; at 30 degrees the
    # default gated cavity would reflect the street walls' lee cavities.
    model, profile = prepare(angle, legacy_canyon(canyon_vortex=vortex, along_street_projection=along,
                                                           lee_cavity="legacy"))
    with model:
        return model.run(profile)


@pytest.mark.parametrize("changes, match", [
    (dict(canyon_vortex="closed_loop"), "canyon_vortex must be legacy or closed_loop_v1"),
    (dict(along_street_projection=True), "along_street_projection must be legacy or signed"),
    (dict(canyon_vortex="closed_loop_v1", street_canyon=0), "require street_canyon=1"),
    (dict(along_street_projection="signed", canyon_end_fade=True), "cannot be combined with canyon_end_fade"),
    (dict(canyon_vortex="closed_loop_v1", wake=3), "cannot be combined with wake=3 or wake_blend"),
    (dict(along_street_projection="signed", wake_blend=0.072, edge_diffusion=0), "wake=3 or wake_blend"),
])
def test_invalid(changes, match):
    with pytest.raises(ValueError, match=match):
        legacy_canyon(**changes)


@pytest.mark.parametrize("field, value, match", [
    ("canyon_end_fade", True, "cannot be combined with canyon_end_fade"),
    ("street_canyon", 0, "require street_canyon=1"),
])
def test_native_rejects_with_the_same_message(field, value, match):
    settings = legacy_canyon(canyon_vortex="closed_loop_v1", along_street_projection="signed")
    object.__setattr__(settings, field, value)  # bypass the Python check
    with pytest.raises(ValueError, match=match):
        wind.run(single(), speed=5, direction=270, **SINGLE, parameterizations=settings)


def test_defaults_and_old_payloads_are_legacy():
    default = wind.Parameterizations()
    assert (default.canyon_vortex, default.along_street_projection) == ("legacy", "signed")
    payload = legacy_canyon().to_dict()
    del payload["canyon_vortex"], payload["along_street_projection"]
    assert wind.Parameterizations.from_dict(payload) == legacy_canyon()
    assert wind.Parameterizations.from_dict(PACKAGE.to_dict()) == PACKAGE


@pytest.mark.parametrize("angle", [30.0, 0.0])
@pytest.mark.parametrize("along, vortex", COMBINATIONS)
def test_matches_the_prototype(angle, along, vortex):
    result = solve(angle, along, vortex)
    np.testing.assert_allclose(window(result), REFERENCE[f"a{angle:+g}_{along}_{vortex}"], rtol=0, atol=1e-4)
    model = result.metadata["model"]["parameterizations"]
    assert (model["canyon_vortex"], model["along_street_projection"]) == (vortex, along)
    circulation = result.metadata.get("canyon_circulation")
    if vortex == "legacy":
        assert circulation is None
    else:
        assert circulation["loops"] == PROVENANCE["audits"][f"a{angle:+g}_{along}_{vortex}"]["loops"]
        assert circulation["max_divergence"] < 1e-5
        assert 0 < circulation["peak_horizontal"] and 0 < circulation["peak_vertical"]


def test_tangents_agree_without_obliquity():
    for vortex in ("legacy", "closed_loop_v1"):
        np.testing.assert_allclose(REFERENCE[f"a+0_signed_{vortex}"], REFERENCE[f"a+0_legacy_{vortex}"], atol=1e-4)


def test_signed_tangent_follows_the_wind():
    """At 30 degrees the wind has a northward component along the street (tangent +y): the signed
    tangent turns the gap's mid-height along-street flow northward, the legacy tangent southward."""
    gap = np.abs(PROVENANCE["x_range"][0] + 2 * np.arange(1, 17) - 1 - 120) < 6  # x within 6 m of the gap centre
    for vortex in ("legacy", "closed_loop_v1"):
        signed = REFERENCE[f"a+30_signed_{vortex}"][1][:, gap, 1]
        legacy = REFERENCE[f"a+30_legacy_{vortex}"][1][:, gap, 1]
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
    """The legacy canyon search is not exactly mirror-symmetric (0.46 m/s at a street end below the
    roof, from its rounding); the package must be no less symmetric, and symmetric almost everywhere."""
    legacy = mirror_error(legacy_canyon())
    package = mirror_error(PACKAGE)
    assert package.max() <= legacy.max()
    assert np.quantile(package, 0.99) < 5e-3


def test_flags_are_unchanged_and_runs_do_not_carry_over():
    legacy, profile = prepare(30.0, legacy_canyon())
    with legacy:
        flags = np.asarray(legacy.run(profile).cell_flags)
    model, profile = prepare(30.0, PACKAGE)
    with model:
        first = model.run(profile)
        model.run(profile.with_direction(270.0))
        model.run(profile.with_direction(90.0))
        again = model.run(profile)
    np.testing.assert_array_equal(first.cell_flags, flags)
    np.testing.assert_array_equal(again.velocity, first.velocity)
    counts = [{k: v for k, v in r.metadata["canyon_circulation"].items() if not k.endswith("_seconds")}
              for r in (first, again)]
    assert counts[0] == counts[1]


def test_linear_in_inflow_speed():
    model, profile = prepare(30.0, PACKAGE)
    with model:
        base = np.asarray(model.run(profile).velocity)
        double = np.asarray(model.run(profile.scaled(2.0)).velocity)
    np.testing.assert_allclose(double, 2 * base, rtol=0, atol=2e-3 * np.abs(base).max())


def test_no_canyon_no_change():
    base = wind.run(single(), speed=5, direction=270, **SINGLE)
    package = wind.run(single(), speed=5, direction=270, **SINGLE, parameterizations=PACKAGE)
    np.testing.assert_array_equal(package.velocity, base.velocity)
    assert package.metadata["canyon_circulation"]["loops"] == 0


def test_solver_lifecycle():
    """Plane output on the runner and on a cloned worker, failure then retry, the other precision and
    solver path, and turbulence: the circulation is rebuilt per condition and never carried over."""
    model, profile = prepare(30.0, PACKAGE)
    with model:
        volume = model.run(profile)
        loops = volume.metadata["canyon_circulation"]["loops"]
        k = int(np.argmin(np.abs(volume.z - 5.0)))
        clone = model._runner._clone_worker()
        for runner in (model._runner, clone, model._runner):
            with model._operation():
                plane, _, _ = model._run_plane_on_runner(runner, profile, extract_layer=k)
            np.testing.assert_array_equal(plane.velocity[0], volume.velocity[k])
            assert plane.metadata["canyon_circulation"]["loops"] == loops
        with pytest.raises(Exception):
            model.run(profile, solver=wind.Solver(max_iterations=1, raise_on_failure=True))
        np.testing.assert_array_equal(model.run(profile).velocity, volume.velocity)
        for solver in (wind.Solver(method="sor", precision="float64", raise_on_failure=True),
                       wind.Solver(method="mgcg", raise_on_failure=True)):
            other = model.run(profile, solver=solver)
            assert other.metadata["canyon_circulation"]["loops"] == loops
            np.testing.assert_allclose(other.velocity, volume.velocity, atol=0.05)
    city, _, domain = street(30.0)
    with wind.prepare(city, profile, resolution=PROVENANCE["resolution"], bounds=tuple(domain), terrain=domain[2],
                      footprints=wind.Footprints(fallback="tallest"), height_policy="allow_estimated",
                      parameterizations=PACKAGE, turbulence=wind.Turbulence(),
                      solver=wind.Solver(method="sor", raise_on_failure=True)) as turbulent:
        np.testing.assert_array_equal(turbulent.run(profile).velocity, volume.velocity)


# Phase 5: canyon_search=street_axis_v1 and along_street_profile=mw_v1 (docs/SKEWED_VORTEX_PLAN.md, phase 5).
PHASE5 = legacy_canyon(canyon_search="street_axis_v1", along_street_profile="mw_v1")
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
    (dict(along_street_profile="mw"), "along_street_profile must be legacy, mw_v1 or mw_cap_v1"),
    (dict(along_street_profile="mw_cap_v1"), "along_street_profile=mw_cap_v1 requires canyon_search=street_axis_v1"),
    (dict(canyon_search="street_axis_v1", street_canyon=0), "canyon_search and along_street_profile require street_canyon=1"),
    (dict(along_street_profile="mw_v1", canyon_end_fade=True), "cannot be combined with canyon_end_fade"),
    (dict(canyon_search="street_axis_v1", wake=3), "cannot be combined with wake=3 or wake_blend"),
])
def test_phase5_invalid(changes, match):
    with pytest.raises(ValueError, match=match):
        legacy_canyon(**changes)


def test_phase5_native_rejects_with_the_same_message():
    settings = legacy_canyon(canyon_search="street_axis_v1", along_street_profile="mw_v1")
    object.__setattr__(settings, "canyon_end_fade", True)  # bypass the Python check
    with pytest.raises(ValueError, match="canyon_search and along_street_profile cannot be combined with canyon_end_fade"):
        wind.run(single(), speed=5, direction=270, **SINGLE, parameterizations=settings)


def test_phase5_defaults_payloads_and_metadata():
    default = wind.Parameterizations()
    assert (default.canyon_search, default.along_street_profile) == ("street_axis_v1", "mw_cap_v1")
    payload = legacy_canyon().to_dict()
    del payload["canyon_search"], payload["along_street_profile"]
    assert wind.Parameterizations.from_dict(payload) == legacy_canyon()
    assert wind.Parameterizations.from_dict(PHASE5.to_dict()) == PHASE5
    model = street_from(270.0, PHASE5).metadata["model"]["parameterizations"]
    assert (model["canyon_search"], model["along_street_profile"]) == ("street_axis_v1", "mw_v1")


def test_axis_search_is_the_legacy_search_with_the_wind_normal_to_the_street():
    """The declared identity: same canyon flags, velocities equal to float rounding (street_axis_v1
    implies the signed tangent, so it is compared with the legacy search and the signed tangent)."""
    legacy = street_from(270.0, legacy_canyon(along_street_projection="signed"))
    axis = street_from(270.0, legacy_canyon(canyon_search="street_axis_v1"))
    assert np.array_equal(np.asarray(legacy.cell_flags), np.asarray(axis.cell_flags))
    np.testing.assert_allclose(np.asarray(axis.velocity), np.asarray(legacy.velocity), rtol=0, atol=1e-4)


def test_axis_search_finds_the_street_parallel_to_the_wind():
    below_roof = 16.0
    legacy = street_from(180.0, legacy_canyon())
    axis = street_from(180.0, legacy_canyon(canyon_search="street_axis_v1"))
    assert not (np.asarray(legacy.cell_flags)[gap_cells(legacy, below_roof)] == 6).any()
    canyon = np.asarray(axis.cell_flags)[gap_cells(axis, below_roof)] == 6
    # The middle of the street is all canyon; the sidewall model, applied after the canyon, keeps the
    # cells beside the walls (here also the blocks' side walls) as in the legacy model.
    assert canyon[:, :, 2:-2].all() and canyon.mean() > 0.5


def test_profile_slows_the_street_parallel_to_the_wind():
    """With the wind along the street (phi = 0) the Wang / Maison profile writes less along-street speed
    near the ground than the log profile; the flow keeps the wind's direction (+y for wind from 180)."""
    log = street_from(180.0, legacy_canyon(canyon_search="street_axis_v1"))
    mw = street_from(180.0, PHASE5)
    v_log = np.asarray(log.velocity)[..., 1][gap_cells(log, 3.0)]
    v_mw = np.asarray(mw.velocity)[..., 1][gap_cells(mw, 3.0)]
    assert v_log.mean() > 0 and v_mw.mean() > 0
    assert v_mw.mean() < 0.9 * v_log.mean()


BOUND = legacy_canyon(canyon_search="street_axis_v1", along_street_profile="mw_cap_v1")


def test_bound_native_rejects_without_the_axis_search():
    settings = legacy_canyon(along_street_profile="mw_v1")
    object.__setattr__(settings, "along_street_profile", "mw_cap_v1")  # bypass the Python check
    with pytest.raises(ValueError, match="along_street_profile=mw_cap_v1 requires canyon_search=street_axis_v1"):
        wind.run(single(), speed=5, direction=270, **SINGLE, parameterizations=settings)


def test_bound_is_production_with_the_wind_normal_to_the_street():
    """Phase 5b: production's canyon stage runs unchanged and the bound pass finds nothing else to cap."""
    production = street_from(270.0, legacy_canyon())
    bound = street_from(270.0, BOUND)
    assert np.array_equal(np.asarray(production.cell_flags), np.asarray(bound.cell_flags))
    assert np.array_equal(np.asarray(production.velocity), np.asarray(bound.velocity))


def test_bound_slows_the_street_parallel_to_the_wind_and_keeps_the_flags():
    """With the wind along the street, production's along-street flow exceeds the profile everywhere in
    the gap, so the cap writes the phase 5 value there; the flags stay production's."""
    production = street_from(180.0, legacy_canyon())
    phase5 = street_from(180.0, PHASE5)
    bound = street_from(180.0, BOUND)
    assert np.array_equal(np.asarray(production.cell_flags), np.asarray(bound.cell_flags))
    v_production, v_phase5, v_bound = (np.asarray(r.velocity)[..., 1][gap_cells(r, 3.0)]
                                       for r in (production, phase5, bound))
    assert v_production.mean() > 0 and v_bound.mean() > 0
    assert v_bound.mean() < 0.95 * v_production.mean()
    np.testing.assert_allclose(v_bound, v_phase5, rtol=0, atol=0.01)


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
    """Phase 5c: with the wind normal to the street the combination is the signed tangent alone, with the
    wind along it the bound alone."""
    combined = street_from(direction, SIGNED_BOUND)
    single_part = street_from(direction, alone)
    assert np.array_equal(np.asarray(combined.cell_flags), np.asarray(single_part.cell_flags))
    assert np.array_equal(np.asarray(combined.velocity), np.asarray(single_part.velocity))


def test_the_default_is_the_validated_signed_bound():
    """CANYON_CAVITY_OPTIONS.md option 5: the default package carries the signed tangent with the bound
    (and the gated lee cavity), as run on AIJ in the combo campaign."""
    assert wind.Parameterizations() == SIGNED_BOUND
    assert SIGNED_BOUND.lee_cavity == "reflected_gated_v1"
