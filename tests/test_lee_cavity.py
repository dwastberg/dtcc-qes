"""Lee cavity direction: the incident wind reflected in the lee face (OBLIQUE_CAVITY_PLAN.md, phase 1), and
the same reflection gated to faces more than 22.5 degrees from the wind (plan rev 3, phase R1).

The single building (fixtures.wake) is a 20 m (x) by 30 m (y) box, symmetric about y = 100 m on a
symmetric grid. At 270 degrees its east face is normal to the wind. At 240 degrees the wind blows toward
30 degrees (east-north-east): 30 degrees off the east face's normal and 60 degrees off the north face's.
At 250 degrees the two lee faces sit at 20 and 70 degrees, at 247.5 degrees at 22.5 (on the gate's
boundary) and 67.5, and at 225 degrees both at 45.
"""
import numpy as np
import pytest
from dtcc_qes import wind
from fixtures.wake import SINGLE, single

LEGACY = wind.Parameterizations(lee_cavity="legacy")  # the default package with the legacy cavity
REFLECTED = wind.Parameterizations(lee_cavity="reflected_v1")
GATED = wind.Parameterizations(lee_cavity="reflected_gated_v1")
TRACE_BOUNDS = (0, 0, 0, 200, 200, 80)  # the read-only trace needs turbulence, which needs a taller domain


def run(direction, parameterizations, speed=5.0):
    """Converged solve (the default velocity stop rule), unlike the fixture's 400-iteration cap."""
    return wind.run(single(), speed=speed, direction=direction, **dict(SINGLE, solver=wind.Solver()),
                    parameterizations=parameterizations)


def trace(city, bounds, parameterizations, cells, stage="wake", profile=None, **wind_args):
    """Face velocities (u-, u+, v-, v+, w-, w+) and flags of the given (i, j, k) cells after a construction
    stage: before the later zones and the solve (read-only construction trace)."""
    model = wind.prepare(city, profile, **wind_args, resolution=SINGLE["resolution"], bounds=tuple(bounds),
                         terrain=bounds[2], footprints=wind.Footprints(fallback="tallest"),
                         height_policy="allow_estimated", parameterizations=parameterizations,
                         turbulence=wind.Turbulence())
    try:
        prepared = model._prepared
        condition = wind._native_condition(prepared.domain["profile"])
        options = wind._native_solver(wind.Solver(method="sor", max_iterations=1))  # trace control runs SOR only
        monitor = wind.MonitorSpec(region=(float(bounds[0]), float(bounds[3]), float(bounds[1]), float(bounds[4])),
                                   heights=(), frame="world", history_limit=4,
                                   receptors=(wind.Receptor("p", bounds[0] + 5.0, bounds[1] + 5.0, 2.0, required=False),))
        control = wind.Solver(max_iterations=1, max_solve_seconds=600, checkpoint_interval=1,
                              monitor=monitor)._native(prepared.origin, None)
        native = model._runner._solve_trace(condition, options, control=control, cells=[list(c) for c in cells])
    finally:
        model.close()
    frames = native["trace"]["frames"]
    after = max(n for n, f in enumerate(frames) if f["stage"] == stage and f["building"] < 0)
    return np.asarray(frames[after]["faces"], dtype=np.float64), np.asarray(frames[after]["flags"])


def written(legacy, flags):
    """Cavity cells whose four horizontal faces the cavity wrote: all reversed under legacy, which writes -U
    with U toward +x and +y here (an edge cell shares faces with the open flow beside it)."""
    return (flags == 4) & np.all(legacy[:, :4] < 0, axis=1)


def cells_in(bounds, xs, ys, k=1):
    """(i, j, k) of the cells containing the given world x and y (origin at the bounds' corner)."""
    h = SINGLE["resolution"]
    return [(int((x - bounds[0]) // h), int((y - bounds[1]) // h), k) for x in xs for y in ys]


@pytest.mark.parametrize("changes, match", [
    (dict(lee_cavity="reflected"), "lee_cavity must be legacy, reflected_v1 or reflected_gated_v1"),
    (dict(lee_cavity="reflected_gated_v1", wake=3), "lee_cavity requires wake=2 without wake_blend"),
    (dict(lee_cavity="reflected_v1", wake=3), "lee_cavity requires wake=2 without wake_blend"),
    (dict(lee_cavity="reflected_v1", wake=1), "lee_cavity requires wake=2 without wake_blend"),
    (dict(lee_cavity="reflected_v1", wake_blend=0.072, edge_diffusion=0), "lee_cavity requires wake=2 without wake_blend"),
])
def test_invalid(changes, match):
    with pytest.raises(ValueError, match=match):
        wind.Parameterizations(**changes)


@pytest.mark.parametrize("name", ["reflected_v1", "reflected_gated_v1"])
def test_native_rejects_with_the_same_message(name):
    settings = wind.Parameterizations(lee_cavity=name)
    for name, value in dict(wake=1, edge_diffusion=0.0, edge_diffusion_keep_far_wake=False, tall_buildings=0,
                            district_background=False).items():
        object.__setattr__(settings, name, value)  # bypass the Python check
    with pytest.raises(ValueError, match="lee_cavity requires wake=2 without wake_blend"):
        run(270.0, settings)


def test_defaults_old_payloads_and_metadata():
    # The gated cavity is part of the default package (plan phase 5): wake=2 resolves to it, other wake codes
    # and wake_blend to legacy, and a payload from before the setting reads as legacy.
    assert wind.Parameterizations().lee_cavity == "reflected_gated_v1"
    for changes in (dict(wake=1), dict(wake=3), dict(wake_blend=0.072, edge_diffusion=0)):
        assert wind.Parameterizations(**changes).lee_cavity == "legacy"
    payload = wind.Parameterizations().to_dict()
    del payload["lee_cavity"]
    assert wind.Parameterizations.from_dict(payload) == LEGACY
    assert wind.Parameterizations.from_dict(REFLECTED.to_dict()) == REFLECTED
    result = run(240.0, REFLECTED)
    assert result.metadata["model"]["lee_cavity"] == 1
    assert result.metadata["model"]["parameterizations"]["lee_cavity"] == "reflected_v1"
    assert wind.Parameterizations.from_dict(GATED.to_dict()) == GATED
    result = run(250.0, GATED)
    assert result.metadata["model"]["lee_cavity"] == 2
    assert result.metadata["model"]["parameterizations"]["lee_cavity"] == "reflected_gated_v1"


def test_explicit_gated_is_the_default():
    np.testing.assert_array_equal(run(240.0, GATED).velocity, run(240.0, wind.Parameterizations()).velocity)


def test_identical_with_the_wind_normal_to_the_lee_face():
    """At 270 degrees the only lee face is normal to the wind: the reflection is the reversed wind."""
    legacy, reflected = run(270.0, LEGACY), run(270.0, REFLECTED)
    np.testing.assert_array_equal(reflected.velocity, legacy.velocity)
    np.testing.assert_array_equal(reflected.cell_flags, legacy.cell_flags)


def test_reflection_keeps_the_speed_and_turns_the_along_face_component_with_the_wind():
    """Ground-layer cavity cells 2-14 m behind the east face (outward normal +x), away from its corners: the
    reflection keeps u (reversed across the face) and reverses v, which then follows the wind (+y)."""
    cells = cells_in(TRACE_BOUNDS, np.arange(111.0, 125.0, 2.0), np.arange(93.0, 107.0, 2.0))
    legacy, flags = trace(single(), TRACE_BOUNDS, LEGACY, cells, speed=5.0, direction=240.0)
    reflected, flags_reflected = trace(single(), TRACE_BOUNDS, REFLECTED, cells, speed=5.0, direction=240.0)
    np.testing.assert_array_equal(flags_reflected, flags)
    cavity = written(legacy, flags)
    assert cavity.sum() >= 20
    np.testing.assert_allclose(reflected[cavity, :2], legacy[cavity, :2], rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(reflected[cavity, 2:4], -legacy[cavity, 2:4], rtol=1e-5, atol=1e-6)
    assert np.all(0.5 * (legacy[cavity, 0] + legacy[cavity, 1]) < 0)  # reversed across the face in both
    assert np.all(0.5 * (legacy[cavity, 2] + legacy[cavity, 3]) < 0)  # legacy: against the wind along the face
    assert np.all(0.5 * (reflected[cavity, 2] + reflected[cavity, 3]) > 0)  # reflected: with it
    np.testing.assert_array_equal(reflected[cavity, 4:], legacy[cavity, 4:])  # vertical faces untouched


def test_mirrored_winds_give_mirrored_cavities():
    """The box and grid are symmetric about y = 100 m, so 240 and 300 degrees are mirror images. The solved
    field is not exactly symmetric even with the legacy cavity (its rasterisation is not), so the reflection
    is checked where it acts: in the initial field, on cavity cells both directions write in full."""
    xs, ys = np.arange(111.0, 125.0, 2.0), np.arange(87.0, 113.0, 2.0)
    cells = cells_in(TRACE_BOUNDS, xs, ys)
    ny = int(TRACE_BOUNDS[4] // SINGLE["resolution"])
    mirrored_cells = [(i, ny - 1 - j, k) for i, j, k in cells]
    a, flags_a = trace(single(), TRACE_BOUNDS, REFLECTED, cells, speed=5.0, direction=240.0)
    b, flags_b = trace(single(), TRACE_BOUNDS, REFLECTED, mirrored_cells, speed=5.0, direction=300.0)
    legacy_a, _ = trace(single(), TRACE_BOUNDS, LEGACY, cells, speed=5.0, direction=240.0)
    both = written(legacy_a, flags_a) & (flags_b == 4)
    assert both.sum() >= 20
    mirrored = np.column_stack([b[:, 0], b[:, 1], -b[:, 3], -b[:, 2]])  # v- and v+ swap and change sign
    np.testing.assert_allclose(a[both, :4], mirrored[both], rtol=1e-4, atol=1e-5)


def test_changes_the_oblique_cavity_and_converges():
    legacy, reflected = run(240.0, LEGACY), run(240.0, REFLECTED)
    np.testing.assert_array_equal(reflected.cell_flags, legacy.cell_flags)
    assert reflected.diagnostics.converged
    assert reflected.diagnostics.max_divergence <= 2 * legacy.diagnostics.max_divergence + 1e-6
    assert np.abs(np.asarray(reflected.velocity) - np.asarray(legacy.velocity)).max() > 0.5


def test_linear_in_inflow_speed():
    base = np.asarray(run(240.0, REFLECTED).velocity)
    double = np.asarray(run(240.0, REFLECTED, speed=10.0).velocity)
    np.testing.assert_allclose(double, 2 * base, rtol=0, atol=2e-3 * np.abs(base).max())


def test_street_canyon_still_overwrites_the_cavity():
    """In the idealized street at 30 degrees the canyon zone writes the gap after the wakes, so after the
    canyon stage its cells are the same with either cavity direction."""
    from test_canyon_package import street
    city, profile, domain = street(30.0)
    cells = cells_in(domain, np.arange(111.0, 130.0, 2.0), np.arange(101.0, 140.0, 4.0))
    legacy, flags = trace(city, domain, LEGACY, cells, stage="canyon", profile=profile)
    reflected, flags_reflected = trace(city, domain, REFLECTED, cells, stage="canyon", profile=profile)
    np.testing.assert_array_equal(flags_reflected, flags)
    canyon = flags == 6
    assert canyon.sum() >= 20
    np.testing.assert_array_equal(reflected[canyon], legacy[canyon])


# reflected_gated_v1 (plan rev 3): reflected_v1 on faces more than 22.5 degrees (+ 0.01) from the wind, legacy on
# the rest.

def test_gated_is_legacy_with_the_wind_normal_to_the_lee_face():
    np.testing.assert_array_equal(run(270.0, GATED).velocity, run(270.0, LEGACY).velocity)


@pytest.mark.parametrize("direction", [240.0, 225.0])
def test_gated_is_reflected_where_every_lee_face_is_past_the_boundary(direction):
    """30/60 and 45/45 degree lee faces: the whole solved field equals reflected_v1 bitwise."""
    gated, reflected = run(direction, GATED), run(direction, REFLECTED)
    np.testing.assert_array_equal(gated.velocity, reflected.velocity)
    np.testing.assert_array_equal(gated.cell_flags, reflected.cell_flags)


EAST = (np.arange(111.0, 125.0, 2.0), np.arange(93.0, 107.0, 2.0))  # behind the east face, away from its corners
NORTH = (np.arange(91.0, 109.0, 2.0), np.arange(115.0, 118.0, 2.0))  # just behind the north face, in its span


@pytest.mark.parametrize("direction", [250.0, 247.5])
def test_gated_keeps_legacy_on_the_weak_face_and_reflects_the_other(direction):
    """The east face (20 degrees, or 22.5 on the boundary) keeps the legacy cavity exactly; the north face
    (70 or 67.5 degrees) gets the reflected one exactly. Initial field, on the cavity cells where the two
    settings differ (the north face's short cavity writes few cells in full)."""
    for xs, ys, expected in ((*EAST, "legacy"), (*NORTH, "reflected")):
        cells = cells_in(TRACE_BOUNDS, xs, ys)
        legacy, flags = trace(single(), TRACE_BOUNDS, LEGACY, cells, speed=5.0,
                              direction=direction)
        reflected, _ = trace(single(), TRACE_BOUNDS, REFLECTED, cells, speed=5.0, direction=direction)
        gated, flags_gated = trace(single(), TRACE_BOUNDS, GATED, cells, speed=5.0, direction=direction)
        np.testing.assert_array_equal(flags_gated, flags)
        cavity = (flags == 4) & (np.abs(reflected[:, :4] - legacy[:, :4]).max(axis=1) > 0.1)  # oblique face
        assert cavity.sum() >= 8, expected
        np.testing.assert_array_equal(gated[cavity], (legacy if expected == "legacy" else reflected)[cavity])


def test_gated_mirrored_winds_give_mirrored_cavities():
    """250 and 290 degrees are mirror images about y = 100 m (see the reflected_v1 test)."""
    xs, ys = np.arange(91.0, 125.0, 2.0), np.arange(87.0, 113.0, 2.0)
    cells = cells_in(TRACE_BOUNDS, xs, ys)
    ny = int(TRACE_BOUNDS[4] // SINGLE["resolution"])
    mirrored_cells = [(i, ny - 1 - j, k) for i, j, k in cells]
    a, flags_a = trace(single(), TRACE_BOUNDS, GATED, cells, speed=5.0, direction=250.0)
    b, flags_b = trace(single(), TRACE_BOUNDS, GATED, mirrored_cells, speed=5.0, direction=290.0)
    legacy_a, _ = trace(single(), TRACE_BOUNDS, LEGACY, cells, speed=5.0, direction=250.0)
    both = written(legacy_a, flags_a) & (flags_b == 4)
    assert both.sum() >= 20
    mirrored = np.column_stack([b[:, 0], b[:, 1], -b[:, 3], -b[:, 2]])
    np.testing.assert_allclose(a[both, :4], mirrored[both], rtol=1e-4, atol=1e-5)


def test_gated_changes_the_oblique_cavity_and_converges():
    legacy, gated = run(250.0, LEGACY), run(250.0, GATED)
    np.testing.assert_array_equal(gated.cell_flags, legacy.cell_flags)
    assert gated.diagnostics.converged
    assert gated.diagnostics.max_divergence <= 2 * legacy.diagnostics.max_divergence + 1e-6
    assert np.abs(np.asarray(gated.velocity) - np.asarray(legacy.velocity)).max() > 0.1


def test_gated_street_canyon_still_overwrites_the_cavity():
    from test_canyon_package import street
    city, profile, domain = street(30.0)
    cells = cells_in(domain, np.arange(111.0, 130.0, 2.0), np.arange(101.0, 140.0, 4.0))
    legacy, flags = trace(city, domain, LEGACY, cells, stage="canyon", profile=profile)
    gated, flags_gated = trace(city, domain, GATED, cells, stage="canyon", profile=profile)
    np.testing.assert_array_equal(flags_gated, flags)
    canyon = flags == 6
    assert canyon.sum() >= 20
    np.testing.assert_array_equal(gated[canyon], legacy[canyon])
