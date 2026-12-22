"""Building parameterization settings reach native preparation, metadata and eligibility."""
import json

import numpy as np
import pytest
from dtcc_qes import _qes, wind
from fixtures.geometry import tower_city
from fixtures.specs import REFERENCE_PACKAGE, pedestrian_solver, reference_parameterizations
from fixtures.turbulence_domain import blocks

pytestmark = pytest.mark.usefixtures("dtcc_logger")
BOUNDS = (0, 0, 0, 160, 160, 64)
# A slender 40 m tower (H/L = 5) triggers the high-rise wake; 2 m cells resolve sidewall zones.
SLENDER = dict(speed=5, direction=270, bounds=BOUNDS, resolution=2, solver=wind.Solver(max_iterations=200))


def slender_city():
    return blocks((10, 10, 10, 40), width=8)


# Each opt-in setting the reference model leaves off, as (changes, fields a record from before it lacks).
OPT_INS = {
    "tall_buildings": (dict(tall_buildings=1), ("tall_buildings",)),
    "edge_diffusion": (dict(edge_diffusion=.072, edge_diffusion_floor=.5, edge_diffusion_keep_far_wake=True),
                       ("edge_diffusion", "edge_diffusion_floor", "edge_diffusion_keep_far_wake")),
    "district_background": (dict(district_background=True), ("district_background",)),
    "canyon_end_fade": (dict(canyon_end_fade=True), ("canyon_end_fade",)),
    "wake_blend": (dict(wake_blend=.072), ("wake_blend",)),
    "angle_fade": (dict(angle_fade=2.5), ("angle_fade",)),
    "canyon_vortex": (dict(canyon_vortex="closed_loop_v1"), ("canyon_vortex",)),
    "along_street_projection": (dict(along_street_projection="signed"), ("along_street_projection",)),
    "canyon_search": (dict(canyon_search="street_axis_v1"), ("canyon_search",)),
    "along_street_profile": (dict(along_street_profile="mw_v1"), ("along_street_profile",)),
    "lee_cavity": (dict(lee_cavity="reflected_v1"), ("lee_cavity",)),
    "lee_cavity_gated": (dict(lee_cavity="reflected_gated_v1"), ("lee_cavity",)),
}


def test_package_resolves_on_wake_code_2_only_and_native_defaults_are_the_reference_model():
    # The native defaults are the QES-Winds model of earlier releases, the one pedestrian-v1 qualifies.
    assert wind.Parameterizations._from_model(_qes.ModelSettings()) == reference_parameterizations()
    earlier = dict(schema_version=1, rooftop=1, upwind_cavity=2, street_canyon=1, wake=2, high_rise=0, sidewall=1,
                   wall_roughness=0.001, angle_fade=0.0, tall_buildings=0, wake_blend=0.0, edge_diffusion=0.0,
                   edge_diffusion_floor=0.0, edge_diffusion_keep_far_wake=False, canyon_end_fade=False,
                   district_background=False, canyon_vortex="legacy", along_street_projection="legacy",
                   canyon_search="legacy", along_street_profile="legacy", lee_cavity="legacy")
    assert reference_parameterizations().to_dict() == earlier
    package = dict(tall_buildings=1, edge_diffusion=0.072, edge_diffusion_keep_far_wake=True, district_background=True,
                   lee_cavity="reflected_gated_v1", along_street_projection="signed",
                   canyon_search="street_axis_v1", along_street_profile="mw_cap_v1")
    assert wind.Parameterizations().to_dict() == earlier | package
    assert set(package) == set(REFERENCE_PACKAGE)
    # Other wake codes and wake_blend resolve the package to off; explicit values win.
    for changes in (dict(wake=1), dict(wake=3), dict(wake_blend=0.072)):
        assert {k: getattr(wind.Parameterizations(**changes), k) for k in package} == REFERENCE_PACKAGE
    assert wind.Parameterizations(district_background=False).tall_buildings == 1
    # The canyon parts need the street-canyon zone and exclude canyon_end_fade; the bound needs the search.
    canyon = ("along_street_projection", "canyon_search", "along_street_profile")
    for changes in (dict(street_canyon=0), dict(canyon_end_fade=True)):
        p = wind.Parameterizations(**changes)
        assert [getattr(p, k) for k in canyon] == ["legacy"] * 3 and p.lee_cavity == "reflected_gated_v1"
    p = wind.Parameterizations(canyon_search="legacy")
    assert (p.along_street_projection, p.along_street_profile) == ("signed", "legacy")


@pytest.mark.parametrize("name", OPT_INS)
def test_opt_ins_round_trip_and_a_record_from_before_them_reads_them_as_off(name):
    changes, added = OPT_INS[name]
    spec = reference_parameterizations(**changes)
    assert wind.Parameterizations.from_dict(spec.to_dict()) == spec
    old = {k: v for k, v in spec.to_dict().items() if k not in added}
    assert wind.Parameterizations.from_dict(old) == reference_parameterizations()


def test_the_default_package_reaches_every_prepared_domain():
    # Products that build their own domain (datasets, comfort) start from the Python default.
    from dtcc_qes import _city
    from fixtures.geometry import tower_city as city_fixture
    geometry = _city.extract_city(city_fixture(), "measured")
    prepared = _city.prepare_domain(geometry, reference_height=10.0, roughness_length=0.1, resolution=4.0,
                                    bounds=None, horizontal_padding=20.0, vertical_clearance=20.0,
                                    max_cells=10_000_000, terrain=None)
    assert wind.Parameterizations._from_model(prepared.model) == wind.Parameterizations()


@pytest.mark.parametrize("changes,match", [
    (dict(rooftop=3), r"rooftop must be an integer in \[0, 2\]"),
    (dict(upwind_cavity=-1), "upwind_cavity"),
    (dict(street_canyon=2), "street_canyon"),
    (dict(high_rise=True), "high_rise"),
    (dict(sidewall=1.0), "sidewall"),
    (dict(wall_roughness=0), "wall_roughness must be positive"),
    (dict(wall_roughness=float("nan")), "wall_roughness"),
    (dict(wall_roughness=1e39), "finite in float32"),
    (dict(wake=0), "wake must be nonzero"),
])
def test_invalid_settings_are_rejected_on_construction(changes, match):
    with pytest.raises(ValueError, match=match):
        wind.Parameterizations(**changes)


def test_numpy_integer_settings_are_coerced_and_wake_may_be_off():
    spec = wind.Parameterizations(np.int64(0), 0, 0, 0, 0, 0)
    assert spec.wake == 0 and type(spec.rooftop) is int


@pytest.fixture(scope="module")
def reference_run():
    return wind.run(slender_city(), **SLENDER, parameterizations=reference_parameterizations())


@pytest.mark.parametrize("changes", [dict(high_rise=1), dict(wall_roughness=0.05), dict(sidewall=0),
                                     dict(street_canyon=0), dict(upwind_cavity=1), dict(wake=1), dict(wake=3),
                                     dict(rooftop=0, street_canyon=0, sidewall=0, wake=0, upwind_cavity=0)])
def test_each_setting_reaches_the_solver_and_is_recorded(changes, reference_run):
    spec = reference_parameterizations(**changes)
    result = wind.run(slender_city(), **SLENDER, parameterizations=spec)
    assert np.nanmax(np.abs(result.velocity - reference_run.velocity)) > 0.1
    model = result.metadata["model"]
    assert wind.Parameterizations.from_dict(model["parameterizations"]) == spec
    assert model["high_rise_flag"] == spec.high_rise and model["wall_roughness"] == spec.wall_roughness
    json.dumps(result.metadata, allow_nan=False)


POLICY = dict(speed=5, direction=270, bounds=BOUNDS, solver=pedestrian_solver())


def test_the_reference_model_is_inside_pedestrian_policy():
    preview = wind.preview_grid(tower_city(), **POLICY, parameterizations=reference_parameterizations())
    assert "unqualified_model_settings" not in preview.eligibility["exclusions"]


@pytest.mark.parametrize("spec", [wind.Parameterizations(), wind.Parameterizations(wake=3),
                                  reference_parameterizations(high_rise=1),
                                  reference_parameterizations(wall_roughness=0.002),
                                  *(reference_parameterizations(**changes) for changes, _ in OPT_INS.values())],
                         ids=["package", "wake3", "high_rise", "wall_roughness", *OPT_INS])
def test_every_other_model_is_outside_pedestrian_policy(spec):
    preview = wind.preview_grid(tower_city(), **POLICY, parameterizations=spec)
    assert "unqualified_model_settings" in preview.eligibility["exclusions"]


def test_an_unqualified_model_is_rejected_before_native_allocation(monkeypatch):
    monkeypatch.setattr(_qes, "WindRunner", lambda: pytest.fail("allocated native fields"))
    with pytest.raises(wind.UnacceptedResultError) as error:
        wind.run(tower_city(), **dict(POLICY, solver=pedestrian_solver(raise_on_failure=True)),
                 parameterizations=reference_parameterizations(high_rise=1))
    # An experimental native build is rejected at input preflight, before the
    # prepared-model check. It must not inherit qualification.
    expected = "unqualified_model_settings" if _qes.solver_policy_build_supported else "unqualified_build"
    assert expected in error.value.exclusions


@pytest.mark.parametrize("operation", [wind.run, wind.preview_grid])
def test_parameterizations_require_the_specification(operation):
    with pytest.raises(TypeError, match="parameterizations must be Parameterizations"):
        operation(tower_city(), speed=5, direction=270, bounds=BOUNDS, parameterizations=dict(high_rise=1))
