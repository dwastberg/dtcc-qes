"""Opt-in inflow-consistent turbulence (TRANSPORT_FIELD_PLAN.md P1b): the Blackadar mixing-length bound
and the ambient (inflow) k floor. The defaults must leave the audited model bit-identical."""

import json

import numpy as np
import pytest
from dtcc_qes import wind

from fixtures.cases import FLAT
from fixtures.turbulence import solve

pytestmark = pytest.mark.usefixtures("dtcc_logger")


def half_trace(stress):
    return 0.5 * (stress[..., 0].astype(float) + stress[..., 3] + stress[..., 5])


def test_defaults_are_bit_identical_and_recorded():
    base = solve()
    explicit = solve(turbulence=wind.Turbulence(mixing_length_bound=None, inflow_tke=None))
    for name in ("stress", "tke", "co_eps", "mixing_length"):
        np.testing.assert_array_equal(getattr(base.turbulence, name), getattr(explicit.turbulence, name))
    meta = base.metadata["turbulence"]["inflow_consistency"]
    assert meta == dict(mixing_length_bound=None, inflow_tke=None, ambient_floor_cells=0)
    assert len(base.metadata["turbulence"]["caveats"]) == 2
    assert wind.Turbulence().to_dict() == dict(schema_version=1, mixing_length="height")


def test_blackadar_bound_on_flat_ground():
    base = solve(FLAT)
    bounded = solve(FLAT, turbulence=wind.Turbulence(mixing_length_bound=5.0))
    np.testing.assert_array_equal(base.velocity, bounded.velocity)
    computed = base.turbulence.computed & bounded.turbulence.computed
    unbounded = base.turbulence.mixing_length[computed].astype(float)
    np.testing.assert_allclose(bounded.turbulence.mixing_length[computed], unbounded / (1 + unbounded / 5.0),
                               rtol=1e-6)
    assert bounded.turbulence.mixing_length[computed].max() < 5.0
    # k = (nu_T / (cPope Lm))^2 = (Lm |S| sqrt 2 / cPope)^2 falls with the square of the length ratio.
    ratio = (bounded.turbulence.mixing_length[computed].astype(float) / unbounded) ** 2
    np.testing.assert_allclose(bounded.turbulence.tke[computed], base.turbulence.tke[computed] * ratio,
                               rtol=2e-5, atol=1e-9)
    assert bounded.metadata["turbulence"]["inflow_consistency"]["mixing_length_bound"] == 5.0


def test_constant_ambient_floor_sets_the_half_trace():
    base = solve(FLAT)
    computed = base.turbulence.computed
    ambient = 1.5 * float(np.nanmax(half_trace(base.turbulence.stress)[computed]))
    floored = solve(FLAT, turbulence=wind.Turbulence(inflow_tke=ambient))
    np.testing.assert_array_equal(base.velocity, floored.velocity)
    t = floored.turbulence
    np.testing.assert_allclose(half_trace(t.stress)[computed], ambient, rtol=1e-4)
    assert t.stress_valid[computed].all() and not t.capped[computed].any()
    assert floored.metadata["turbulence"]["inflow_consistency"]["ambient_floor_cells"] == int(computed.sum())
    assert floored.metadata["turbulence"]["caveats"] == [floored.metadata["turbulence"]["caveats"][0]]


def test_ambient_table_is_linear_in_log_height_and_never_lowers_k():
    base = solve(FLAT)
    computed = base.turbulence.computed
    scale = float(np.nanmax(half_trace(base.turbulence.stress)[computed]))
    heights, values = (2.0, 8.0), (0.5 * scale, 2.0 * scale)
    floored = solve(FLAT, turbulence=wind.Turbulence(inflow_tke=(heights, values)))
    z = np.broadcast_to(floored.z.astype(float)[:, None, None], computed.shape)
    t = np.clip(np.log(z / heights[0]) / np.log(heights[1] / heights[0]), 0, 1)
    expected = values[0] + t * (values[1] - values[0])
    got, local = half_trace(floored.turbulence.stress), half_trace(base.turbulence.stress)
    assert (got[computed] >= local[computed] * (1 - 1e-5)).all()
    active = computed & (expected > 1.01 * local)
    assert active.any()
    np.testing.assert_allclose(got[active], expected[active], rtol=1e-4)


@pytest.mark.parametrize("options, message", [
    (dict(mixing_length_bound=0.0), "mixing_length_bound"),
    (dict(mixing_length_bound=-1.0), "mixing_length_bound"),
    (dict(mixing_length_bound=float("inf")), "mixing_length_bound"),
    (dict(mixing_length_bound=True), "mixing_length_bound"),
    (dict(inflow_tke=-0.1), "inflow_tke"),
    (dict(inflow_tke=float("nan")), "inflow_tke"),
    (dict(inflow_tke=((1.0, 1.0), (0.1, 0.2))), "strictly increasing"),
    (dict(inflow_tke=((0.0, 1.0), (0.1, 0.2))), "positive"),
    (dict(inflow_tke=((1.0, 2.0), (0.1,))), "same length"),
    (dict(inflow_tke=((1.0, 2.0), (0.1, -0.2))), "nonnegative"),
    (dict(inflow_tke="profile"), "inflow_tke"),
])
def test_invalid_options(options, message):
    with pytest.raises(ValueError, match=message):
        wind.Turbulence(**options)


def test_round_trip_and_immutability():
    spec = wind.Turbulence(mixing_length_bound=36.0, inflow_tke=([2, 10, 40], [0.5, 0.7, 0.6]))
    assert spec.inflow_tke == ((2.0, 10.0, 40.0), (0.5, 0.7, 0.6))
    payload = spec.to_dict()
    assert payload == dict(schema_version=1, mixing_length="height", mixing_length_bound=36.0,
                           inflow_tke=[[2.0, 10.0, 40.0], [0.5, 0.7, 0.6]])
    assert wind.Turbulence.from_dict(json.loads(json.dumps(payload))) == spec
    assert wind.Turbulence(inflow_tke=0.4).to_dict()["inflow_tke"] == 0.4
    hash(spec)
