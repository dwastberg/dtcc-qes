"""Offline checks for the experimental height profiles."""

import os

import numpy as np
import pytest

from height_vortex import face_factors, taper
from vortex_check import select


@pytest.mark.parametrize(
    "name,mean", [("linear", 0.5), ("shelf", 0.5), ("early", 0.3), ("half-linear", 0.25)]
)
def test_retention(name, mean):
    eta = np.linspace(0, 1, 1001)
    f = taper(name, eta)
    assert np.all(np.diff(f) <= 0)
    assert np.all((0 <= f) & (f <= 1))
    assert f[-1] == 0
    np.testing.assert_allclose(np.trapezoid(f, eta), mean, atol=1e-10)


def test_staggered_face_heights():
    events = np.zeros((2, 16))
    events[0, 6] = 17
    trace = dict(
        cell_coordinates=np.array([[0, 0, 4.5]]),
        canyon_values=events,
        canyon_events=["qualified", "write_u"],
    )
    np.testing.assert_allclose(
        face_factors("linear", trace), [[11.5 / 16, 11.5 / 16, 1, 1, 12 / 16, 11 / 16]]
    )


def test_switches_do_not_leak_into_control(monkeypatch):
    for key in ("GAP_VORTEX_PROFILE", "GAP_SIGNED_ALONG", "GAP_VORTEX_SCALE"):
        monkeypatch.setenv(key, "prior")
    select("signed", "half-linear")
    assert os.environ["GAP_SIGNED_ALONG"] == "1"
    assert os.environ["GAP_VORTEX_PROFILE"] == "linear"
    assert float(os.environ["GAP_VORTEX_SCALE"]) == 0.5
    select("original", "shelf")
    assert "GAP_SIGNED_ALONG" not in os.environ
    assert "GAP_VORTEX_SCALE" not in os.environ
    select("original", 1.0)
    assert "GAP_VORTEX_PROFILE" not in os.environ
    assert float(os.environ["GAP_VORTEX_SCALE"]) == 1
