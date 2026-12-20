"""Offline checks for the disposable circulation study."""

import os
from pathlib import Path
import shutil

import numpy as np
import pytest

import mass_vortex
import vortex_check


def test_native_instrumentation_is_isolated(tmp_path):
    source = Path(__file__).resolve().parents[1] / "src/qes_core"
    for rel in ("winds/StreetCanyon.cpp", "winds/WINDSGeneralData.h", "dtcc/wind_runner.cpp"):
        path = tmp_path / rel
        path.parent.mkdir(exist_ok=True)
        shutil.copyfile(source / rel, path)
    mass_vortex.prepare_copy(tmp_path)
    street = (tmp_path / "winds/StreetCanyon.cpp").read_text()
    assert street.count("collect(icell_face") == 2
    assert street.index("cross_vel_mag = 0.f;") < street.index("const float cross_u =")
    runner = (tmp_path / "dtcc/wind_runner.cpp").read_text()
    assert runner.index("data.applyParametrizations(") < runner.index("apply_curl(")
    assert runner.index("apply_curl(") < runner.index('frame("projection",')
    assert (tmp_path / "dtcc/experimental_curl.h").is_file()


def test_closed_loop_and_missing_face():
    # Two stacked cells on each side of an interior vertical face.
    delta = np.zeros((2, 2, 3, 2))
    delta[0, :, 0, 1] = delta[1, :, 0, 0] = [-1, 1]
    delta[:, 0, 2, 1] = delta[:, 1, 2, 0] = [1, -1]
    assert mass_vortex.check_increment(delta) == (0, 0)
    delta[0, 1, 2, 0] = 0
    with pytest.raises(AssertionError):
        mass_vortex.check_increment(delta)


def test_select_isolates_profiles_and_audit(monkeypatch, tmp_path):
    for name in ("GAP_VORTEX_PROFILE", "GAP_VORTEX_SCALE", "GAP_SIGNED_ALONG", "QES_CURL", "QES_SKEW"):
        monkeypatch.setenv(name, "prior")
    file = tmp_path / "balance"
    monkeypatch.setenv("QES_CURL_AUDIT", str(file))
    vortex_check.select("signed", "skew25")
    assert os.environ["QES_CURL"] == "0.25"
    assert os.environ["QES_SKEW"] == os.environ["GAP_SIGNED_ALONG"] == "1"
    assert "GAP_VORTEX_SCALE" not in os.environ
    file.write_text("1 4 0 0 0.1 0.2")
    assert vortex_check.audit()["peak_w"] == 0.2
    with pytest.raises(FileNotFoundError):
        vortex_check.audit()
    vortex_check.select("original", "loop50")
    assert os.environ["QES_CURL"] == "0.5"
    assert "QES_SKEW" not in os.environ and "GAP_SIGNED_ALONG" not in os.environ
    vortex_check.select("signed", "off")
    assert os.environ["QES_CURL"] == "0"
    vortex_check.select("original", 1.0)
    assert "QES_CURL" not in os.environ
    assert vortex_check.audit() == {}
