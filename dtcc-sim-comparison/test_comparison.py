"""Regression cases for coordinate registration, interpolation and direction masks."""

import csv
import json
from pathlib import Path
import runpy
import shutil
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from case import HEIGHTS, case_id, inlet_speed
from report import compare_plane, sample_qes, sample_sim, write_report
from solvers import qes_profile, run_qes


def test_matched_inflow():
    wind = dict(
        speed=5.0, direction=270.0, reference_height=10.0, roughness_length=0.5, wall_function_height=2.0
    )
    profile = qes_profile(dict(wind=wind, domain=[0, 0, 0, 1, 1, 80]))
    z = np.r_[np.arange(0.5, 80), HEIGHTS, 80.0]
    uv = profile.evaluate(z)
    np.testing.assert_allclose(uv[:, 0], inlet_speed(z, wind))
    np.testing.assert_allclose(uv[:, 1], 0, atol=1e-12)
    assert inlet_speed(10.0, wind) == 5.0


def test_empty_qes_domain(tmp_path):
    wind = dict(
        speed=5.0, direction=270.0, reference_height=10.0, roughness_length=0.5, wall_function_height=2.0
    )
    case = dict(
        crs="EPSG:3006", domain=[319845, 6397785, 0, 319865, 6397805, 20], buildings=[], wind=wind
    )
    run_qes(case, tmp_path)
    with np.load(tmp_path / "qes.npz") as volume:
        uv = sample_qes(volume, [319855.0], [6397795.0], HEIGHTS)[:, 0, 0]
        # The target between layer centres uses a linear velocity interpolant.
        expected = np.interp(HEIGHTS, volume["z"], inlet_speed(volume["z"], wind))
    np.testing.assert_allclose(uv[:, 0], expected, atol=1e-5)
    np.testing.assert_allclose(uv[:, 1], 0.0, atol=1e-5)


def test_qes_positive_weight_solid():
    z, y, x = np.indices((2, 2, 3))
    uvw = np.stack((2 * x + y + z, y - z, 10 * z), axis=-1).astype(float)
    fluid = np.ones_like(x, dtype=bool)
    fluid[:, :, 2] = False
    volume = dict(
        z=np.arange(2) + 0.5, y=np.arange(2) + 100.0, x=np.arange(3) + 250.0, velocity=uvw, fluid=fluid
    )
    sampled = sample_qes(volume, [250.5, 251.0, 251.25, 253.0], [100.5], [1.0])[0, 0]
    np.testing.assert_allclose(sampled[:2], [[2.0, 0.0], [3.0, 0.0]])
    assert np.isnan(sampled[2:]).all()


def test_sim_interpolates_in_original_tets_only():
    # The gap between these two fluid cells is inside the vertex convex hull.
    origin = [319845.0, 6397785.0, 51.0]
    local = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    local = np.concatenate((local, local + [2, 0, 0]))
    x, y, z = local.T
    volume = dict(
        vertices=local + origin,
        cells=[[0, 1, 2, 3], [4, 5, 6, 7]],
        velocity=np.column_stack((2 * x + y + z, x - y, z)),
    )
    sampled = sample_sim(
        volume, origin[0] + np.array([0.25, 1.25, 2.25]), np.array([origin[1] + 0.125]), [0.5], origin[2]
    )[0, 0]
    np.testing.assert_allclose(sampled[[0, 2]], [[1.125, 0.125], [5.125, 2.125]])
    assert np.isnan(sampled[1]).all()


def test_direction_wrap_and_coverage():
    def uv(angle, speed):
        theta = np.radians(angle)
        return [-speed * np.sin(theta), -speed * np.cos(theta)]

    q = np.array([uv(359, 2), uv(20, 0.1), uv(90, 2), [np.nan, np.nan], [np.nan, np.nan]])
    s = np.array([uv(1, 3), uv(180, 1), [np.nan, np.nan], uv(90, 2), [np.nan, np.nan]])
    delta, angle, coverage, summary = compare_plane(q, s, 0.5, 4.0)
    np.testing.assert_allclose(delta[:2], [-1.0, -0.9])
    np.testing.assert_array_equal(coverage, [3, 3, 1, 2, 0])
    assert angle[0] == pytest.approx(-2.0)
    assert np.isnan(angle[1:]).all()
    assert summary["shared_area_m2"] == 8.0
    assert summary["direction_fraction_of_shared"] == 0.5


def test_portable_export_and_offline_report(tmp_path, monkeypatch):
    from dtcc_core import datasets

    case = dict(
        crs="EPSG:3006",
        roi=[100, 101, 102, 103],
        domain=[100, 101, 0, 102, 103, 20],
        buildings=[],
        wind=dict(
            speed=5.0,
            direction=270.0,
            reference_height=10.0,
            roughness_length=0.5,
            wall_function_height=2.0,
        ),
    )
    axes = [np.array([0.5, 19.5]), np.array([101.0, 103.0]), np.array([100.0, 102.0])]
    z, y, x = np.meshgrid(*axes, indexing="ij")
    uvw = np.stack((x - 99, y - 101 + z, 2 * z), axis=-1)
    np.savez(
        tmp_path / "qes.npz",
        case_id=case_id(case),
        z=axes[0],
        y=axes[1],
        x=axes[2],
        velocity=uvw,
        fluid=np.ones(x.shape, dtype=bool),
    )
    vertices = np.array([[100, 101, 0], [102, 101, 0], [100, 103, 0], [100, 101, 20]])
    x, y, z = vertices.T
    velocity = SimpleNamespace(
        name="velocity",
        association="vertex",
        dim=3,
        values=np.column_stack((x - 99, y - 101 + z, 2 * z)),
    )
    mesh = SimpleNamespace(
        vertices=vertices,
        cells=np.array([[0, 1, 2, 3]]),
        boundary_faces=np.array([[0, 1, 2]]),
        boundary_markers=np.array([-1]),
        fields=[velocity],
    )
    monkeypatch.setattr(datasets.city_volume_mesh, "build_from_city", lambda city, **options: mesh)
    monkeypatch.setitem(
        sys.modules,
        "dtcc_sim",
        SimpleNamespace(
            NavierStokesParameters=SimpleNamespace,
            NavierStokesSolver=lambda **options: SimpleNamespace(simulate=lambda: mesh),
        ),
    )
    script = Path(shutil.copy(Path(__file__).with_name("export_dtcc_sim.py"), tmp_path))
    (tmp_path / "case.json").write_text(json.dumps(case))
    monkeypatch.setattr(sys, "argv", [str(script)])
    runpy.run_path(str(script), run_name="__main__")
    write_report(case, tmp_path, HEIGHTS, 0.5, 0.5)
    with (tmp_path / "summary.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert [float(row["height_m"]) for row in rows] == list(HEIGHTS)
    assert all(0 < float(row["shared_fraction"]) < 1 for row in rows)
    assert (tmp_path / "planes.pdf").read_bytes().startswith(b"%PDF")
    with np.load(tmp_path / "planes.npz") as planes:
        shared = planes["coverage"] == 3
        np.testing.assert_allclose(planes["delta_speed"][shared], 0, atol=1e-12)
        np.testing.assert_allclose(planes["delta_direction_deg"][shared], 0, atol=1e-12)
    with pytest.raises(ValueError, match="different case"):
        write_report({**case, "crs": "changed"}, tmp_path, HEIGHTS, 1.0, 0.5)
