"""Offline checks of the dtcc-sim reference campaign: cases, mirroring, scoring and verdicts."""

import json
import runpy
import sys

import numpy as np
import pytest

import reference_cases as rc
import reference_check as check
from case import ROOT, case_id


def flow(angle_deg, speed=2.0):
    theta = np.radians(angle_deg)
    return np.array([speed * np.cos(theta), speed * np.sin(theta), 0.0])


def test_obliquity_follows_the_along_street_component():
    for direction in (225.0, 270.0, 292.5):
        toward = np.radians((direction + 180) % 360)
        along = np.dot([np.sin(toward), np.cos(toward)], rc.DEMO_TANGENT)
        assert np.sign(rc.obliquity(direction)) == np.sign(along)
    assert rc.obliquity(270.0) == pytest.approx(-18.43, abs=0.01)
    assert rc.obliquity(225.0) == pytest.approx(26.57, abs=0.01)
    assert rc.obliquity(292.5) == pytest.approx(-40.93, abs=0.01)


def test_street_case_is_symmetric_and_mirrored_winds_differ():
    plus, minus = rc.street_case(30), rc.street_case(-30)
    assert plus["wind"]["direction"] == 240.0 and minus["wind"]["direction"] == 300.0
    assert plus["buildings"] == minus["buildings"] and case_id(plus) != case_id(minus)
    lay = check.layout(plus)
    np.testing.assert_allclose(lay["y"] + lay["y"][::-1], 2 * rc.STREET_CENTRE_Y)
    gap = lay["regions"]["gap"]
    assert gap.any() and not (gap & ~lay["regions"]["all"]).any()
    assert check.role(plus, "north_end") == "downstream" and check.role(minus, "north_end") == "upstream"


def test_demo_270_keeps_the_saved_case_identity():
    base = json.loads((ROOT / "output" / "case.json").read_text())
    assert case_id(rc.demo_case(base, 270.0)) == case_id(base)
    assert rc.demo_case(base, 235.0)["wind"]["direction"] == 235.0
    assert base["wind"]["direction"] == 270.0


def test_dry_run_writes_every_case(tmp_path, monkeypatch):
    base = json.loads((ROOT / "output" / "case.json").read_text())
    (tmp_path / "case.json").write_text(json.dumps(base))
    script = str(ROOT / "run_reference.py")
    monkeypatch.setattr(sys, "argv", [script, "--case", str(tmp_path / "case.json"), "--dry-run"])
    runpy.run_path(script, run_name="__main__")
    written = sorted(p.name for p in (tmp_path / "reference").iterdir())
    assert written == sorted({name for name, *_ in rc.runs()})
    saved = json.loads((tmp_path / "reference" / "street+30" / "case.json").read_text())
    assert saved == rc.street_case(30)


def test_mirror_maps_minus_theta_onto_plus_theta():
    lay = check.layout(rc.street_case(30))
    c = rc.STREET_CENTRE_Y

    def field(y_values, x_values):
        # No symmetry in y, so only the correct reflection matches.
        yy, xx = np.meshgrid(y_values, x_values, indexing="ij")
        uvw = np.stack((np.cos(xx / 7) + yy / 50, 0.3 * yy + np.sin(xx / 5), np.exp(-yy / 90)), axis=-1)
        return np.stack([uvw, 2 * uvw])

    plus = field(lay["y"], lay["x"])
    minus = field(2 * c - lay["y"], lay["x"]) * [1, -1, 1]  # the same flow seen in the mirror
    np.testing.assert_allclose(check.mirror(minus), plus, atol=1e-12)
    assert not np.allclose(check.mirror(plus), plus)


def test_score_counts_reversals_and_component_signs():
    n = 40
    s = np.tile(flow(80), (n, 1))  # mostly northward, positive along
    q = np.tile(flow(80), (n, 1))
    q[:10] = flow(-100)  # ten reversed vectors
    keep = np.ones(n, bool)
    row = check.score(q, s, keep, keep, np.array([0.0, 1.0]), np.array([1.0, 0.0]))
    assert row["reversed_pct"] == pytest.approx(25.0)
    assert row["along_agree_pct"] == pytest.approx(75.0)
    assert row["cross_agree_pct"] == pytest.approx(75.0)
    assert row["median_deg"] == pytest.approx(0.0, abs=1e-9)
    assert row["w_n"] == 0 and "w_agree_pct" not in row
    few = check.score(q[:5], s[:5], keep[:5], keep[:5], np.array([0.0, 1.0]), np.array([1.0, 0.0]))
    assert "median_deg" not in few


def test_noise_and_usable_thresholds():
    stable = dict(median_deg=8.0, along_n=100, along_agree_pct=92.0)
    shaky = dict(median_deg=8.0, along_n=100, along_agree_pct=70.0)
    assert check.usable(stable) and not check.usable(shaky)
    assert not check.usable(dict(median_deg=20.0))
    assert check.noise([stable, shaky], "along_agree_pct") == pytest.approx(30.0)
    assert check.noise([stable], "median_deg") == 8.0


def test_analyse_marks_only_mesh_robust_gains(tmp_path, monkeypatch):
    """Synthetic street: the signed arm points like dtcc-sim on both meshes, the original arm does not."""
    case = rc.street_case(30)
    lay = check.layout(case)
    shape = (len(lay["heights"]), len(lay["y"]), len(lay["x"]))
    reference = np.broadcast_to(flow(70), (*shape, 3)).copy()
    finer = reference.copy()
    finer[..., :2] = np.broadcast_to(flow(72)[:2], (*shape, 2))  # 2° mesh change
    signed = np.broadcast_to(flow(75), (*shape, 3)).copy()
    original = np.broadcast_to(flow(-110), (*shape, 3)).copy()
    folder = tmp_path / "street+30"
    folder.mkdir()
    planes = {f"plane_{name}": original for name in ("original_100", "original_skew25-1x", "original_off")}
    planes.update({f"plane_{name}": signed for name in ("signed_100", "signed_skew25-1x", "signed_off")})
    identity = dict(case_id=case_id(case), grid=check.grid_hash(lay), variants=[])
    np.savez(folder / "qes.npz", identity=json.dumps(identity), audits="{}", **planes)

    def fake_samples(path, c, layout_):
        return {6.25: dict(plane=reference), 4.4: dict(plane=finer)} if path == folder else {}

    monkeypatch.setattr(check, "sim_samples", fake_samples)
    monkeypatch.setattr(check, "cases", lambda base: {"street+30": case})
    check.analyse(type("Args", (), dict(reference=tmp_path))())
    rows = list(__import__("csv").DictReader((tmp_path / "verdicts.csv").open()))
    sign = [r for r in rows if r["candidate"] == "signed_100" and r["baseline"] == "original_100"
            and r["region"] == "gap" and r["metric"] in ("median_deg", "along_agree_pct")]
    assert sign and all(r["outcome"] == "better" for r in sign)
    same = [r for r in rows if r["candidate"] == "signed_skew25-1x" and r["baseline"] == "signed_off"]
    assert same and all(r["outcome"] == "unresolved" for r in same)
    checks = list(__import__("csv").DictReader((tmp_path / "reference-checks.csv").open()))
    assert all(r["usable"] == "True" for r in checks if r["region"] == "gap")
    assert (tmp_path / "summary.md").read_text().startswith("# dtcc-sim reference check")


def test_reversal_height_interpolates_the_first_sign_change():
    rows = [dict(case="street+0", mesh="", model="m", y=120.5, z=z, cross=c)
            for z, c in ((0.5, -1.0), (8.0, -0.2), (10.0, 0.6), (14.0, 1.0))]
    rows += [dict(case="street+0", mesh="", model="flat", y=120.5, z=z, cross=-1.0) for z in (0.5, 8.0)]
    found = {r["model"]: r for r in check.reversal_heights(rows)}
    assert found["m"]["reversal_m"] == pytest.approx(8.5)
    assert found["m"]["reversal_over_H"] == pytest.approx(8.5 / 16)
    assert np.isnan(found["flat"]["reversal_m"])


def test_retry_raises_the_linear_cap_only_after_that_failure(tmp_path):
    import run_reference

    calls = []

    def export(case, directory, size, petsc_options=None):
        calls.append(petsc_options)
        if petsc_options is None:
            raise RuntimeError(
                "Stationary flow solve failed: {'snes_reason': -3, 'nonlinear_iterations': 0, "
                "'linear_iterations': 500, 'linear_reason': -3}"
            )

    assert run_reference.solve({}, tmp_path, 6.25, export) == run_reference.RETRY_OPTIONS
    assert calls == [None, run_reference.RETRY_OPTIONS]

    def other(case, directory, size, petsc_options=None):
        raise RuntimeError("Generated mesh extents differ from the shared domain.")

    with pytest.raises(RuntimeError, match="extents"):
        run_reference.solve({}, tmp_path, 6.25, other)
    assert run_reference.solve({}, tmp_path, 6.25, lambda *a, **k: None) is None
