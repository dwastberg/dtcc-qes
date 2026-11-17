"""P0 of TRANSPORT_FIELD_PLAN.md: upwind fetch, the thermistor operator and the extra scores."""
from types import SimpleNamespace

import numpy as np
import pytest
from shapely.geometry import box

import run_full_validation as full
from aij import compare, metrics, tables

SQUARE = [box(-5.0, -5.0, 5.0, 5.0)]


def test_upwind_fetch_follows_the_wind_it_comes_from():
    points = np.array([[-20.0, 0.0], [0.0, 30.0], [-20.0, 40.0]])
    # 270°: wind from the west, so the upwind ray of a point runs toward -x.
    # 90°: from the east, the ray runs toward +x and meets the square's west face at x = -5.
    fetch = compare.upwind_fetch(points, [270.0, 90.0, 0.0, 180.0], SQUARE, limit=200.0)
    np.testing.assert_allclose(fetch[0], [200.0, 15.0, 200.0, 200.0])
    # From the south (180°) the point north of the square looks back toward -y and meets y = 5.
    np.testing.assert_allclose(fetch[1], [200.0, 200.0, 200.0, 25.0])
    assert (fetch[2] == 200.0).all()


def test_upwind_fetch_diagonal_and_cap():
    # From the south-west (225°) the ray of a point north-east of the square runs back to its corner (5, 5).
    fetch = compare.upwind_fetch(np.array([[20.0, 20.0]]), [225.0, 45.0], SQUARE, limit=100.0)
    assert fetch[0, 0] == pytest.approx(np.hypot(15.0, 15.0)) and fetch[0, 1] == 100.0
    assert compare.upwind_fetch(np.array([[20.0, 20.0]]), [225.0], SQUARE, limit=10.0)[0, 0] == 10.0


def test_fetch_classes():
    classes = compare.fetch_classes(np.array([[0.5, 10.0], [19.9, 40.0], [80.0, np.nan]]))
    assert classes.tolist() == [["fetch <10 m", "fetch 10-20 m"], ["fetch 10-20 m", "fetch 40-80 m"],
                                ["fetch >80 m", None]]


def test_slope_is_measured_on_simulated():
    m = np.array([0.1, 0.3, 0.5, 0.9])
    assert metrics.scores(m, m)["slope"] == pytest.approx(1.0)
    # A model with twice the measured contrast has slope 0.5: its spread is too large.
    assert metrics.scores(2 * m, m)["slope"] == pytest.approx(0.5)


def test_thermistor_operator_is_fitted_on_measurements_only():
    relation = compare.thermistor_operator()
    assert relation["count"] == 33
    assert relation["floor"] == pytest.approx(0.0667, abs=0.002)
    assert relation["r_rms"] > relation["r_vector"]
    np.testing.assert_allclose(compare.through_thermistor(np.array([0.0, 0.3]), 0.09), [0.3, np.hypot(0.3, 0.3)])


def _d_records(values):
    exp_t = tables.load_exp_t()
    out = {}
    for d, label in enumerate(exp_t.labels):
        probes = dict(ids=exp_t.ids.tolist(), K=values[:, d].tolist(), K_scalar=values[:, d].tolist(),
                      wall_distance=np.full(len(exp_t.ids), 6.0).tolist())
        out[("D", "-", label)] = dict(key=f"D{d}", probes=probes)
    return out


def test_case_d_scores_the_thermistor_three_ways_with_fetch():
    exp_t = tables.load_exp_t()
    floor = compare.thermistor_operator()["floor"]
    vector = np.sqrt(np.clip(np.nan_to_num(exp_t.values, nan=0.5) ** 2 - floor, 0.01, None))
    comparisons = {c.name: c for c in compare.case_d(_d_records(vector))}
    assert {"D-thermistor-K", "D-thermistor-K_operator", "D-thermistor-K_scalar"} <= set(comparisons)
    operator = comparisons["D-thermistor-K_operator"]
    np.testing.assert_allclose(operator.simulated, np.sqrt(vector ** 2 + floor))
    assert operator.scores()["hit_rate"] > comparisons["D-thermistor-K"].scores()["hit_rate"]
    for c in comparisons.values():
        fetch = c.covariates["fetch"]
        assert fetch.shape == c.measured.shape and np.isfinite(fetch).all() and (fetch > 0).all()
        assert set(np.unique(c.strata["fetch"])) <= set(compare.FETCH_CLASSES)


def test_reference_models():
    measured = np.array([[0.2, 0.4], [0.3, 0.5], [np.nan, 0.6]])
    refs = compare.reference_models(measured, no_building=0.75)
    assert set(refs) == {"no building", "best constant*", "probe mean*"}
    assert refs["no building"]["bias"] == pytest.approx(0.75 - np.nanmean(measured))
    # The best constant is chosen on the measurements (an oracle); it hits at least as often as any other.
    assert refs["best constant*"]["hit_rate"] >= refs["no building"]["hit_rate"]
    assert refs["probe mean*"]["count"] == 5


def _comparison(name, case, state, simulated, measured, fetch):
    return compare.Comparison(name, case, state, "thermistor", "K", ("a", "b"), np.array([270.0, 90.0]),
                              np.arange(len(measured)), simulated, measured,
                              dict(fetch=compare.fetch_classes(fetch)), [], covariates=dict(fetch=fetch))


def test_fetch_lines_and_held_out_block(monkeypatch):
    rng = np.random.default_rng(1)
    fetch = rng.uniform(1, 200, (40, 2))
    measured = 0.3 + 0.02 * np.log(fetch)
    simulated = 0.3 + 0.08 * np.log(fetch)  # rises too steeply with fetch, like dtcc-qes in Case E
    e = _comparison("E-before-thermistor-K", "E", "before", simulated, measured, fetch)
    comps = {1.0: {case: [] for case in full.CASES}}
    comps[1.0]["E"] = [e]
    text = "\n".join(full.fetch_lines(comps))
    assert "E before" in text and "R(log fetch, error) +" in text
    for name in compare.FETCH_CLASSES:
        assert name.replace("fetch ", "") in text
    monkeypatch.setattr(full, "_references", lambda case, by_case: {})
    table = "\n".join(full.score_table(comps))
    assert table.index("Development cases") < table.index("Held out")
    assert "slope" in table and "bias" in table


def test_d_map_and_fetch_figure(tmp_path):
    exp_t = tables.load_exp_t()
    values = np.where(np.isfinite(exp_t.values), exp_t.values, 0.3)
    by_name = {c.name: c for c in compare.case_d(_d_records(values))}
    assert full.plot_d_maps(by_name, 2.0, tmp_path / "d.png").stat().st_size > 0
    comps = {2.0: {case: [] for case in full.CASES}}
    comps[2.0]["D"] = list(by_name.values())
    assert full.plot_fetch(comps, tmp_path / "fetch.png").stat().st_size > 0
    assert "D thermistor |U|" in "\n".join(full.fetch_lines(comps))
