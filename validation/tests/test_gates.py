"""The revised acceptance gates (aij/gates.py) on synthetic comparisons."""
import numpy as np
import pytest

from aij import compare, gates


def comparison(simulated, measured, instrument="thermistor", quantity="K", name="X-thermistor-K"):
    simulated, measured = np.asarray(simulated, float), np.asarray(measured, float)
    points, directions = measured.shape
    return compare.Comparison(name, "X", "-", instrument, quantity, tuple(f"d{i}" for i in range(directions)),
                              np.arange(directions, dtype=float), np.arange(points), simulated, measured)


@pytest.fixture
def measured():
    rng = np.random.default_rng(0)
    return rng.uniform(0.2, 1.0, (300, 3))


def test_identical_arms_show_no_change(measured):
    base = comparison(measured * 0.9, measured)
    changes = gates.paired_changes(base, comparison(measured * 0.9, measured))
    assert all(c.point == 0 and not c.harm for c in changes.values())


def test_a_large_real_bias_is_harm(measured):
    base = comparison(measured, measured)
    worse = comparison(measured + 0.1, measured)
    assert gates.paired_changes(base, worse)["abs_bias"].harm


def test_a_change_below_the_margin_is_not_harm(measured):
    rng = np.random.default_rng(1)
    base = comparison(measured * (1 + rng.normal(0, .1, measured.shape)), measured)
    slightly = comparison(base.simulated + 0.01, measured)  # 0.01 is half the |bias| margin
    assert not gates.paired_changes(base, slightly)["abs_bias"].harm


def test_a_small_sample_is_not_resolvable():
    rng = np.random.default_rng(2)
    m = rng.uniform(0.2, 1.0, (8, 1))
    base = comparison(m * rng.uniform(0.5, 1.5, m.shape), m)
    other = comparison(m * rng.uniform(0.5, 1.5, m.shape), m)
    changes = gates.paired_changes(base, other)
    assert not changes["q"].resolvable and not changes["q"].harm


def test_the_windy_tail_counts_underprediction_only(measured):
    base = comparison(measured * 1.3, measured)  # windy points over-predicted
    closer = comparison(measured * 1.1, measured)  # still over: an improvement, not a harm
    slower = comparison(measured * 0.7, measured)  # now 30 % too slow at the windiest points
    assert not gates.paired_changes(base, closer, ("tail_bias",))["tail_bias"].harm
    assert gates.paired_changes(base, slower, ("tail_bias", "slow_share"))["tail_bias"].harm


def test_benefit_needs_q_above_zero(measured):
    rng = np.random.default_rng(3)
    base = comparison(measured * (1 + rng.normal(0, .4, measured.shape)), measured)
    better = comparison(measured * (1 + rng.normal(0, .1, measured.shape)), measured)
    assert gates.benefit([(base, better)])["passes"]
    assert not gates.benefit([(better, base)])["passes"]


def test_instrument_view_reads_thermistor_rows_only(monkeypatch, measured):
    monkeypatch.setattr(compare, "thermistor_operator", lambda: dict(floor=0.0625))
    thermistor = gates.instrument_view(comparison(np.zeros_like(measured), measured))
    assert np.allclose(thermistor.simulated, 0.25) and thermistor.name.endswith("_instrument")
    vector = comparison(np.zeros_like(measured), measured, instrument="split_fibre", name="X-split_fibre")
    assert gates.instrument_view(vector) is vector


def test_operator_check_flags_a_verdict_made_by_the_floor(monkeypatch):
    monkeypatch.setattr(compare, "thermistor_operator", lambda: dict(floor=0.0625))
    # Sheltered probes: low measured readings, near the floor's own reading sqrt(0.0625) = 0.25.
    measured = np.random.default_rng(5).uniform(0.2, 0.32, (300, 3))
    # Control: zero mean speed (all hits through the floor), too little turbulence (misses on sqrt(|U|^2 + 2k)).
    base = {"D-thermistor-K": comparison(np.zeros_like(measured), measured, name="D-thermistor-K"),
            "D-thermistor-K_scalar": comparison(0.5 * measured, measured, quantity="K_scalar", name="D-thermistor-K_scalar")}
    # Candidate: the measured readings exactly, as mean speed and as sqrt(|U|^2 + 2k).
    candidate = {"D-thermistor-K": comparison(measured, measured, name="D-thermistor-K"),
                 "D-thermistor-K_scalar": comparison(measured, measured, quantity="K_scalar", name="D-thermistor-K_scalar")}
    check = gates.operator_check(base, candidate, ["D-thermistor-K"], resamples=200)
    assert ("D-thermistor-K", "q") in [(name, score) for name, score, _, _ in check.flips]
    assert not check.benefit["floor"]["passes"] and check.benefit["turbulence"]["passes"]
    assert check.dependent
    same = gates.operator_check(base, base, ["D-thermistor-K"], resamples=200)
    assert not same.flips and not same.dependent


def test_operator_check_needs_the_turbulence_row(measured):
    rows = {"D-thermistor-K": comparison(measured, measured, name="D-thermistor-K")}
    with pytest.raises(ValueError):
        gates.operator_check(rows, rows, [])


def test_bias_is_judged_per_direction(measured):
    """Fixing an over-prediction in one direction that cancelled an under-prediction in another lowers |bias|
    per direction and raises the pooled |bias|: the per-direction view gates, the pooled view is referred."""
    offsets = np.array([+0.15, 0.0, -0.15])
    base = comparison(measured + offsets, measured)
    fixed = comparison(measured + np.array([0.0, 0.0, -0.15]), measured)
    changes = gates.paired_changes(base, fixed, ("abs_bias", "pooled_abs_bias"))
    assert changes["abs_bias"].point == pytest.approx(-0.05, abs=1e-9) and not changes["abs_bias"].harm
    assert changes["pooled_abs_bias"].point == pytest.approx(0.05, abs=1e-9) and changes["pooled_abs_bias"].harm
    check = gates.bias_view_check([("X", base, fixed)])
    assert check.dependent and check.flips[0][0] == "X"
    assert not gates.bias_view_check([("X", base, base)]).dependent


def test_bias_per_direction_equals_pooled_with_one_direction(measured):
    base = comparison(measured[:, :1], measured[:, :1])
    worse = comparison(measured[:, :1] + 0.1, measured[:, :1])
    changes = gates.paired_changes(base, worse, ("abs_bias", "pooled_abs_bias"))
    assert changes["abs_bias"].point == pytest.approx(changes["pooled_abs_bias"].point)
    assert changes["abs_bias"].harm and changes["pooled_abs_bias"].harm
