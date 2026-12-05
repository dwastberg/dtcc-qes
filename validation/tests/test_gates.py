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
