"""Full-matrix coverage and Case C reporting, without reference spreadsheets."""
from collections import Counter
from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pytest

import run_full_validation as full
import wake_blend_comparison as blend
from aij import compare
from aij.conventions import C_STATES


@pytest.mark.parametrize("fast,counts", [
    (False, {"A": 2, "B": 2, "C": 18, "D": 6, "E": 64}),
    (True, {"A": 1, "B": 1, "C": 9, "D": 3, "E": 8}),
])
def test_every_case_and_c_height_direction_is_selected(fast, counts):
    resolutions = full.FAST_RESOLUTIONS if fast else full.RESOLUTIONS
    specs = [spec for r in resolutions for spec in full.specs(r, fast)]
    assert Counter(s.case for s in specs) == counts
    assert len({s.key for s in specs}) == sum(counts.values())
    for r in resolutions:
        c = [s for s in specs if s.case == "C" and s.resolution == r]
        assert {(s.state, s.label) for s in c} == {
            (state, label) for state in C_STATES for label in ("0 deg.", "22.5 deg.", "45 deg.")}


@pytest.mark.parametrize("fast,count", [(True, 22), (False, 92)])
def test_wake_blend_keys_and_resolved_settings(fast, count):
    spacings = full.FAST_RESOLUTIONS if fast else full.RESOLUTIONS
    defaults = [s for r in spacings for s in full.specs(r, fast)]
    keys = set()
    for c in (0, .036, .072, .144, .2):
        specs = [s for r in spacings for s in full.specs(r, fast, wake_blend=c)]
        group = {s.key for s in specs}
        assert len(group) == count and keys.isdisjoint(group)
        assert all(s.parameterization_spec().wake == 2 and s.parameterization_spec().wake_blend == c
                   and s.turbulence for s in specs)
        if c == 0:
            assert specs == defaults
        keys.update(group)


def test_wake_blend_list_and_cli_validation(capsys):
    full.main(["--list", "--fast", "--wake-blend", "0.072"])
    listing = capsys.readouterr().out
    assert listing.count("wake=2 wake_blend=0.072 turbulence=on") == 22
    for c in ("nan", "inf", "0.51", "-0.01", "abc"):
        with pytest.raises(SystemExit) as error:
            full.main(["--list", "--wake-blend", c])
        assert error.value.code == 2


@pytest.mark.parametrize("bad", ["wake_flag", "wake", "wake_blend", "nested_wake_blend", "key", "spec",
                                 "fingerprint", "turbulence", "missing_record"])
def test_validation_rejects_misidentified_records(bad):
    spec = full.campaigns.ab_baseline(4., parameterizations={"wake_blend": .072})[0]
    model = dict(wake_flag=2, wake_blend=.072, parameterizations=dict(wake=2, wake_blend=.072))
    record = dict(key=spec.key, spec=spec.to_dict(), fingerprint="current", provenance=dict(model=model),
                  probes=dict(k=[1.]))
    full.verify_record(record, spec, "current")
    if bad in ("key", "spec", "fingerprint"):
        record[bad] = "other"
    elif bad == "wake":
        model["parameterizations"]["wake"] = 3
    elif bad == "nested_wake_blend":
        model["parameterizations"]["wake_blend"] = 0.
    elif bad == "turbulence":
        del record["probes"]["k"]
    elif bad == "missing_record":
        record = None
    else:
        model[bad] = 0.
    with pytest.raises(ValueError):
        full.verify_record(record, spec, "current")


def test_blend_pairing_rejects_different_ids_directions_and_finite_positions():
    baseline = SimpleNamespace(labels=("W",), name="D-K", directions=np.array([270.]), ids=np.arange(3),
                               measured=np.ones((3, 1)), simulated=np.array([[1.], [np.nan], [.5]]))
    assert blend.matched(baseline, deepcopy(baseline)).sum() == 2
    for field, value in (("ids", np.array([1, 2, 3])), ("labels", ("E",)),
                         ("directions", np.array([90.])), ("simulated", np.array([[np.nan], [1.], [.5]]))):
        candidate = deepcopy(baseline)
        setattr(candidate, field, value)
        with pytest.raises(ValueError, match="Unmatched|coverage"):
            blend.matched(baseline, candidate)


def test_boolean_metadata_cannot_identify_the_zero_control():
    spec = full.campaigns.ab_baseline(4.)[0]
    model = dict(wake_flag=2, wake_blend=False, parameterizations=dict(wake=2, wake_blend=0.))
    record = dict(key=spec.key, spec=spec.to_dict(), fingerprint="current",
                  provenance=dict(model=model), probes=dict(k=[1.]))
    with pytest.raises(ValueError, match="wake_blend"):
        full.verify_record(record, spec, "current")


def test_blend_score_limits_use_bias_magnitude_and_distance_from_unit_slope():
    base = dict(hit_rate=.5, r=.5, fac2=.5, bias=-.21, fb=.21, slope=.79)
    at_limit = dict(hit_rate=.49, r=.49, fac2=.49, bias=.22, fb=-.22, slope=1.22)
    assert blend.score_losses(base, at_limit, blend.SCORE_KEYS) == []
    worse = dict(hit_rate=.489, r=.489, fac2=.489, bias=.221, fb=-.221, slope=1.221)
    assert blend.score_losses(base, worse, blend.SCORE_KEYS) == list(blend.TITLES.values())


def test_blend_tail_uses_measured_decile_including_ties():
    measured = np.array([1.] * 8 + [2.] * 2)
    simulated = np.array([3.] * 8 + [1., 2.])
    row = SimpleNamespace(measured=measured, simulated=simulated)
    assert blend.tail(row, np.ones(10, bool)) == (2, -.25, .5)


@pytest.fixture
def case_c_data(monkeypatch):
    data = SimpleNamespace(ids=np.array([11, 22, 33]), xyz=np.array([[-30, -25, 2], [0, 15, 2], [25, 30, 2]]),
                           labels=("0 deg.", "22.5 deg.", "45 deg."), directions=np.array([270, 292.5, 315]),
                           values=np.array([[.1, .3, .7], [.4, .8, 1.2], [1.1, .5, .9]]))
    monkeypatch.setattr(full.tables, "load_results_c", lambda state: data)
    records = {}
    for state in C_STATES:
        for j, label in enumerate(data.labels):
            # Store rows out of workbook order, as an independent pairing check.
            order = [2, 0, 1]
            records[("C", state, label)] = dict(key=f"{state}-{j}", probes=dict(
                ids=data.ids[order].tolist(), xyz=data.xyz[order].tolist(),
                K=data.values[order, j].tolist(), K_scalar=(data.values[order, j] + .1).tolist()))
    return data, records


def test_case_c_pairing_scores_and_reporting_cover_all_states(case_c_data, tmp_path, monkeypatch):
    monkeypatch.setattr(full, "CASES", ("C",))
    data, records = case_c_data
    comparisons = compare.case_c(records)
    assert len(comparisons) == 6
    for c in comparisons:
        assert c.scores()["count"] == 9
        if c.quantity == "K":
            np.testing.assert_array_equal(c.simulated, data.values)
            assert c.scores()["hit_rate"] == 1
    comps = {2.: {case: comparisons if case == "C" else [] for case in full.CASES}}
    # The tiny manufactured location strata can have undefined correlations.
    with np.errstate(invalid="ignore", divide="ignore"):
        locations = full.location_scores(comps)
    assert sum(s["count"] for s in locations["C"][2.]["state"].values()) == 27
    with np.errstate(invalid="ignore", divide="ignore"):
        summary = "\n".join(full.score_table(comps) + full.weakest_lines(locations, 2.))
    assert all(state in summary for state in C_STATES)
    assert "RMS speed proxy" in summary and "mean scalar speed" in summary
    monkeypatch.setattr(full.case_c, "build_case_c", lambda state: SimpleNamespace(city=None))
    monkeypatch.setattr(full.cityutil, "footprints", lambda city: [])
    path = full.plot_c_maps(comparisons, 2., tmp_path / "case_c.png")
    assert path.stat().st_size > 0


def test_case_c_missing_directions_and_invalid_probes_reduce_coverage(case_c_data):
    _, records = case_c_data
    records = deepcopy(records)
    del records[("C", "0H", "22.5 deg.")]
    records[("C", "0H", "0 deg.")]["probes"]["K"][0] = None
    c = next(c for c in compare.case_c(records) if c.state == "0H" and c.quantity == "K")
    assert c.scores()["count"] == 5
    assert np.isnan(c.simulated[:, 1]).all()
    assert c.records[1] is None
    assert compare.case_c({}) == []


@pytest.mark.parametrize("problem", ["duplicate", "missing", "coordinates"])
def test_case_c_rejects_misaligned_measurements(case_c_data, problem):
    _, records = case_c_data
    records = deepcopy(records)
    probes = records[("C", "0H", "0 deg.")]["probes"]
    if problem == "duplicate":
        probes["ids"][0] = probes["ids"][1]
    elif problem == "missing":
        probes["ids"][0] = 999
    else:
        probes["xyz"][0][0] += 1
    with pytest.raises(ValueError, match="IDs|coordinates"):
        compare.case_c(records)
