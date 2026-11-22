"""P1a selection and independent speed normalisation, without stored runs."""
from types import SimpleNamespace

import numpy as np
import pytest
from shapely.geometry import box

from aij import turbulence_check as check


def test_approach_selection_and_normalisation(monkeypatch):
    # West of the building is undisturbed for wind from the west; east has a
    # building on its upwind ray even beyond the 25 m wall exclusion.
    x = np.array([-60., -30., -29., 30., 60.])
    arrays = dict(x=x, y=np.array([0., 50.]), valid=np.ones((2, 5), bool),
                  k=np.arange(1., 11.).reshape(2, 5), reference_speed=4., sampled_height=2.)
    arrays['valid'][1, 0] = False
    arrays['k'][1, 1] = np.nan
    arrays['k'][1, 2] = -1.
    # At z=2 geometric midpoint, log-height interpolation gives k=3 (linear
    # height would give 7/3). The table reference differs from the run's.
    table = SimpleNamespace(heights=np.array([1., 4.]), k=np.array([1., 5.]))
    monkeypatch.setattr(check.inflow, 'measured_profile', lambda t, d: object())
    monkeypatch.setattr(check.inflow, 'reference_speed', lambda profile: 2.)
    ratio = check.approach_ratios(arrays, [box(-5, -5, 5, 5)], 270., table)
    # -30 is exactly 25 m away; -29 is excluded. The y=50 row misses the
    # building, but its first three entries have invalid turbulence/support.
    np.testing.assert_allclose(ratio, np.array([1., 2., 9., 10.]) / 12.)
    # Reversing the wind selects the east side instead of the west side.
    reverse = check.approach_ratios(arrays, [box(-5, -5, 5, 5)], 90., table)
    np.testing.assert_allclose(reverse, np.array([4., 5., 9., 10.]) / 12.)
    arrays['sampled_height'] = 3.
    with pytest.raises(ValueError, match='2 m plane'):
        check.approach_ratios(arrays, [], 270., table)


def test_report_pools_cells_across_directions_and_keeps_states_separate(tmp_path, monkeypatch):
    table = object()
    monkeypatch.setattr(check.tables, 'load_inflow_d', lambda: table)
    monkeypatch.setattr(check.tables, 'load_inflow_e', lambda: table)
    monkeypatch.setattr(check.compare, '_footprint_polygons', lambda c, s: [])
    monkeypatch.setattr(check, 'approach_ratios', lambda a, p, d, t: a['ratios'])
    records = {}
    for case, state, label, ratios in [('D', '-', 'W', [0., 0., 0.]), ('D', '-', 'E', [10.]),
                                      ('E', 'before', 'W', [2.]), ('E', 'after', 'W', [3.])]:
        key = f'{case}-{state}-{label}'
        (tmp_path / case).mkdir(exist_ok=True)
        np.savez(tmp_path / case / f'{key}.npz', ratios=ratios)
        records[(case, state, label)] = dict(key=key, spec=dict(direction=270.))
    lines = check.report_lines({1.: records, 2.: records}, tmp_path)
    assert len(lines) == 3
    assert '1 m 0.000 (n=4, 2 directions)' in lines[0]
    assert '2 m 0.000' in lines[0]  # median cells, not median per-direction medians
    assert 'E before' in lines[1] and '1 m 2.000' in lines[1]
    assert 'E after' in lines[2] and '1 m 3.000' in lines[2]


def test_profile_ratios_use_each_height_and_its_table_value(monkeypatch):
    # One undisturbed cell (west, 60 m from the building) and one sheltered cell (east).
    x = np.array([-60., 60.])
    k2 = np.array([[2., 2.]])
    layers = np.array([[[4., 4.]], [[8., np.nan]]])  # 4 m and 16 m planes; the 16 m east cell is invalid
    arrays = dict(x=x, y=np.array([0.]), valid=np.ones((1, 2), bool), k=k2, reference_speed=1.,
                  sampled_height=2., k_profile_heights=np.array([4., 16.]), k_profile=layers,
                  k_profile_valid=np.isfinite(layers))
    monkeypatch.setattr(check.inflow, 'measured_profile', lambda t, d: object())
    monkeypatch.setattr(check.inflow, 'reference_speed', lambda profile: 1.)
    # The table values at 2, 4 and 16 m are its own points: 2, 4 and 16.
    table = SimpleNamespace(heights=np.array([2., 4., 16.]), k=np.array([2., 4., 16.]))
    out = check.profile_ratios(arrays, [box(-5, -5, 5, 5)], 270., table)
    assert sorted(out) == [2.0, 4.0, 16.0]
    np.testing.assert_allclose(out[2.0], [1.0])    # 2 / 2
    np.testing.assert_allclose(out[4.0], [1.0])    # 4 / 4
    np.testing.assert_allclose(out[16.0], [0.5])   # 8 / 16
    bad = dict(arrays, k_profile=layers[:1])
    with pytest.raises(ValueError, match='do not match'):
        check.profile_ratios(bad, [box(-5, -5, 5, 5)], 270., table)


def test_profile_report_lines(tmp_path, monkeypatch):
    table = object()
    monkeypatch.setattr(check.tables, 'load_inflow_d', lambda: table)
    monkeypatch.setattr(check.tables, 'load_inflow_e', lambda: table)
    monkeypatch.setattr(check.compare, '_footprint_polygons', lambda c, s: [])
    monkeypatch.setattr(check, 'profile_ratios', lambda a, p, d, t: {2.0: a['r2'], 5.0: a['r5']})
    (tmp_path / 'D').mkdir()
    np.savez(tmp_path / 'D' / 'k1.npz', r2=[0.3, 0.3], r5=[4.0])
    records = {('D', '-', 'W'): dict(key='k1', spec=dict(direction=270.))}
    lines = check.profile_report_lines({1.: records}, tmp_path)
    assert lines == ['D  approach k ratio by height, 1 m grid (median over undisturbed cells): 2 m 0.300, 5 m 4.000']
