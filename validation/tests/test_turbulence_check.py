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
