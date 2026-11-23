import numpy as np
import pytest

from experiments.comfort_streaks.metrics import check_aligned, check_capture, original_ridge, reduction, ridge_share, step_pairs

pytestmark = pytest.mark.archive


def test_ridge_uses_complete_windows_and_masked_holes():
    a = np.zeros((16, 24))
    a[6:8, 4:20] = 1
    valid = np.ones_like(a, dtype=bool)
    assert ridge_share(a, valid, valid) == (32, 240)
    valid[6, 10] = False
    assert ridge_share(a, valid, np.ones_like(valid)) == (22, 215)
    assert ridge_share(a[:4], valid[:4], valid[:4]) == (0, 0)


def test_original_full_plane_includes_unassessed_cells_in_denominator():
    a = np.full((7, 7), np.nan)
    a[3, 3] = 1.
    assert original_ridge(a, np.isfinite(a)) == (1, 49)


def test_frozen_endpoint_mask_and_attribution_are_independent():
    speed = np.zeros((12, 16))
    speed[:, 8:] = 2
    flags = np.ones_like(speed, dtype=int)
    flags[:, 7] = 5
    fluid = np.ones_like(flags, dtype=bool)
    base = step_pairs(speed, flags, flags, fluid)
    changed = step_pairs(speed, np.ones_like(flags), flags, fluid)
    assert base["attribution"] == {"far wake | fluid": 12}
    assert changed["attribution"] == {"fluid | fluid": 12}
    assert base["frozen"] == changed["frozen"] and base["frozen"][0] == 12
    speed[:, 8:10] = 0
    shifted = step_pairs(speed, flags, flags, fluid)
    assert shifted["frozen"][0] == 0 and shifted["all"][0] == 12


def test_inconclusive_reduction():
    assert reduction((0, 20), (1, 20)) is None
    assert reduction((0, 0), (0, 0)) is None
    assert reduction((8, 20), (2, 20)) == .75


def test_misaligned_coordinates_raise():
    a = dict(x=np.arange(10), y=np.arange(10), directions=[0.], footprint_distance=[0.],
             assessed=[True], valid=[True], stress_valid=[True], flags=[1], mean_only=[3])
    with pytest.raises(ValueError, match="x"):
        check_aligned(a, dict(a, x=a["x"] + .5))


def test_fresh_and_cached_settings_convergence(tmp_path):
    import json
    directions = np.arange(0, 360, 22.5).tolist()
    row = dict(schema=1, wake_blend=.072, resolution=1, directions=[
        dict(direction=d, model=dict(wake_flag=2, wake_blend=.072, parameterizations=dict(wake_blend=.072)),
             diagnostics=dict(converged=True)) for d in directions])
    p = tmp_path / "capture.json"
    p.write_text(json.dumps(row))
    assert check_capture(row) == check_capture(json.loads(p.read_text()))
    row["directions"][1]["model"]["wake_blend"] = 0.
    with pytest.raises(ValueError, match="settings"):
        check_capture(row)
    row["directions"][1]["model"]["wake_blend"] = .072
    row["directions"][0]["diagnostics"]["converged"] = False
    with pytest.raises(ValueError, match="converge"):
        check_capture(row)
