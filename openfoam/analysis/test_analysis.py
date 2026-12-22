"""Tests of the OpenFOAM-to-dtcc-qes mapping (TRANSPORT_FIELD_PLAN M0b: verify the mapping on an analytic
shear profile before scoring). Run: .venv/bin/python -m pytest openfoam/analysis/test_analysis.py -q
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from ofresults import trilinear  # noqa: E402


def _grid():
    # Non-uniform lines like the OpenFOAM meshes: graded outside a uniform core.
    x = np.concatenate([[-40.0, -25.0, -14.0], np.arange(-6.0, 7.0, 1.0), [14.0, 25.0, 40.0]])
    y = np.concatenate([[-30.0, -15.0], np.arange(-6.0, 7.0, 1.0), [15.0, 30.0]])
    z = np.concatenate([np.arange(0.0, 13.0, 1.0), [16.0, 24.0, 40.0]])
    centres = tuple(0.5 * (a[1:] + a[:-1]) for a in (x, y, z))
    return centres


def test_linear_field_is_exact():
    cx, cy, cz = _grid()
    zz, yy, xx = np.meshgrid(cz, cy, cx, indexing="ij")
    field = 0.3 * xx - 0.2 * yy + 0.05 * zz + 1.0
    fluid = np.ones(field.shape, bool)
    rng = np.random.default_rng(1)
    pts = np.column_stack([rng.uniform(cx[0], cx[-1], 500), rng.uniform(cy[0], cy[-1], 500),
                           rng.uniform(cz[0], cz[-1], 500)])
    got = trilinear((cx, cy, cz), fluid, field, pts)
    want = 0.3 * pts[:, 0] - 0.2 * pts[:, 1] + 0.05 * pts[:, 2] + 1.0
    np.testing.assert_allclose(got, want, rtol=0, atol=1e-12)


def test_log_shear_profile_error_is_second_order_small():
    """A log profile sampled between centres: the error is the linear-interpolation error only."""
    cx, cy, cz = _grid()
    zz, _, _ = np.meshgrid(cz, cy, cx, indexing="ij")
    ustar, z0 = 0.3, 0.03
    field = ustar / 0.41 * np.log(zz / z0)
    fluid = np.ones(field.shape, bool)
    zs = np.linspace(2.0, 11.5, 39)  # within the uniform 1 m layers (centres 0.5 ... 11.5)
    pts = np.column_stack([np.zeros_like(zs), np.zeros_like(zs), zs])
    got = trilinear((cx, cy, cz), fluid, field, pts)
    want = ustar / 0.41 * np.log(zs / z0)
    # Linear interpolation of U(z) between centres dz apart errs by at most dz^2/8 max|U''| on the interval,
    # with U'' = -u*/(kappa z^2): 0.023 m/s (0.6 %) at z = 2 m for 1 m cells, falling as 1/z^2.
    bound = 1.0 ** 2 / 8 * ustar / 0.41 / (zs - 0.5) ** 2
    assert np.all(np.abs(got - want) <= bound * (1 + 1e-9))
    assert np.all(got <= want + 1e-12)  # the chord of a concave profile lies below it


def test_solid_cells_are_ignored():
    cx, cy, cz = _grid()
    field = np.ones((len(cz), len(cy), len(cx)))
    fluid = np.ones(field.shape, bool)
    # A building occupying the core cells with |x|, |y| < 3 and z < 8, filled with a poison value.
    inside = (np.abs(cx)[None, None, :] < 3) & (np.abs(cy)[None, :, None] < 3) & (cz[:, None, None] < 8)
    fluid &= ~inside
    field[inside] = 1e6
    pts = np.array([[3.2, 0.0, 4.0], [0.0, 3.4, 2.0], [0.0, 0.0, 8.3]])  # just outside each face
    got = trilinear((cx, cy, cz), fluid, field, pts)
    np.testing.assert_allclose(got, 1.0)
    assert np.isnan(trilinear((cx, cy, cz), fluid, field, np.array([[0.0, 0.0, 4.0]])))[0]


# ---------------------------------------------------------------- case 06 helpers (case06.py)

def test_case06_highpass_removes_the_trend_and_keeps_stairs():
    import case06
    x = np.arange(-100.0, 100.5, 1.0)
    trend = 3.0 + 0.004 * x                                  # a smooth 1.3x rise over the window
    assert abs(case06.highpass_range(trend, 1.0) - 1.0) < 2e-3
    stairs = trend * (1.0 + 0.2 * ((x // 10) % 2))           # a 20 m periodic step of 20 %
    assert case06.highpass_range(stairs, 1.0) > 1.15


def test_case06_fackrell_and_names():
    import case06
    assert abs(case06.fackrell_lr(10.0) - 19.76) < 0.01      # TERRAIN_PLAN 1: 19.8 m for W = L = 20, H = 10
    assert case06.fackrell_lr(9.0) < case06.fackrell_lr(10.0) < case06.fackrell_lr(11.0)
    import json
    import tempfile
    root = Path(tempfile.mkdtemp())
    for name, kind, level, case, domain, hmax in (
            ("block_down_L067", "block_down", "L067", "06_block_on_slope", ([-300.0, 300.0], 200.0), 16.0),
            ("terrain2d_up_L1_top1000_x2400", "terrain2d_up", "L1", "06b_block_on_slope_tall_top",
             ([-2400.0, 2400.0], 1000.0), 64.0)):
        (root / name / "inputs").mkdir(parents=True)
        (root / name / "inputs" / "run_spec.json").write_text(json.dumps(
            {"case_id": case, "domain": {"x": domain[0], "z_top": domain[1]}, "level_spec": {"delta_max_h": hmax}}))
        r = case06.Run(root, name)
        assert (r.kind, r.level, r.top, r.half, r.hmax) == (kind, level, int(domain[1]), int(domain[0][1]), int(hmax))
        assert r.group == f"{case}:{level}_top{int(domain[1])}_x{int(domain[0][1])}_h{int(hmax)}"
        assert r.sibling_group("L067").startswith(f"{case}:L067_top")
    assert case06.Run(root, "smoke_block_down").kind is None
    assert case06.NAME.match("flat2d_L1_top1000_x2400_h16")["h"] == "16"


def test_case06_agreement_rule():
    import case06
    a = np.array([1.00, 0.10, 0.50])
    b = np.array([1.10, 0.13, 0.70])
    # 10 % relative (within D/2 = 12.5 %), 0.03 absolute (not within W/2 = 0.025; 30 % relative), 0.2 (neither)
    assert case06.agree(a, b).tolist() == [True, False, False]
