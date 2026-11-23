"""Bilinear plane collocation, as in the archived auto-grid study (tools/run_auto_grid_controls.py)."""
import numpy as np


def collocate(velocity, x, y, points):
    """Bilinear component sampling; every positive-weight corner must be fluid.

    Exact native centres use just that centre. No extrapolation or flag
    interpolation. Output order is y-major, x-minor, as in the original study.
    """
    x, y, points = (np.asarray(a, dtype=float) for a in (x, y, points))
    if any(a.ndim != 1 or len(a) < 1 or not np.isfinite(a).all()
           or np.any(np.diff(a) <= 0) for a in (x, y, points)):
        raise ValueError("Invalid sampling axes")
    v = np.array([a if a is not None else [np.nan]*3 for a in velocity], dtype=float)
    v = v.reshape(len(y), len(x), 3)

    def brackets(axis):
        if points[0] < axis[0] or points[-1] > axis[-1]:
            raise ValueError("Horizontal sampling would extrapolate")
        hi = np.searchsorted(axis, points)
        exact = axis[hi] == points
        lo = np.where(exact, hi, hi-1)
        weight = np.zeros(len(points))
        np.divide(points-axis[lo], axis[hi]-axis[lo], out=weight, where=~exact)
        return ((lo, 1-weight), (hi, weight))

    result = np.zeros((len(points), len(points), 3))
    valid = np.ones(result.shape[:2], dtype=bool)
    for j, wy in brackets(y):
        for i, wx in brackets(x):
            weight = wy[:, None]*wx[None, :]
            values = v[j[:, None], i[None, :]]
            contributes = weight > 0
            valid &= ~contributes | np.isfinite(values).all(axis=-1)
            result += weight[..., None]*np.where(contributes[..., None], values, 0)
    return [value.tolist() if ok else None for value, ok in zip(result.reshape(-1, 3), valid.ravel())]
