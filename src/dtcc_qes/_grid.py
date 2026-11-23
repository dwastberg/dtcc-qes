"""Native grid limits and the float32 coordinate arithmetic QES uses.

Python checks mirror the native ones so that preview and preparation reject
the same grids. The helpers reproduce the native float32 operation order.
"""
import numpy as np

MAX_AXIS_CELLS = 10000
"""Native limit on cells (or vertical layers) along one axis."""

INDEX_LIMIT = int(np.iinfo(np.int32).max)
"""Native int32 limit on the ghosted face count (nx + 1) * (ny + 1) * (nz + 2)."""


def exceeds_index_limit(nx, ny, nz):
    return (nx + 1) * (ny + 1) * (nz + 2) > INDEX_LIMIT


def cell_centres(faces):
    """Centres of adjacent faces, in the faces' own dtype (float32 for QES)."""
    return np.float32(0.5) * (faces[:-1] + faces[1:])


def uniform_centres(count, spacing):
    """QES's float32 centres of ``count`` uniform cells."""
    return (np.arange(count, dtype=np.float32) + np.float32(0.5)) * np.float32(spacing)


def uniform_faces(count, spacing):
    """QES's accumulated float32 faces of ``count`` uniform layers, from zero."""
    return np.r_[np.float32(0), np.cumsum(np.full(count, spacing, dtype=np.float32), dtype=np.float32)]


def nearest_index(axis, values):
    """Index of the nearest centre on an increasing axis; ties choose the lower index."""
    insertion = np.searchsorted(axis, values)
    lo = np.clip(insertion - 1, 0, len(axis) - 1)
    hi = np.clip(insertion, 0, len(axis) - 1)
    return np.where(values - axis[lo] <= axis[hi] - values, lo, hi)


def spacing_coefficient(spacing):
    """Square and 1/square of a float32 spacing; overflow yields inf, not an error."""
    with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
        narrowed = np.float32(spacing)
        squared = narrowed * narrowed
        return squared, np.float32(1) / squared


def accumulation_tolerance(count):
    """Relative error bound gamma_n of a float32 sum of ``count`` + 1 terms."""
    unit_roundoff = float(np.finfo(np.float32).eps) / 2
    return (count + 1) * unit_roundoff / (1 - (count + 1) * unit_roundoff)
