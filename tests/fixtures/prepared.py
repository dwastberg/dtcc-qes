"""Exact comparison of two wind results, ignoring clocks."""
from dataclasses import fields

import numpy as np


def without_clocks(value):
    if isinstance(value, dict):
        return {k: without_clocks(v) for k, v in value.items() if k not in ("timings", "elapsed_seconds")}
    if isinstance(value, list):
        return [without_clocks(v) for v in value]
    return value


def assert_same(actual, expected):
    for name in ("velocity", "cell_flags", "x", "y", "z", "z_faces"):
        a, b = getattr(actual, name), getattr(expected, name)
        assert a.dtype == b.dtype and a.shape == b.shape
        assert a.tobytes() == b.tobytes(), name
    assert actual.diagnostics == expected.diagnostics
    assert actual.origin == expected.origin and actual.crs == expected.crs
    assert actual.resolution == expected.resolution
    assert without_clocks(actual.metadata) == without_clocks(expected.metadata)
    assert (actual.turbulence is None) == (expected.turbulence is None)
    if actual.turbulence is not None:
        for field in fields(actual.turbulence):
            a, b = getattr(actual.turbulence, field.name), getattr(expected.turbulence, field.name)
            if isinstance(a, np.ndarray):
                assert a.dtype == b.dtype and a.shape == b.shape
                assert a.tobytes() == b.tobytes(), field.name
            else:
                assert a == b, field.name
    for height in (1.5, 1.75):
        a, b = actual.sample(height, method="linear"), expected.sample(height, method="linear")
        for name in ("velocity", "valid", "stress", "stress_valid"):
            np.testing.assert_array_equal(getattr(a, name), getattr(b, name))
