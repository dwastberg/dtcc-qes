"""Scalar mean-speed diagnostics for an isotropic Gaussian velocity model.

This mathematical model does not validate a turbulence closure or instrument
conversion. SciPy is required only when importing this module.
"""
import numpy as np
from scipy.special import erf


def mean_speed(m, k):
    """Mean speed of an isotropic Gaussian vector with mean magnitude ``m`` and variance 2k/3 per component."""
    m, k = np.asarray(m, float), np.asarray(k, float)
    sigma = np.sqrt(np.maximum(2 * k / 3, 0))
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = m / (sigma * np.sqrt(2))
        full = sigma * np.sqrt(2 / np.pi) * np.exp(-ratio ** 2) + (m + sigma ** 2 / m) * erf(ratio)
    out = np.where(sigma == 0, m, np.where(m < 1e-9 * np.maximum(sigma, 1e-30), 2 * sigma * np.sqrt(2 / np.pi), full))
    return np.where(np.isfinite(m) & np.isfinite(k), out, np.nan)
