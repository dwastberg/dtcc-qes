"""Covariance validity and derived wind statistics shared by result consumers."""

import numpy as np
from . import _qes

_STRESS_RELATIVE_TOLERANCE = 32 * float(np.finfo(np.float32).eps)
_STRESS_CHUNK_SIZE = 65536
_EMPTY_F64 = np.empty(0, dtype=np.float64)


def _native_real(values):
    """Contiguous float32 as stored, anything else as float64: the types the native batches take."""
    return np.ascontiguousarray(values, dtype=np.float32 if values.dtype == np.float32 else np.float64)


def _native_mask(values):
    return np.ascontiguousarray(values, dtype=bool).view(np.uint8)


def _stress_validity(stress):
    """Native raw-and-mask policy, evaluated in float64 precision.

    Use the stored tensors, including float64 interpolants, without narrowing
    or repairing them. Normalization protects the spectral calculation across
    scales. The returned tolerance is in squared-velocity units.
    """
    raw = np.asarray(stress)
    if raw.ndim < 1 or raw.shape[-1] != 6:
        raise ValueError("stress must have six components: xx, xy, xz, yy, yz, zz")
    out_shape = raw.shape[:-1]
    valid = np.empty(out_shape, dtype=bool)
    tolerance = np.empty(out_shape, dtype=np.float64)
    if valid.size == 0:
        return valid, tolerance
    _qes._stress_validity_batch(_native_real(raw), valid.view(np.uint8), tolerance)
    return valid, tolerance


def _velocity_magnitude(velocity):
    raw = np.asarray(velocity)
    if raw.ndim >= 1 and raw.shape[-1] == 3:
        out = np.empty(raw.shape[:-1], dtype=np.float64)
        if out.size == 0:
            return out
        _qes._speed_batch(_native_real(raw), out)
        return out
    with np.errstate(over="ignore", invalid="ignore"):
        return np.hypot.reduce(np.asarray(raw, dtype=np.float64), axis=-1)


def _physical_k(stress, coverage, *, validity=None):
    """Half the current covariance trace (m²/s²), NaN outside usable coverage.

    Reclassify mutable raw tensors unless a current classification is supplied.
    Tolerance-accepted negative energy is roundoff and clamps to zero.
    No mean direction is needed, so calm zero tensors remain valid.
    """
    raw, covered = np.asarray(stress), np.asarray(coverage, dtype=bool)
    if raw.shape != (*covered.shape, 6):
        raise ValueError("Stress and coverage must have matching cell shapes")
    valid, _ = _stress_validity(raw) if validity is None else validity
    result = np.empty(covered.shape, dtype=np.float64)
    if result.size == 0:
        return result
    _qes._physical_k_batch(_native_real(raw), _native_mask(covered), _native_mask(valid), result)
    return result


def _streamwise_std_and_ti(stress, velocity, covered, *, validity=None, include_ti=True):
    """Reclassify current tensors, then project only covered, directed cells."""
    raw, vel, cov = np.asarray(stress), np.asarray(velocity), np.asarray(covered, dtype=bool)
    if raw.shape != (*cov.shape, 6) or vel.shape != (*cov.shape, 3):
        raise ValueError("Stress, velocity and coverage must have matching cell shapes")
    valid, tolerance = _stress_validity(raw) if validity is None else validity
    std_out = np.empty(cov.shape, dtype=np.float64)
    ti_out = np.empty(cov.shape, dtype=np.float64) if include_ti else _EMPTY_F64
    if std_out.size == 0:
        return (std_out, ti_out) if include_ti else std_out
    _qes._streamwise_std_batch(_native_real(raw), _native_real(vel), _native_mask(cov), _native_mask(valid),
                               np.ascontiguousarray(tolerance, dtype=np.float64), std_out, ti_out)
    return (std_out, ti_out) if include_ti else std_out


def _streamwise_std(stress, velocity, covered, *, validity=None):
    """Reclassify current tensors, then project only covered, directed cells."""
    return _streamwise_std_and_ti(stress, velocity, covered, validity=validity, include_ti=False)


def _turbulence_intensity(std, velocity):
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        intensity = std / _velocity_magnitude(velocity)
    intensity[~np.isfinite(intensity)] = np.nan
    return intensity
