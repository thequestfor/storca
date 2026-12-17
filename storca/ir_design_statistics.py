"""Conditional detection power for modeled IR signals on a fixed acquisition grid."""

from __future__ import annotations

import math
from numbers import Real
from statistics import NormalDist

import numpy as np


def _vector(value, name):
    try:
        array = np.asarray(value)
        if np.iscomplexobj(array):
            raise ValueError("Complex values are unsupported")
        array = array.astype(float, copy=False)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(f"{name} must be a finite one-dimensional array") from error
    if array.ndim != 1 or not array.size or not np.isfinite(array).all():
        raise ValueError(f"{name} must be a finite one-dimensional array")
    return array


def _finite_number(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError(f"{name} must be finite")
    try:
        number = float(value)
    except OverflowError as error:
        raise ValueError(f"{name} must be finite") from error
    if not math.isfinite(number):
        raise ValueError(f"{name} must be finite")
    return number


def _scale_columns(matrix):
    scale = np.max(np.abs(matrix), axis=0)
    return np.divide(matrix, scale, where=scale != 0, out=np.zeros_like(matrix))


def _whiten(matrix, spacing, correlation_length):
    if correlation_length == 0:
        return matrix
    # Each row uses the innovation conditional on the last retained channel.
    # The real gap sets dependence across masked-out channels.
    with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
        log_phi = -spacing / correlation_length
        phi = np.exp(log_phi)
        one_minus_phi = -np.expm1(log_phi)
        innovation_sd = np.sqrt(-np.expm1(2 * log_phi))
        previous, current = matrix[:-1], matrix[1:]
        innovations = np.where(
            phi[:, None] > 0.5,
            (current - previous) + one_minus_phi[:, None] * previous,
            current - phi[:, None] * previous,
        )
        return np.vstack((matrix[0], innovations / innovation_sd[:, None]))


def gaussian_power(separation, false_positive_rate):
    """Probability a unit-variance score shifted by separation clears an upper-tail test."""
    if separation == 0:
        return false_positive_rate
    # Symmetry avoids rounding 1 - alpha to 1 for a very small alpha.
    return 0.5 * math.erfc(-(separation + NormalDist().inv_cdf(false_positive_rate)) / math.sqrt(2))


def detectability(
    wavenumbers, null_signal, alternative_signal, host_loading_tangent, *,
    noise_sd, correlation_length_cm_1, false_positive_rate, return_weights=False,
) -> dict:
    """Project the predicted contrast off additive baseline and local host loading.

    Noise has common marginal standard deviation and exponentially decaying
    correlation in wavenumber. Zero correlation length means independent noise.
    Power is for a one-sided Gaussian test with this fixed, known covariance,
    fixed response models, and local linear nuisance terms. Optional weights
    score a contrast in unwhitened transmission units with unit noise variance.
    For nonlinear host loading the caller must recalibrate this score against
    the complete host-only mean curve before reporting power.
    """
    axis = _vector(wavenumbers, "Wavenumbers")
    null = _vector(null_signal, "Null signal")
    alternative = _vector(alternative_signal, "Alternative signal")
    host = _vector(host_loading_tangent, "Host loading tangent")
    if any(values.shape != axis.shape for values in (null, alternative, host)):
        raise ValueError("All signals must match the wavenumber grid")
    if axis.size < 3 or np.any(axis <= 0) or np.any(np.diff(axis) <= 0):
        raise ValueError("At least three strictly increasing, positive wavenumbers are required")

    sigma = _finite_number(noise_sd, "Noise standard deviation")
    length = _finite_number(correlation_length_cm_1, "Correlation length")
    alpha = _finite_number(false_positive_rate, "False-positive rate")
    if sigma <= 0 or length < 0 or not 0 < alpha < 1:
        raise ValueError("Require positive noise, nonnegative correlation length and a false-positive rate in (0, 1)")

    slope = (axis - axis[0]) / (axis[-1] - axis[0]) - 0.5
    nuisance = _scale_columns(np.column_stack((np.ones_like(axis), slope, host)))
    with np.errstate(over="ignore", invalid="ignore"):
        contrast = (alternative - null) / sigma
    design = _whiten(np.column_stack((contrast, nuisance)), np.diff(axis), length)
    if not np.isfinite(design).all():
        raise ValueError("Signal or noise is outside the numerical range of the whitening model")

    whitened_contrast = design[:, 0]
    scaled_nuisance = _scale_columns(design[:, 1:])
    try:
        basis, singular_values, _ = np.linalg.svd(scaled_nuisance, full_matrices=False)
    except np.linalg.LinAlgError as error:
        raise ValueError("Could not resolve nuisance rank in this measurement model") from error
    relative_tolerance = np.finfo(float).eps * max(scaled_nuisance.shape)
    rank = int(np.count_nonzero(singular_values > relative_tolerance * singular_values[0]))
    if axis.size <= rank:
        raise ValueError("The window needs more channels than the retained nuisance rank")

    kept_basis = basis[:, :rank]
    raw = math.hypot(*whitened_contrast)
    with np.errstate(over="ignore", invalid="ignore"):
        residual = whitened_contrast - kept_basis @ (kept_basis.T @ whitened_contrast)
        # Repeat orthogonalization before normalizing a near-null direction.
        # Otherwise roundoff can turn a pure baseline into a high-power score.
        residual -= kept_basis @ (kept_basis.T @ residual)
        level = max(math.hypot(*null), math.hypot(*alternative)) / sigma
        if length:
            level *= 2 / math.sqrt(-math.expm1(-2 * float(np.diff(axis).min()) / length))
    separation = math.hypot(*residual)
    if not math.isfinite(raw) or not math.isfinite(separation):
        raise ValueError("Contrast is outside the numerical range of the projection")
    if separation <= 8 * relative_tolerance * max(raw, level):
        separation = 0.0
    result = {
        "projected_separation": separation,
        "raw_separation": raw,
        "power": gaussian_power(separation, alpha),
        "nuisance_rank": rank,
        "channels": int(axis.size),
    }
    if return_weights:
        # Transpose the innovation filter. This gives a score on the original
        # channels, including the true wavenumber gap across each masked band.
        weights = residual / separation if separation else np.zeros_like(residual)
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            if length:
                log_phi = -np.diff(axis) / length
                weights[1:] /= np.sqrt(-np.expm1(2 * log_phi))
                weights[:-1] -= np.exp(log_phi) * weights[1:]
            weights /= sigma
        if not np.isfinite(weights).all():
            raise ValueError("Noise is outside the numerical range of the detector")
        leakage = np.max(np.abs(nuisance.T @ weights))
        if leakage > 16 * relative_tolerance * np.abs(weights).sum():
            raise ValueError("Detector cannot resolve baseline and loading independently")
        result["weights"] = weights
    return result
