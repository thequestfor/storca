"""Numerical controls for modeled IR experiment detectability."""

import math
from statistics import NormalDist

import numpy as np
import pytest

from storca.ir_design_statistics import detectability


def test_independent_noise_and_one_sided_power():
    wave = np.arange(1000.0, 1005.0)
    null = np.ones(5)
    delta = np.array([1.0, -2.0, 1.0, 0.0, 0.0])
    host = [0, 0, 0, 1, -1]
    sigma, alpha = 1.5, 0.05
    result = detectability(
        wave, null, null + delta, host, noise_sd=sigma,
        correlation_length_cm_1=0, false_positive_rate=alpha,
    )
    separation = math.sqrt(6) / sigma
    assert result["channels"] == 5
    assert result["nuisance_rank"] == 3
    assert result["raw_separation"] == pytest.approx(separation)
    assert result["projected_separation"] == pytest.approx(separation)
    # Reject in the upper tail. Under the alternative the score is shifted
    # right by separation, so integrate ABOVE the null's 95th percentile.
    critical = NormalDist().inv_cdf(1 - alpha)
    assert result["power"] == pytest.approx(1 - NormalDist(separation).cdf(critical))


def test_real_mask_gaps_match_dense_exponential_covariance():
    wave = 1000 + np.array([0.0, 2.0, 15.0, 16.0, 17.0, 25.0])
    host = np.array([0.1, 0.4, 1.1, 1.3, 1.6, 1.4])
    delta = np.array([0.35, 0.45, 0.36, 0.42, 0.29, 0.29])
    sigma, length = 0.2, 4.0
    covariance = sigma**2 * np.exp(-np.abs(wave[:, None] - wave[None, :]) / length)
    factor = np.linalg.cholesky(covariance)
    whitened_delta = np.linalg.solve(factor, delta)
    whitened_nuisance = np.linalg.solve(factor, np.column_stack((np.ones_like(wave), wave - 1000, host)))
    coefficients, _, _, _ = np.linalg.lstsq(whitened_nuisance, whitened_delta, rcond=None)
    expected = np.linalg.norm(whitened_delta - whitened_nuisance @ coefficients)

    result = detectability(
        wave, host, host + delta, host, noise_sd=sigma,
        correlation_length_cm_1=length, false_positive_rate=0.1, return_weights=True,
    )
    weights = result["weights"]
    assert weights @ covariance @ weights == pytest.approx(1)
    assert weights @ delta == pytest.approx(expected)
    assert weights @ host == pytest.approx(0)
    assert weights.sum() == pytest.approx(0)
    assert weights @ (wave - 1000) == pytest.approx(0)
    assert result["raw_separation"] == pytest.approx(np.linalg.norm(whitened_delta))
    assert result["projected_separation"] == pytest.approx(expected)
    assert result["nuisance_rank"] == 3


def test_baseline_and_host_loading_can_account_for_entire_contrast():
    wave = 600 + np.array([0.0, 2.0, 5.0, 6.0, 14.0, 16.0])
    host = np.array([0.01, 0.04, 0.11, 0.23, 0.04, 0.01])
    alternative = host + 0.01 + 0.003 * (wave - 600) + 0.25 * host
    result = detectability(
        wave, host, alternative, host, noise_sd=0.001,
        correlation_length_cm_1=2, false_positive_rate=0.05,
    )
    assert result["raw_separation"] > 1
    assert result["projected_separation"] == 0
    assert result["power"] == 0.05


def test_redundant_tangent_does_not_remove_independent_contrast():
    wave = np.arange(1000.0, 1005.0)
    null = np.ones(5)
    alternative = null + np.array([1.0, -2.0, 1.0, 0.0, 0.0])
    result = detectability(
        wave, null, alternative, 4.0 + (wave - wave[0]) * 2.0,
        noise_sd=1, correlation_length_cm_1=0, false_positive_rate=1e-18,
    )
    assert result["nuisance_rank"] == 2
    assert result["projected_separation"] == pytest.approx(math.sqrt(6))
    assert 1e-18 < result["power"] < 1


def test_tangent_scaling_and_nearly_perfect_noise_correlation():
    wave = np.arange(1000.0, 1005.0)
    null = np.ones(5)
    alternative = null + np.array([0.2, 0.5, 0.1, 0.2, 0.1])
    tangent = np.array([0.4, 0.5, 2.7, 0.2, -0.3])
    noise = dict(noise_sd=0.2, correlation_length_cm_1=1e18, false_positive_rate=0.05)
    result = detectability(wave, null, alternative, tangent, **noise)
    scaled = detectability(wave, null, alternative, 1e-140 * tangent, **noise)
    assert result["nuisance_rank"] == 3
    assert 0 < result["projected_separation"] < result["raw_separation"]
    assert scaled["projected_separation"] == pytest.approx(result["projected_separation"])


def test_rejects_missing_channels_and_invalid_noise():
    model = dict(
        wavenumbers=[1000, 1001, 1002, 1003], null_signal=[1, 1, 1, 1],
        alternative_signal=[1, 2, 1, 1], host_loading_tangent=[0, 1, 0, 0],
        noise_sd=0.1, correlation_length_cm_1=1, false_positive_rate=0.05,
    )
    for replacement, message in (
        ({"wavenumbers": [1000, 1001, 1002, 1002]}, "strictly increasing"),
        ({"alternative_signal": [1, 2, 1]}, "match the wavenumber grid"),
        ({"null_signal": [1, 1, np.nan, 1]}, "finite one-dimensional array"),
        ({"host_loading_tangent": [0, 1j, 0, 0]}, "finite one-dimensional array"),
        ({"noise_sd": True}, "Noise standard deviation"),
        ({"noise_sd": 0}, "positive noise"),
        ({"correlation_length_cm_1": -1}, "nonnegative correlation length"),
        ({"false_positive_rate": 1}, "false-positive rate"),
    ):
        with pytest.raises(ValueError, match=message):
            detectability(**{**model, **replacement})
    with pytest.raises(ValueError, match="more channels than the retained nuisance rank"):
        detectability(
            [1000, 1001, 1002], [1, 1, 1], [1, 2, 1], [0, 1, 0],
            noise_sd=0.1, correlation_length_cm_1=1, false_positive_rate=0.05,
        )
