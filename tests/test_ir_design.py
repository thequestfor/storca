"""Gas-cell design controls independent of native chemistry or measured data."""

from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pytest

from storca.ir_design import _evaluate_setup, _max_host_score, evaluate_ir_design, write_ir_design

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "ir-design"


def _copy_example(tmp_path, impurity_multiplier=None):
    manifest = json.loads((EXAMPLE / "manifest.json").read_bytes())
    table = tmp_path / "synthetic.csv"
    table.write_bytes((EXAMPLE / "synthetic.csv").read_bytes())
    if impurity_multiplier is not None:
        # An independent absorber with exactly the same shape as the host.
        data = np.loadtxt(table, delimiter=",", skiprows=1)
        data[:, 2] = data[:, 1] * impurity_multiplier
        np.savetxt(table, data, delimiter=",", header="wavenumber,host,impurity", comments="")
        for component in ("host", "impurity"):
            manifest[component]["spectrum"]["sha256"] = sha256(table.read_bytes()).hexdigest()
    return manifest, tmp_path / "manifest.json"


@pytest.mark.parametrize("multiplier", [0.5, 1., 2.])
def test_proportional_absorber_is_confounded_at_finite_loading(tmp_path, multiplier):
    data, path = _copy_example(tmp_path, multiplier)
    data["target_fraction"] = 0.05
    for cell in data["setups"]:
        cell["noise"]["transmission_sd"] = 0.0001
    path.write_text(json.dumps(data))
    result = evaluate_ir_design(path)
    # Pure host at 1 + f*(multiplier - 1) is identical before and after
    # nonlinear optical transfer, for every path length and every fraction.
    assert result["status"] == "unresolved_under_declared_model"
    assert result["recommended_setup"] is None
    for setup in result["setups"]:
        assert setup["smallest_tested_fraction_meeting_power"] is None
        assert all(row["power"] <= .05 for row in setup["estimates"])
    if multiplier == 2:
        medium = next(s for s in result["setups"] if s["name"] == "Medium")
        assert medium["target"]["projected_separation"] > 5  # misleading local-only result
        assert medium["target"]["guarded_separation"] <= 0


def test_nonproportional_absorber_can_match_different_loading_plus_offset():
    cell = json.loads((EXAMPLE / "manifest.json").read_bytes())["setups"][1]
    cell["noise"]["transmission_sd"] = 1e-5
    wave, h, _ = np.loadtxt(EXAMPLE / "synthetic.csv", delimiter=",", skiprows=1).T
    # At 1 cm, construct an alternative identical to pure host at 1.05
    # times nominal loading plus a constant baseline. Gaussian convolution
    # preserves this identity even though coefficient shapes differ.
    impurity = (-np.log(np.exp(-1.05*h) + .008) - .95*h) / .05
    assert impurity.min() > 0 and np.ptp(impurity / h) > .5
    result = _evaluate_setup(cell, wave, h, impurity, [.05], np.ones_like(h, bool), .05, .9, .05)
    assert result["target"]["projected_separation"] > 50
    assert result["target"]["power"] <= .05


def test_continuous_host_bound_includes_interior_maximum_and_infinite_tail():
    # exp(-k*s) - exp(-2*k*s) peaks at ln(2)/k, including far beyond nominal loading.
    for k in [1e-6, 0.7, 230.]:
        bound, gap = _max_host_score(np.array([0., k, 2*k]), np.array([1., 1., -1.]))
        assert 1.25 <= bound <= 1.25 + gap + 1e-12
        assert 0 <= gap <= 1e-4


def test_detector_replay_with_independent_gaussian_matrix_and_correlated_noise(tmp_path):
    data, path = _copy_example(tmp_path)
    data["excluded_regions_cm_1"] = [[960., 967.]]
    path.write_text(json.dumps(data))
    report = write_ir_design(path, tmp_path / "output.json")
    assert report["recommended_setup"] == "Medium"
    assert report["laboratory_detection_limit_established"] is False
    wave, host, impurity = np.loadtxt(tmp_path / "synthetic.csv", delimiter=",", skiprows=1).T
    setup = report["setups"][0]
    retained = np.array(setup["target_score"]["wavenumber_cm_1"])
    assert not np.any((retained >= 960) & (retained <= 967))
    weights = np.array(setup["target_score"]["transmission_fraction_weights"])
    # Dense Gaussian detector and covariance. Avoid all production rendering,
    # projection and statistical code when checking the released threshold.
    delta = retained[:, None] - wave
    kernel = np.exp(-4 * math.log(2) * (delta / 4)**2)
    kernel /= kernel.sum(axis=1)[:, None]
    covariance = .002**2 * np.exp(-np.abs(retained[:, None] - retained) / 3)
    assert weights @ covariance @ weights == pytest.approx(1)
    assert weights.sum() == pytest.approx(0, abs=1e-9)
    assert weights @ (retained-1000) == pytest.approx(0, abs=1e-8)
    threshold = setup["target"]["rejection_threshold_sd"]
    loading = np.r_[0, np.logspace(-3, 3, 1201)]
    null_means = (weights @ kernel) @ np.exp(-host[:, None] * loading)
    assert 1 - NormalDist(float(null_means.max())).cdf(threshold) <= .05 + 1e-10
    alternative = (weights @ kernel) @ np.exp(-(.99*host + .01*impurity))
    assert 1 - NormalDist(float(alternative)).cdf(threshold) == pytest.approx(setup["target"]["power"])
    assert setup["target"]["power"] > .9


def test_invalid_standard_and_insufficient_band_are_not_scored(tmp_path):
    data, path = _copy_example(tmp_path)
    data["excluded_regions_cm_1"] = [[900., 1100.]]
    path.write_text(json.dumps(data))
    report = evaluate_ir_design(path)
    assert report["recommended_setup"] is None
    assert all(row["status"] == "insufficient_usable_channels" for row in report["setups"])
    data["host"]["condition"]["analyte_concentration_mol_L"] = 1.
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="ideal total"):
        evaluate_ir_design(path)
    data["host"]["condition"]["analyte_concentration_mol_L"] = 0.00004
    data["host"]["spectrum"]["sha256"] = "changed"
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="hash changed"):
        evaluate_ir_design(path)


def test_exact_affine_transmission_never_becomes_a_detector_after_roundoff():
    cell = json.loads((EXAMPLE / "manifest.json").read_bytes())["setups"][1]
    cell["noise"]["transmission_sd"] = .0001
    wave = np.arange(900., 932.)
    impurity = -np.log(1. - .0234 * np.linspace(.1, 1., len(wave))) / .05
    setup = _evaluate_setup(cell, wave, np.zeros_like(wave), impurity, [.05],
                            np.ones_like(wave, bool), .05, .9, .05)
    assert setup["target"]["status"] == "no_resolved_contrast"
    assert "target_score" not in setup
