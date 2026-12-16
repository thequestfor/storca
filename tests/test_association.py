"""Conservation, limiting cases and independent checks on the vapor experiment."""

import json
import math
from pathlib import Path
import runpy

import numpy as np
import pytest
from typer.testing import CliRunner

from storca.association import infer_pair, load_model, reference_spread, study
from storca.cli import app
from storca.ir_change import write_ir_change
from storca.ir_contracts import condition_compatibility

ROOT = Path(__file__).resolve().parents[1]


def test_equilibrium_two_controls_and_unit_basis():
    model, digest = load_model("OC(=O)C")
    for t in (298, 373.15):
        low, high = study(model, temperature=t, path_mm=10, pressures=[.004, .3])["points"]
        assert low["A"]["fraction_of_units_paired"] == 0
        assert low["B"]["fraction_of_units_paired"] == high["B"]["fraction_of_units_paired"]
        for name in ("C", "D"):
            entry = high[name]
            pm, pd = entry["partial_pressures_torr"]
            assert pm + pd == pytest.approx(.3)
            assert 760 * pd / pm**2 == pytest.approx(entry["K"])
            assert 2*pd/(pm+2*pd) == pytest.approx(entry["fraction_of_units_paired"])
            at_loading = study(model, temperature=t, path_mm=20,
                               loadings=[entry["monomer_equivalents_mmol_L"]])["points"][0][name]
            assert at_loading["partial_pressures_torr"] == pytest.approx([pm, pd])
            areas = entry["bands"]["C=O"]["integrated_decadic_absorbance_cm_1"]
            assert areas[1] / areas[0] == pytest.approx(850*pd/(357*pm))
            assert at_loading["bands"]["C=O"]["integrated_decadic_absorbance_cm_1"] == pytest.approx(
                [2*a for a in areas])
    assert low["D"]["fraction_of_units_paired"] < .001
    assert reference_spread(digest, 298.15)["sd_delta_G_kcal_mol"] == pytest.approx(.121, abs=.001)
    assert reference_spread("other model", 298.15) is None
    with pytest.raises(ValueError, match="matching"):
        load_model("CCO")


def test_inverse_without_a_strength_calibration_and_nonidentifiability():
    # Exact equilibrium at p°=1, K=2 and molecular ratios 1/2 and 3/2.
    for strength in (0.01, 1000):
        result = infer_pair(.375, 1.875, .5*strength, 1.5*strength, standard=1, relative_bound=.01)
        assert result["K"] == pytest.approx(2.)
        assert result["K_bounds"][0] < 2 < result["K_bounds"][1]
    for ratio in (2, 4):
        assert infer_pair(1, 4, 1, ratio)["K"] is None
    assert infer_pair(1, 4, 1, 3.9, relative_bound=.05)["K_bounds"] is None
    assert infer_pair(1, 4, 1, 6)["status"] == "inconsistent_with_equilibrium_model"


def test_design_score_matches_finite_perturbation():
    model, _ = load_model("CC(=O)O")
    report = study(model, temperature=298, path_mm=100, pressures=[.01, .2, 1.0])
    best = report["design"]["recommended_pair"]
    assert best["pressures_torr"] == pytest.approx([.01, 1.0])
    for key in ("C", "D"):
        k = report["points"][0][key]["K"]
        def log_change(logk):
            # Via monomer partial pressure, independent of the ratio solver.
            coefficient = math.exp(logk) / 760
            parts = [(math.sqrt(1 + 4*coefficient*p) - 1)/(2*coefficient)
                     for p in best["pressures_torr"]]
            return math.log(parts[1]/parts[0])
        approx = (log_change(math.log(k)+1e-5) - log_change(math.log(k)-1e-5))/2e-5
        assert best["absolute_log_sensitivity"][key] == pytest.approx(-approx)


def test_rendered_pressure_change_and_trust(tmp_path):
    path = tmp_path / "study"
    result = CliRunner().invoke(app, ["predict", "CC(=O)O", "--pressure-torr", "0.1,1",
                                      "--assume-width", "6", "--output", str(path)])
    assert result.exit_code == 0, result.output
    report = json.loads((path / "study.json").read_text())
    lo, hi = [p["C"] for p in report["points"]]
    assert lo["paired_fraction_at_fit_sd"][0] < lo["fraction_of_units_paired"] < lo["paired_fraction_at_fit_sd"][1]
    assert not report["experimental_predictor_validated"]
    assert report["reference_fit_uncertainty"]["theory_inside_fit_sensitivity"]
    q = report["design"]["recommended_pair"]["predicted_area_ratio_change"]["D"]
    low, high = report["reference_fit_uncertainty"]["recommended_ratio_change_at_fit_sd"]
    assert low < q < high
    # The entire guarded window contains both CO lines.
    a = np.loadtxt(path / "D-02.csv", delimiter=",", skiprows=1)
    carbonyl = a[a[:, 0] < 2000]
    expected = report["points"][1]["D"]["bands"]["C=O"]
    assert np.trapezoid(carbonyl[:, 1], carbonyl[:, 0]) == pytest.approx(sum(expected["integrated_alpha_cm_2"]))
    before, after = path / lo["measurement"], path / hi["measurement"]
    conditions = [json.loads(p.read_text())["comparison_trace"]["condition"] for p in (before, after)]
    assert "pressure_bar" in condition_compatibility(*conditions)["mismatches"]
    change = write_ir_change(before, after, tmp_path / "change", window=(1740, 1860))
    assert change["after_minus_before"]["centroid_cm-1"] < 0
    assert "fwhm_cm-1" not in change["after_minus_before"]  # unresolved multiplet
    assert not change["cause_established"]


def test_retrospective_standard_pressure_and_scoring():
    scores = runpy.run_path(str(ROOT / "benchmarks/association/score.py"))["score"]()
    assert scores["models"]["A"]["dimer_error_cm_1"] is None
    assert scores["models"]["D"]["K_at_IR_standard"] == pytest.approx(1658.83, abs=.01)
    assert scores["models"]["D"]["splitting_error_cm_1"] == -1
    assert scores["relative_response"]["n_scored"] == 7


def test_black_band_refuses_a_finite_but_unreliable_absorbance(tmp_path):
    out = tmp_path / "opaque"
    result = CliRunner().invoke(app, ["predict", "CC(=O)O", "--pressure-torr", "1.5",
                                      "--path-length", "1000", "--assume-width", "3",
                                      "--resolution", ".5", "--output", str(out)])
    assert result.exit_code != 0 and "Saturated" in result.output, result.output
    assert not (out / "D-01.csv").exists()
