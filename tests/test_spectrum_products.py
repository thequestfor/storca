import json

import numpy as np
from typer.testing import CliRunner

from storca.cli import app
from storca.ir_contracts import build_experimental_condition, sha256_file
from storca.ir_evaluation import OBSERVABLE
from storca.ir_product import write_spectrum_products
from storca.spectrum import _write_ir_artifacts, load_completed_ir_records
from storca.runs import write_metadata


def test_condition_selects_liquid_sampling_and_spin_is_checked(tmp_path):
    runner = CliRunner()
    outcome = runner.invoke(app, ["spectrum", "--smiles", "CO", "--phase", "liquid",
                                  "--dry-run", "--output-dir", str(tmp_path)])
    assert outcome.exit_code == 0, outcome.output
    plan_path, = tmp_path.glob("*/spectrum-plan.json")
    plan = json.loads(plan_path.read_text())
    assert plan["spectrum_model"] == "experimental"
    assert plan["xtb_environment_sampling"]["requested"] is True

    radical = runner.invoke(app, ["spectrum", "--smiles", "[CH3]", "--dry-run",
                                   "--output-dir", str(tmp_path)])
    assert radical.exit_code == 2
    assert "Specify --multiplicity" in radical.output


def test_gas_product_flows_to_measured_and_intrinsic_comparisons(tmp_path):
    args = dict(phase="gas", measurement="gas-cell", apodization="gaussian",
                pressure_bar=1.0, path_length_mm=1.0, concentration_mol_L=0.04,
                composition={"O": 1.0})
    records = [{
        "index": 1, "temperature": 298.15, "energy": -76.0, "geometry_role": "optimized_minimum",
        "frequency_check": {"IsMinimum": True}, "ir_modes": [
            {"mode": 1, "freq": 1600.0, "intensity": 150.0},
        ],
    }]
    artifacts = _write_ir_artifacts(
        records, tmp_path, scale_factor=1, fwhm=15, spectrum_style="relative",
        max_absorbance=1, spectrum_model="experimental", practical_smiles="O",
        phase="gas", measurement="gas-cell", apodization="gaussian", residual_fwhm=20,
        experimental_condition_details={key: value for key, value in args.items()
                                        if key not in {"phase", "measurement", "apodization"}},
    )
    write_metadata(tmp_path, smiles="O", spectrum_model="experimental",
                   experimental_ir_profile=artifacts["experimental_profile"],
                   experimental_condition_contract=artifacts["experimental_condition_contract"],
                   fwhm_cm_1=15, scale_factor=1)
    products = write_spectrum_products(tmp_path, {**artifacts, "conformers": records})
    assert products["scope"] == "condition_modeled_isolated_conformers"
    assert products["physical"]["measurement_status"] == "modeled_transmission"
    measured = products["comparison_trace"]
    assert measured["spectrum"]["quantity"] == "absorbance"
    alpha = products["physical"]["intrinsic_trace"]
    assert alpha["spectrum"]["quantity"] == OBSERVABLE
    assert alpha["represented_population_fraction"] is None

    # Independent synthetic observations exercise the public post-processing handoff.
    def observation(trace, name):
        source = tmp_path / trace["spectrum"]["path"]
        values = np.loadtxt(source, delimiter=",", skiprows=1)
        values[:, 1] *= 1.1
        target = tmp_path / name
        np.savetxt(target, values, delimiter=",", comments="",
                   header="wavenumber_cm-1," + trace["spectrum"]["value_column"])
        return {"condition": trace["condition"], "spectrum": {
            **trace["spectrum"], "path": name, "sha256": sha256_file(target),
        }}

    runner = CliRunner()
    report = tmp_path / "spectrum-report.json"
    measured_manifest = tmp_path / "observed.json"
    measured_manifest.write_text(json.dumps({
        "schema_version": 1, "observed": observation(measured, "observed.csv"),
        "regions_cm-1": {"bend": [1450, 1750]}, "prominent_band_tolerance_cm-1": 20,
    }))
    comparison = tmp_path / "comparison.json"
    result = runner.invoke(app, ["ir-check", str(measured_manifest), "--prediction", str(report),
                                 "--relative-shape", "--output", str(comparison)])
    assert result.exit_code == 0, result.output
    result = json.loads(comparison.read_text())
    assert result["envelopes"][0]["comparison"]["status"] == "supports"
    assert not result["envelopes"][0]["comparison"]["absolute_area_comparison"]

    intrinsic_manifest = tmp_path / "intrinsic.json"
    intrinsic_manifest.write_text(json.dumps({
        "schema_version": 1, "reference": observation(alpha, "reference-alpha.csv"),
        "regions_cm-1": {"bend": [1450, 1750]},
    }))
    physical = tmp_path / "physical.json"
    result = runner.invoke(app, ["ir-evaluate-physical", str(intrinsic_manifest),
                                 "--prediction", str(report), "--output", str(physical)])
    assert result.exit_code == 0, result.output
    assert json.loads(physical.read_text())["status"] == "diagnostic_only"

    missed = {"index": 2, "frequency_check": None}
    products = write_spectrum_products(tmp_path, {**artifacts, "conformers": records + [missed]})
    assert products["physical"]["status"] == "requires_all_selected_gas_conformers"
    assert products["comparison_trace"]["spectrum"]["quantity"] == "relative_intensity"

    liquid = build_experimental_condition(phase="liquid", measurement="atr").as_dict()
    write_metadata(tmp_path, experimental_condition_contract=liquid)
    products = write_spectrum_products(tmp_path, {**artifacts, "conformers": records})
    assert products["physical"]["status"] == "requires_qualified_phase_population"


def test_retained_conformer_number_survives_a_missing_attempt(tmp_path):
    (tmp_path / "conformers" / "conf-002").mkdir(parents=True)
    (tmp_path / "selected-conformers.json").write_text(json.dumps({
        "conformers": [{"selected_position": 1}, {"selected_position": 2, "goat_degeneracy": 3}],
    }))
    recovered, = load_completed_ir_records(tmp_path)
    assert recovered["index"] == 2
    assert recovered["degeneracy"] == 3
