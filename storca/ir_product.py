"""Package spectrum outputs for reuse by the IR comparison workflow."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

from .ir_contracts import IntrinsicIRCondition, build_experimental_condition, sha256_file
from .ir_evaluation import OBSERVABLE
from .ir_measurement import InstrumentConfig, render_transmission


def _trace(path, condition, quantity, column, *, absolute=False):
    return {
        "spectrum": {
            "path": path.name,
            "sha256": sha256_file(path),
            "wavenumber_column": "wavenumber_cm-1",
            "value_column": column,
            "quantity": quantity,
            "intensity_basis": "absolute" if absolute else "as_reported",
        },
        "condition": condition,
    }


def _gas_optical_products(run_dir, metadata, condition, records):
    """Render an explicitly conditional isolated-gas ensemble on an absolute scale."""
    from .spectrum import build_physical_ir_spectrum, write_spectrum_csv, write_spectrum_plot

    concentration = condition["concentration_mol_L"]
    if condition["phase"] != "gas":
        return {"status": "requires_qualified_phase_population"}, None
    if concentration is None:
        return {"status": "requires_analyte_concentration"}, None
    expected = sorted((run_dir / "selected-conformers").glob("*.xyz"))
    if not expected:
        expected = sorted((run_dir / "initial-conformers").glob("*.xyz"))
    if (expected and {row["index"] for row in records} != set(range(1, len(expected) + 1))):
        return {"status": "requires_all_selected_gas_conformers"}, None
    if not records or any(
        (row.get("frequency_check") or {}).get("IsMinimum") is not True
        or not row.get("ir_modes")
        or not isinstance(row.get("weight"), (int, float))
        or not math.isfinite(row["weight"])
        or row["weight"] < 0
        for row in records
    ):
        return {"status": "requires_all_selected_gas_conformers"}, None
    if not math.isclose(sum(row["weight"] for row in records), 1.0, abs_tol=1e-8):
        return {"status": "incomplete_recorded_model_population"}, None

    profile = metadata.get("experimental_ir_profile") or {}
    line_width = profile.get("residual_fwhm_cm_1") or metadata["fwhm_cm_1"]
    measurement = condition["measurement"]
    resolution = min(1.0, measurement["resolution_cm_1"] / 4) if measurement["apodization"] == "gaussian" else 1.0
    modeled_records = [{**row, "population_weight": row["weight"]} for row in records]
    grid, alpha, _ = build_physical_ir_spectrum(
        modeled_records, concentration_mol_L=concentration,
        fwhm=line_width, scale_factor=metadata["scale_factor"], resolution=resolution,
    )
    intrinsic_condition = IntrinsicIRCondition(
        observable=OBSERVABLE, phase="gas", composition=condition["composition"],
        temperature_K=condition["temperature_K"], pressure_bar=condition["pressure_bar"],
    ).as_dict()
    alpha_path = write_spectrum_csv(run_dir / "spectrum-alpha.csv", grid, alpha, OBSERVABLE)
    coefficient = _trace(alpha_path, intrinsic_condition, OBSERVABLE, OBSERVABLE, absolute=True)
    # The population is complete only by construction within the retained model.
    # The physical evaluator separately requires a justified real-sample coverage.
    coefficient["represented_population_fraction"] = None
    result = {
        "status": "conditional_gas_absorption_coefficient",
        "population_model": "all_analyte_in_selected_isolated_conformers",
        "modeled_population_fraction": 1.0,
        "experimental_population_coverage": None,
        "line_shape": {"basis": "assumed_gaussian", "fwhm_cm-1": line_width},
        "intrinsic_trace": coefficient,
        "measurement_status": "requires_transmission_path_length",
    }
    if measurement["path_length_mm"] is None:
        return result, None
    if measurement["apodization"] != "gaussian":
        result["measurement_status"] = "requires_gaussian_instrument_model"
        return result, None
    rendered = render_transmission(
        grid, alpha, path_length_cm=measurement["path_length_mm"] / 10,
        instrument=InstrumentConfig(measurement["resolution_cm_1"]), condition=condition,
    )
    use = rendered.trusted_window & np.isfinite(rendered.measured_absorbance)
    # Dropping saturated interior samples would bridge a gap in a comparison.
    if np.count_nonzero(use) < 3 or not np.array_equal(use, rendered.trusted_window):
        result["measurement_status"] = "saturated_or_no_trusted_window"
        return result, None
    trace_path = write_spectrum_csv(
        run_dir / "spectrum-physical-absorbance.csv",
        grid[use], rendered.measured_absorbance[use], "absorbance",
    )
    plot_path = write_spectrum_plot(
        run_dir / "spectrum-physical-absorbance.png", grid[use], rendered.measured_absorbance[use],
        "Absorbance", title="Modeled gas-cell absorbance",
    )
    comparison = _trace(trace_path, condition, "absorbance", "absorbance", absolute=True)
    result.update(measurement_status="modeled_transmission", measured_trace=comparison,
                  measurement_plot=plot_path.name, measurement_provenance=rendered.provenance)
    return result, comparison


def write_spectrum_products(run_dir: Path, artifacts: dict) -> dict:
    """Index the final selected trace and emit physical results where supported."""
    run_dir = Path(run_dir)
    metadata = json.loads((run_dir / "metadata.json").read_text())
    condition = metadata.get("experimental_condition_contract") or build_experimental_condition(
        phase="unspecified", measurement="unspecified", temperature_K=metadata.get("temperature"),
    ).as_dict()
    profile = metadata.get("experimental_ir_profile") or {}
    if metadata["spectrum_model"] == "experimental":
        scope = "condition_modeled_local_environments" if profile.get("environment_source") else "condition_modeled_isolated_conformers"
    else:
        scope = "harmonic_conformers" if metadata["spectrum_model"] == "raw" else "practical_display"

    method = metadata.get("harmonic_method_profile") or {}
    continuum = method.get("continuum_solvent")
    if continuum:
        if (condition.get("phase") != "solution" or condition.get("solvent") != continuum
                or f"CPCM({continuum.upper()})" not in method.get("orca_keywords", [])):
            raise ValueError("Stored continuum profile and sample conditions disagree")
        scope = "condition_modeled_continuum_conformers"
    display = Path(artifacts["spectrum_csv"])
    with display.open(newline="") as handle:
        _, column = next(csv.reader(handle))
    comparison = _trace(display, condition, column, column) if column == "relative_intensity" else None
    transfer_path = run_dir / "frequency-transfer.json"
    transfer = json.loads(transfer_path.read_text()) if profile.get("environment_source") and transfer_path.is_file() else {}
    optical = {"status": "requires_explicit_gas_conditions"}
    if scope == "condition_modeled_isolated_conformers":
        optical, physical_comparison = _gas_optical_products(
            run_dir, metadata, condition, artifacts.get("conformers") or [],
        )
        if physical_comparison is not None:
            comparison = physical_comparison
    elif scope in {"condition_modeled_local_environments", "condition_modeled_continuum_conformers"}:
        optical = {"status": "requires_qualified_phase_population"}

    report = {
        "schema_version": 1,
        "kind": "storca_spectrum_products",
        "scope": scope,
        "status": "modeled",
        "smiles": metadata.get("smiles"),
        "condition": condition,
        "method": method,
        "continuum_scope": ("Dielectric response in Opt and Freq only. No specific solvent contacts or bulk populations."
                            if continuum else None),
        "display": {"path": display.name, "plot": Path(artifacts["spectrum_png"]).name,
                    "sha256": sha256_file(display), "column": column, "intensity_basis": "relative_display"},
        "evidence": {
            "calculation_plan": "spectrum-plan.json" if (run_dir / "spectrum-plan.json").is_file() else None,
            "conformers": "conformers.json" if (run_dir / "conformers.json").is_file() else None,
            "bands": "ensemble-bands.json" if scope.startswith("condition_modeled_") else None,
            "environment_width_status": metadata.get("environment_width_status") if profile.get("environment_source") else None,
            "environment_convergence": metadata.get("environment_convergence_status") if profile.get("environment_source") else None,
            "transfer_display_basis": transfer.get("display_basis"),
        },
        "physical": optical,
        "comparison_trace": comparison,
        "experimental_predictor_validated": False,
    }
    (run_dir / "spectrum-report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8",
    )
    return report
