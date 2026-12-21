"""Command-line interface for the STORCA molecular toolbox."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import shutil
from dataclasses import asdict
from pathlib import Path
from typing import Annotated, Optional

import typer

from .runs import create_run_directory, write_metadata
from .workflow import run_optimization_and_frequency
from src.orca_runner import find_orca, find_xtb

app = typer.Typer(help="Molecule reports and infrared spectroscopy.", no_args_is_help=True)


@app.command()
def doctor() -> None:
    """Check the Python toolbox and locate optional chemistry executables."""
    required_missing = []
    for name, module in (("RDKit", "rdkit"), ("NumPy", "numpy"), ("Matplotlib", "matplotlib")):
        if importlib.util.find_spec(module) is None:
            required_missing.append(name)
            typer.echo(f"Missing {name}")
        else:
            typer.echo(f"Ready   {name}")
    for name, locate in (("ORCA", find_orca), ("xTB", find_xtb)):
        try:
            path = locate()
        except RuntimeError as error:
            typer.echo(f"Optional {name}: {error}")
        else:
            typer.echo(f"Found   {name}: {path}")
    if required_missing:
        raise typer.Exit(1)


@app.command()
def molecule(
    smiles: Annotated[str, typer.Argument(help="Molecule as a SMILES string.")],
    output: Annotated[Optional[Path], typer.Option(help="Directory for the report and structure files.")] = None,
    lookup: Annotated[bool, typer.Option(help="Retrieve exact-identity PubChem information.")] = False,
    partner: Annotated[Optional[str], typer.Option(help="Optional second SMILES for curated precedent matching.")] = None,
) -> None:
    """Describe a molecule, generate structure files, and show reaction precedents."""
    from .molecule_report import build_molecule_report

    try:
        output_dir = output if output is not None else create_run_directory(Path("runs"), "molecule")
        result = build_molecule_report(smiles, output_dir, lookup=lookup, partner=partner)
    except (OSError, RuntimeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error
    typer.echo(f"Molecule: {result['description']['canonical_smiles']}")
    typer.echo(result["description"]["description"])
    for link in result["curated_spectral_links"]:
        typer.echo(f"{link['technique']} reference ({link['source']['name']}): {link['url']}")
    lookup_result = result["lookup"]
    if lookup_result["status"] == "matched":
        pubchem = lookup_result["record"]["pubchem"]
        typer.echo(f"PubChem {pubchem['cid']}: {pubchem['title'] or pubchem['record_url']}")
        for link in pubchem["spectral_links"]:
            typer.echo(f"{link['technique']} reference: {link['url']}")
    elif lookup:
        typer.echo(f"PubChem lookup: {lookup_result['status']}")
    for card in result["common_reactions"]["cards"]:
        typer.echo(f"Reaction precedent: {card['precedent']['source']['title']}")
    typer.echo(f"Report: {output_dir / 'molecule.json'}")


@app.command(name="ir-check")
def ir_check(
    manifest: Annotated[Path, typer.Argument(help="IR comparison manifest JSON.")],
    prediction: Annotated[Optional[Path], typer.Option(help="Use a spectrum-report.json or render.json for the predicted trace.")] = None,
    relative_shape: Annotated[bool, typer.Option(help="Normalize absorbance or relative traces for shape comparison only.")] = False,
    output: Annotated[Path, typer.Option(help="Destination for the comparison JSON.")] = Path("ir-report.json"),
) -> None:
    """Compare declared peak regions of a candidate and measured IR trace."""
    from .ir_report import write_ir_report

    try:
        report = write_ir_report(manifest, output, prediction_report=prediction, relative_shape=relative_shape)
    except (OSError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error
    typer.echo(f"Conditions: {report['conditions']['status']}")
    for envelope in report["envelopes"]:
        comparison = envelope["comparison"]
        typer.echo(f"{envelope['label']}: {comparison['status']} ({comparison['reason']})")
    typer.echo(f"IR comparison: {output}")


def _series(text):
    return None if text is None else [float(item) for item in text.split(",")]


def _gas_summary(report):
    if report["status"] == "planned":
        return
    if report["status"] != "conditional_estimate":
        typer.echo(report.get("reason", "No association estimate available."))
        raise typer.Exit(1)
    typer.echo("Conditional on the sampled singlet minima and ideal gas equilibrium.")
    cost=report["spending"]
    typer.echo(f'{cost["invocations"]} cumulative jobs, {len(cost["reused_attempts"])} reused, '
               f'{len(cost["failed_attempts"])} failed · {cost["charged_seconds"]:.1f} native seconds')
    for r in report["minima"]:
        binding = f'   electronic binding {r["binding_kJ_mol"]:.2f} kJ/mol' if r["size"] == 2 else ""
        typer.echo(f'Verified minimum {r["id"]}   {r["motif"]}{binding}')
    for block in report["series"]:
        th = block["thermochemistry"]
        typer.echo(f'{th["temperature_K"]:g} K   ΔG° {th["delta_G_kJ_mol"]:.2f} kJ/mol'
                   f'   ln K {th["ln_K"]:.3g} (1 atm)')
        if images := block["scenarios"].get("distinct_mirror_wells"):
            typer.echo(f'Unmatched mirror geometries for {", ".join(images["doubled_ids"])}. '
                       f'Counting each as a distinct well changes ln K by {images["delta_ln_K"]:+.3f}.')
        for pt in block["points"]:
            band = pt["bands"].get(block["focus"],{})
            frac = band.get("dimer_area_fraction")
            area = f'{frac:.1%} of {block["focus"]} area' if frac is not None else "band unresolved"
            typer.echo(f'  {pt["pressure_torr"]:.5g} Torr   {pt["fraction_of_units_paired"]:.1%} of units in dimers   {area}')
        design = block["design"]
        if pair := design.get("recommended_pair"):
            a,b = pair["pressures_torr"]
            typer.echo(f'Compare {a:g} and {b:g} Torr if resolved. {design["criterion"]}.')
        elif design["status"] == "no_usable_pair":
            typer.echo("No usable pair under the stated measurement limits.")
        if name := block["largest_tested_area_effect"]:
            effect = block["scenarios"][name]["max_change_in_dimer_area_fraction"]
            if block["scenarios"][name]["band_lost"]:
                typer.echo(f'Band assignment lost in scenario {name}.')
            else:
                typer.echo(f'Largest tested change in dimer area share {effect:.1%} ({name}).')
        typer.echo(block["next_calculation"])
    if report.get("scenario",{}).get("status") == "withheld":
        typer.echo("Instrument scenario withheld. " + report["scenario"]["reason"])
    typer.echo("Harmonic sticks. Unseen aggregates, method errors and linewidths remain unresolved.")


@app.command()
def predict(
    smiles: Annotated[str, typer.Argument(help="Monomer SMILES. Acetic acid has a bundled vapor model.")],
    output: Annotated[Optional[Path], typer.Option(help="Directory for the study.")] = None,
    temperature: Annotated[Optional[str], typer.Option(help="Temperature in K. Automatic studies also accept a comma-separated series.")] = None,
    pressure_torr: Annotated[Optional[str], typer.Option(help="Comma-separated monomer + dimer pressures in Torr.")] = None,
    loading_mm: Annotated[Optional[str], typer.Option("--loading-mM", help="Monomer equivalents (mmol/L) instead of pressures.")] = None,
    path_length: Annotated[Optional[float], typer.Option(help="Gas-cell path in mm (default 130).")] = None,
    assume_width: Annotated[Optional[float], typer.Option(help="Opt in to Gaussian molecular width scenario (FWHM in cm^-1).")] = None,
    resolution: Annotated[Optional[float], typer.Option(help="Gaussian instrument FWHM for that scenario (default 0.5 cm^-1).")] = None,
    model: Annotated[Optional[Path], typer.Option(help="Alternative species, thermochemistry and IR inputs in JSON.")] = None,
    plan: Annotated[bool, typer.Option("--plan", help="Generate gas association seeds with RDKit only.")] = False,
    compute: Annotated[bool, typer.Option("--compute", help="Allow bounded xTB and ORCA calculations.")] = False,
    resume: Annotated[Optional[Path], typer.Option(help="Reuse a plan or run. Needs --compute to launch missing jobs.")] = None,
    phase: Annotated[str, typer.Option(help="Only ideal gas equilibrium is supported.")] = "gas",
    band: Annotated[Optional[str], typer.Option(help="Band for area design, e.g. 'C=O stretch' for computation.")] = None,
    area_sd: Annotated[Optional[float], typer.Option(help="Independent integrated absorbance SD in cm^-1.")] = None,
    max_area: Annotated[Optional[float], typer.Option(help="Largest usable resolved area in cm^-1.")] = None,
) -> None:
    """Predict association and IR bands in a vapor from a model or from SMILES."""
    try:
        if phase != "gas":
            raise ValueError("Unsupported phase. Gas equilibrium cannot predict liquid or solution populations.")
        if plan or compute or resume is not None:
            if model is not None or (plan and (compute or resume is not None)) or (output and resume):
                raise ValueError("Use --plan, --compute, or --resume [--compute]. Omit --model and use --output only for new runs.")
            from .gas_workflow import run_study
            report, _ = run_study(smiles, resume or output or create_run_directory(Path("runs"),"gas"),
                compute=compute, resume=resume is not None, temperatures=_series(temperature),
                pressures=_series(pressure_torr),loadings=_series(loading_mm),path_mm=path_length,
                width=assume_width,resolution=resolution,area_sd=area_sd,max_area=max_area,focus=band,
                progress=typer.echo)
            _gas_summary(report)
            return
        from .association_report import write_study
        directory = output or create_run_directory(Path("runs"), "association")
        path_length = 130. if path_length is None else path_length
        report, seconds = write_study(
            smiles, directory, model_path=model, temperature=float(temperature) if temperature is not None else None,
            path_mm=path_length, pressures=_series(pressure_torr), loadings=_series(loading_mm),
            width=assume_width, resolution=resolution, area_sd=area_sd, max_area=max_area, focus=band)
    except (AttributeError, KeyError, OSError, TypeError, ValueError, ArithmeticError, RuntimeError) as error:
        raise typer.BadParameter(str(error)) from error
    typer.echo("Supplied association model · zero native calculations")
    typer.echo(f"{report['model']['name']} vapor   {report['temperature_K']:g} K   {path_length:g} mm")
    typer.echo("Fraction of monomer units in dimers     C = reference thermodynamics   D = theory")
    label = "Pressure, Torr" if report["control"] == "species_pressure_torr" else "Loading, mM"
    typer.echo(f"{label:>15}         C         D      Dimer share of modeled IR area (D)")
    for p in report["points"]:
        c, d = p["C"], p["D"]
        shares = "    ".join(f"{name} {v['dimer_area_fraction']:.1%}" for name, v in d["bands"].items())
        typer.echo(f"   {p['input']:>12.5g}  {c['fraction_of_units_paired']:9.1%} "
                   f"{d['fraction_of_units_paired']:9.1%}      {shares}")
    design = report["design"]
    if "recommended_pair" in design:
        p1, p2 = design["recommended_pair"]["pressures_torr"]
        typer.echo(f"Most sensitive pair for K under equal fractional precision: {p1:g} and {p2:g} Torr.")
        bound = design["recommended_pair"]["C_D_fractional_error_threshold_per_ratio"]
        typer.echo(f"Separating C and D point predictions requires <{bound:.2%} error per area ratio.")
        typer.echo("This precision target excludes uncertainty in the models and pressures.")
    if design := report.get("measurement_design"):
        if pair := design["recommended_pair"]:
            a,b = pair["pressures_torr"]
            typer.echo(f'With your area limits for {design["band"]}, compare {a:g} and {b:g} Torr if resolved.')
        else:
            typer.echo("No usable pair under both models and the supplied limits.")
    if "reference_fit_uncertainty" in report:
        typer.echo(f"NMR fit uncertainty in ln K (C only): {report['reference_fit_uncertainty']['sd_log_K']:.3f} SD.")
        if report["reference_fit_uncertainty"].get("theory_inside_fit_sensitivity"):
            typer.echo("The theory response lies within the reference fit's ±1 SD sensitivity range.")
    typer.echo("Dimerization changes the relative strengths of the two species' bands.")
    typer.echo("Selected harmonic modes only. No experimental line shape or accuracy claim.")
    if assume_width is not None:
        typer.echo(f"Additional Gaussian scenario assumes {assume_width:g} cm^-1 molecular width.")
    typer.echo(f"Offline calculation and plots in {seconds:.2f} s. Report: {directory / 'study.json'}")


@app.command(name="infer-association")
def infer_association(
    pressures: Annotated[str, typer.Argument(help="Low,high species pressures (Torr) at fixed temperature.")],
    ratios: Annotated[str, typer.Argument(help="Corresponding dimer/monomer integrated band area ratios.")],
    temperature: Annotated[float, typer.Option(min=0., help="Common temperature in kelvin.")],
    relative_bound: Annotated[Optional[float], typer.Option(help="Maximum fractional error per ratio (e.g. 0.05).")] = None,
    standard_torr: Annotated[float, typer.Option(help="Standard-state pressure (Torr).")] = 760.,
) -> None:
    """Infer dimensionless K with an unknown but constant band strength ratio."""
    from .association import infer_pair, _number
    try:
        p1, p2 = _series(pressures)
        r1, r2 = _series(ratios)
        result = infer_pair(p1, p2, r1, r2, standard=standard_torr, relative_bound=relative_bound)
        result.update(temperature_K=_number(temperature, "temperature"), pressures_torr=[p1, p2],
                      integrated_ratios=[r1, r2],
                      assumptions="Ideal 2M ⇌ D, exact pM+pD, resolved intrinsic areas, constant strength ratio at both pressures.")
    except (ValueError, ArithmeticError) as error:
        raise typer.BadParameter(str(error)) from error
    typer.echo(json.dumps(result, indent=2, allow_nan=False))


@app.command(name="ir-change")
def ir_change(
    before: Annotated[Path, typer.Argument(help="First trace descriptor or prediction report.")],
    after: Annotated[Path, typer.Argument(help="Second trace descriptor or prediction report.")],
    window: Annotated[str, typer.Option(help="Lower,upper wavenumbers in cm^-1.")],
    output: Annotated[Optional[Path], typer.Option(help="Directory for plots and signed after-minus-before differences.")] = None,
) -> None:
    """Measure a spectral change between two samples or instrument settings."""
    from .ir_change import write_ir_change
    try:
        low, high = _series(window)
        directory = output or create_run_directory(Path("runs"), "ir-change")
        result = write_ir_change(before, after, directory, window=(low, high))
    except (KeyError, TypeError, OSError, ValueError, ArithmeticError) as error:
        raise typer.BadParameter(str(error)) from error
    typer.echo(f"After minus before · {result['status'].replace('_', ' ')}")
    for name, value in result["after_minus_before"].items():
        if isinstance(value, (float, int)):
            typer.echo(f"{name}: {value:+.5g}")
    typer.echo(f"Report: {directory / 'change.json'}")


@app.command(name="isotope")
def isotope(
    hessian: Annotated[Path, typer.Argument(help="Unscaled ORCA .hess file from a molecular minimum.")],
    replace: Annotated[list[str], typer.Option("--replace", help="One-based atom number=mass number, e.g. 3=2 for H→D. Repeat for more sites.")],
    output: Annotated[Optional[Path], typer.Option(help="Directory for the matched IR sticks.")] = None,
) -> None:
    """Predict isotope shifts using a retained Hessian and dipole derivatives."""
    from .isotope import write_isotope
    try:
        directory = output or create_run_directory(Path("runs"), "isotope")
        report = write_isotope(hessian, replace, directory)
    except (ValueError, RuntimeError, OSError, ArithmeticError) as error:
        raise typer.BadParameter(str(error)) from error
    typer.echo("Largest harmonic shifts (cm^-1). Check mode overlaps for mixing.")
    for row in sorted(report["modes"], key=lambda item: abs(item["shift_cm_1"]), reverse=True)[:5]:
        typer.echo(f"{row['parent_cm_1']:.2f} → {row['isotope_cm_1']:.2f}   "
                   f"shift {row['shift_cm_1']:+.2f}   overlap {row['overlap']:.3f}")
    typer.echo(f"Parent replay max. difference {report['parent_max_error_cm_1']:.4g} cm^-1. No native jobs.")
    typer.echo(f"Report: {directory / 'isotope.json'}")


@app.command(name="ir-design")
def ir_design(
    manifest: Annotated[Path, typer.Argument(help="Gas-cell impurity, calibration, noise and setup manifest.")],
    output: Annotated[Path, typer.Option(help="Destination for the design report.")] = Path("ir-design.json"),
) -> None:
    """Rank gas-cell FTIR settings for detecting a specified impurity."""
    from .ir_design import write_ir_design

    try:
        report = write_ir_design(manifest, output)
    except (KeyError, OSError, TypeError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error
    typer.echo(f"Design decision: {report['status'].replace('_', ' ')}")
    for setup in report["setups"]:
        if "target" in setup:
            qualifier = f"{setup['target']['power']:.1%} modeled power lower bound"
        else:
            qualifier = "insufficient usable channels"
        typer.echo(f"{setup['name']} ({setup['path_length_mm']:g} mm): {qualifier}")
    if report["recommended_setup"]:
        typer.echo(f"Recommended setup under the declared model: {report['recommended_setup']}")
    typer.echo(f"Design report: {output}")


@app.command(name="ir-render")
def ir_render(
    manifest: Annotated[Path, typer.Argument(help="Physical spectrum and measurement settings JSON.")],
    output: Annotated[Path, typer.Option(help="Directory for the rendered trace and evidence.")] = Path("ir-render"),
) -> None:
    """Render a retained physical IR trace as transmission or ATR."""
    from .ir_render import write_ir_render

    try:
        report = write_ir_render(manifest, output)
    except (OSError, ValueError, RuntimeError) as error:
        raise typer.BadParameter(str(error)) from error
    typer.echo(f"Physical IR rendering: {report['status']}")
    typer.echo(f"Render report: {output / 'render.json'}")


@app.command(name="ir-evaluate-physical")
def ir_evaluate_physical(
    manifest: Annotated[Path, typer.Argument(help="Absolute absorption comparison manifest JSON.")],
    prediction: Annotated[Optional[Path], typer.Option(help="Use the intrinsic coefficient from spectrum-report.json.")] = None,
    output: Annotated[Path, typer.Option(help="Destination for the absolute coefficient comparison.")] = Path("physical-ir-report.json"),
) -> None:
    """Compare absolute sample absorption coefficients without fitting."""
    from .ir_evaluation import write_evaluation

    try:
        report = write_evaluation(manifest, output, prediction_report=prediction)
    except (KeyError, TypeError, OSError, ValueError, RuntimeError) as error:
        raise typer.BadParameter(str(error)) from error
    typer.echo(f"Physical IR comparison: {report['status']}")
    typer.echo(f"Report: {output}")


def _report_spectrum_products(run_dir: Path, result: dict) -> None:
    from .ir_product import write_spectrum_products

    report = write_spectrum_products(run_dir, result)
    typer.echo(f"Spectrum scope: {report['scope'].replace('_', ' ')}")
    typer.echo(f"Spectrum report: {run_dir / 'spectrum-report.json'}")
    physical = report["physical"]
    if "intrinsic_trace" in physical:
        typer.echo(f"Absorption coefficient: {run_dir / physical['intrinsic_trace']['spectrum']['path']}")
    if report["scope"] == "condition_modeled_local_environments":
        evidence = report["evidence"]
        if evidence["environment_convergence"]:
            typer.echo(f"Environment convergence: {evidence['environment_convergence']}")
    if "measured_trace" in physical:
        typer.echo(f"Modeled absorbance: {run_dir / physical['measured_trace']['spectrum']['path']}")


@app.command(name="direct-local-dft", hidden=True)
def direct_local_dft(
    run_dir: Annotated[Path, typer.Option(help="Existing six-representative spectrum run.")],
    nist_reference: Annotated[Optional[Path], typer.Option(help="Condition-compatible NIST/reference spectrum CSV.")] = None,
    baseline_spectrum: Annotated[Optional[Path], typer.Option(help="Existing isolated-cluster baseline CSV.")] = None,
    reference_condition: Annotated[Optional[Path], typer.Option(help="Reference intrinsic condition JSON.")] = None,
    baseline_condition: Annotated[Optional[Path], typer.Option(help="Baseline intrinsic condition JSON.")] = None,
    maximum_invocations: Annotated[int, typer.Option(min=1, help="Hard cap for additional ORCA gradient processes.")] = 24,
    cores: Annotated[int, typer.Option(min=1, help="Cores per ORCA gradient invocation.")] = 8,
    execute: Annotated[bool, typer.Option(help="Execute approved ORCA jobs; otherwise write only the fail-closed plan.")] = False,
) -> None:
    """Plan or execute the six-representative direct local-DFT gate."""
    from .direct_local_dft import (
        plan_six_representative_direct_local_dft,
        run_six_representative_direct_local_dft,
    )
    conformers_path = run_dir / "clusters" / "conformers.json"
    if not conformers_path.is_file():
        raise typer.BadParameter(f"Environment conformers not found: {conformers_path}")
    if execute:
        from .spectroscopy_runtime import gradient_runtime

        result = run_six_representative_direct_local_dft(
            run_dir, maximum_additional_orca_invocations=maximum_invocations,
            ncores=cores, nist_reference_csv=nist_reference,
            baseline_spectrum_csv=baseline_spectrum,
            reference_condition=json.loads(reference_condition.read_text()) if reference_condition else None,
            baseline_condition=json.loads(baseline_condition.read_text()) if baseline_condition else None,
            campaign_runtime=gradient_runtime(run_dir, "direct-local-dft", maximum_invocations, cores),
        )
    else:
        result = plan_six_representative_direct_local_dft(
            json.loads(conformers_path.read_text()),
            maximum_additional_orca_invocations=maximum_invocations,
        )
        path = run_dir / "direct-local-dft-plan.json"
        path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        result["artifact"] = str(path)
    typer.echo(f"Direct local-DFT status: {result['status']}")
    typer.echo(f"Artifact: {result.get('artifact', '')}")


@app.command(name="spectroscopy-gate-status", hidden=True)
def spectroscopy_gate_status(
    run_dir: Annotated[Path, typer.Option(help="Spectrum run containing retained gate artifacts.")],
) -> None:
    """Report which, if any, expensive spectroscopy stage is authorized next."""
    from .spectroscopy_gates import evaluate_spectroscopy_gate_sequence
    result = evaluate_spectroscopy_gate_sequence(run_dir)
    typer.echo(f"Gate state: {result['state']}")
    typer.echo(f"Authorized next stage: {result['authorized_next_expensive_stage'] or 'none'}")
    typer.echo(f"Artifact: {result['artifact']}")


@app.command(name="bulk-methanol-box", hidden=True)
def bulk_methanol_box(
    output_dir: Annotated[Path, typer.Option(help="Directory for the periodic-box artifacts.")],
    molecules: Annotated[int, typer.Option(min=1)] = 216,
    density: Annotated[float, typer.Option(min=0.001)] = 0.7866,
    seed: Annotated[int, typer.Option()] = 1,
) -> None:
    """Build a seeded periodic methanol starting box at the declared density."""
    from .bulk_embedding import BulkEmbeddingConfig, build_periodic_methanol_box
    result = build_periodic_methanol_box(
        output_dir,
        config=BulkEmbeddingConfig(molecule_count=molecules, density_g_cm3=density),
        seed=seed,
    )
    typer.echo(f"Periodic box: {result['artifact']}")


def _input_xyz(
    xyz_file: Optional[Path], smiles: Optional[str], run_dir: Path
) -> Path:
    if bool(xyz_file) == bool(smiles):
        raise typer.BadParameter("Provide exactly one of an XYZ file or --smiles.")
    if xyz_file:
        if not xyz_file.is_file():
            raise typer.BadParameter(f"XYZ file not found: {xyz_file}")
        target = run_dir / "input.xyz"
        shutil.copy2(xyz_file, target)
        return target

    try:
        from src.molecule_tools import sanitize_smiles, smiles_to_xyz
    except ImportError as error:
        raise typer.BadParameter("SMILES input requires RDKit. Reinstall STORCA to restore its Python dependencies.") from error
    canonical_smiles = sanitize_smiles(smiles or "")
    target = run_dir / "input.xyz"
    smiles_to_xyz(canonical_smiles, target)
    return target


@app.command()
def run(
    xyz_file: Annotated[Optional[Path], typer.Argument(help="Input XYZ geometry.")] = None,
    smiles: Annotated[Optional[str], typer.Option(help="SMILES input.")] = None,
    output_dir: Annotated[Path, typer.Option(help="Parent directory for calculation runs.")] = Path("runs"),
    name: Annotated[Optional[str], typer.Option(help="Name used for the run directory.")] = None,
    charge: Annotated[int, typer.Option(help="Molecular charge.")] = 0,
    multiplicity: Annotated[int, typer.Option(help="Spin multiplicity.")] = 1,
    cores: Annotated[int, typer.Option(min=1, help="ORCA CPU cores.")] = 1,
    skip_frequency: Annotated[bool, typer.Option(help="Run optimization only.")] = False,
) -> None:
    """Optimize a molecule, then calculate vibrational frequencies."""
    if multiplicity < 1:
        raise typer.BadParameter("Multiplicity must be at least 1.")
    source_name = name or (xyz_file.stem if xyz_file else "smiles")
    run_dir = create_run_directory(output_dir, source_name)
    try:
        from .methods import harmonic_method_profile

        input_xyz = _input_xyz(xyz_file, smiles, run_dir)
        write_metadata(
            run_dir,
            source_xyz=str(xyz_file) if xyz_file else None,
            smiles=smiles,
            harmonic_method_profile=harmonic_method_profile(),
            vibrational_treatment="harmonic" if not skip_frequency else "not_requested",
        )
        result = run_optimization_and_frequency(
            input_xyz,
            run_dir,
            charge=charge,
            multiplicity=multiplicity,
            ncores=cores,
            run_frequency=not skip_frequency,
        )
    except Exception:
        typer.echo(f"Run directory retained for diagnosis: {run_dir}", err=True)
        raise

    typer.echo(f"Run completed: {run_dir}")
    typer.echo(f"Optimized geometry: {result['optimized_xyz']}")
    if "frequency_check" in result:
        check = result["frequency_check"]
        typer.echo(f"True minimum: {check['IsMinimum']}")
        typer.echo(f"Imaginary frequencies: {check['NumImaginary']}")


@app.command()
def describe(
    smiles: Annotated[str, typer.Option(help="SMILES input.")],
    json_output: Annotated[Optional[Path], typer.Option(help="Optional machine-readable description JSON.")] = None,
) -> None:
    """Describe a molecule locally from RDKit; no network lookup is performed."""
    try:
        from .describe import describe_smiles, description_lines
        result = describe_smiles(smiles)
    except ImportError as error:
        raise typer.BadParameter("Molecule descriptions require RDKit. Reinstall STORCA to restore its Python dependencies.") from error
    except ValueError as error:
        raise typer.BadParameter(str(error)) from error
    for line in description_lines(result):
        typer.echo(line)
    typer.echo(f"Description: {result['description']}")
    if json_output:
        json_output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        typer.echo(f"JSON: {json_output}")


@app.command()
def structure(
    smiles: Annotated[str, typer.Option(help="SMILES input.")],
    output_dir: Annotated[Path, typer.Option(help="Parent directory for molecule records.")] = Path("runs"),
    name: Annotated[Optional[str], typer.Option(help="Name used for the record directory.")] = None,
) -> None:
    """Create local 2D/3D structure artifacts and a provenance-labelled record."""
    from .structure import build_structure_artifacts

    run_dir = create_run_directory(output_dir, name or "molecule")
    try:
        result = build_structure_artifacts(smiles, run_dir)
        write_metadata(
            run_dir, workflow="local_structure_record",
            smiles=result["description"]["canonical_smiles"],
            network_accessed=False, status="completed",
            molecule_record=result["record_json"],
        )
    except (ImportError, ValueError, RuntimeError) as error:
        raise typer.BadParameter(str(error)) from error
    typer.echo(f"Molecule record: {result['record_json']}")
    typer.echo(f"2D depiction: {result['artifacts']['structure_png']}")
    typer.echo(f"Initial 3D geometry: {result['artifacts']['initial_xyz']}")


@app.command()
def enrich(
    smiles: Annotated[str, typer.Option(help="SMILES input.")],
    source: Annotated[str, typer.Option(help="External source; currently only pubchem.")] = "pubchem",
    json_output: Annotated[Path, typer.Option(help="Source-labelled enrichment JSON.")] = Path("enrichment.json"),
    synonym_limit: Annotated[int, typer.Option(min=0, max=100)] = 10,
    timeout: Annotated[float, typer.Option(min=1.0, max=60.0)] = 10.0,
) -> None:
    """Explicitly look up compound identifiers/properties from an external source."""
    if source.lower() != "pubchem":
        raise typer.BadParameter("Only source='pubchem' is currently supported")
    from .enrich import enrich_pubchem, write_enrichment

    try:
        result = enrich_pubchem(smiles, timeout_seconds=timeout, synonym_limit=synonym_limit)
    except (ImportError, ValueError, RuntimeError) as error:
        raise typer.BadParameter(str(error)) from error
    write_enrichment(json_output, result)
    data = result["pubchem"]
    typer.echo(f"PubChem CID: {data['cid']}")
    typer.echo(f"Name: {data['iupac_name'] or data['title'] or 'not supplied'}")
    typer.echo("Network source: PubChem PUG REST (not a safety assessment)")
    typer.echo(f"JSON: {json_output}")


@app.command()
def spectrum(
    smiles: Annotated[str, typer.Option(help="SMILES input.")],
    output_dir: Annotated[Path, typer.Option(rich_help_panel="Compute and outputs", help="Parent directory for spectrum runs.")] = Path("runs"),
    name: Annotated[Optional[str], typer.Option(rich_help_panel="Compute and outputs", help="Name used for the run directory.")] = None,
    charge: Annotated[Optional[int], typer.Option(rich_help_panel="Advanced model settings", help="Charge of the SMILES, inferred if omitted.")] = None,
    multiplicity: Annotated[Optional[int], typer.Option(rich_help_panel="Advanced model settings", min=1, help="Spin multiplicity for open-shell species.")] = None,
    cores: Annotated[int, typer.Option(rich_help_panel="Compute and outputs", min=1, help="ORCA CPU cores.")] = 1,
    temperature: Annotated[float, typer.Option(rich_help_panel="Sample and measurement", min=1.0, help="Boltzmann temperature in K.")] = 298.15,
    pressure: Annotated[Optional[float], typer.Option(rich_help_panel="Sample and measurement", min=0.000001, help="Sample pressure in bar when known.")] = None,
    conformer_engine: Annotated[str, typer.Option(rich_help_panel="Advanced model settings", help="Conformer engine: goat (recommended) or rdkit.")] = "goat",
    initial_conformers: Annotated[int, typer.Option(rich_help_panel="Compute and outputs", min=1, help="RDKit conformers to generate in fallback mode.")] = 20,
    max_conformers: Annotated[int, typer.Option(rich_help_panel="Compute and outputs", min=1, help="Maximum conformers sent to ORCA frequencies.")] = 10,
    goat_population: Annotated[float, typer.Option(rich_help_panel="Advanced model settings", min=0.01, max=1.0, help="Cumulative GOAT population to retain.")] = 0.95,
    scale_factor: Annotated[Optional[float], typer.Option(rich_help_panel="Advanced model settings", min=0.1, max=1.2, help="Harmonic scale-factor override; otherwise use --method-profile.")] = None,
    method_profile: Annotated[str, typer.Option(rich_help_panel="Advanced model settings", help="Named harmonic method/scale-factor profile.")] = "b3lyp-def2-svp",
    fwhm: Annotated[float, typer.Option(rich_help_panel="Advanced model settings", min=1.0, help="Gaussian band width (FWHM) in cm^-1.")] = 15.0,
    spectrum_model: Annotated[Optional[str], typer.Option(rich_help_panel="Advanced model settings", help="Expert override: raw, practical, or experimental.")] = None,
    spectrum_style: Annotated[str, typer.Option(rich_help_panel="Advanced model settings", help="Relative intensity or legacy normalized absorbance/transmittance display.")] = "relative",
    max_absorbance: Annotated[float, typer.Option(rich_help_panel="Advanced model settings", min=0.01, help="Deepest plotted absorbance for transmittance display.")] = 1.0,
    phase: Annotated[Optional[str], typer.Option(rich_help_panel="Sample and measurement", help="Set sample phase to request condition modeling: gas, solution, liquid, or solid.")] = None,
    measurement: Annotated[str, typer.Option(rich_help_panel="Sample and measurement", help="Measurement for experimental model: auto, ATR, transmission, or gas-cell.")] = "auto",
    solvent: Annotated[Optional[str], typer.Option(rich_help_panel="Sample and measurement", help="Solvent metadata, or 'neat' for a pure liquid.")] = None,
    cpcm: Annotated[Optional[str], typer.Option(rich_help_panel="Sample and measurement", help="Use continuum solvation for Opt and Freq (water, ethanol, methanol or acetonitrile).")] = None,
    composition: Annotated[Optional[str], typer.Option(rich_help_panel="Sample and measurement", help="JSON mapping of component identities to nonnegative fractions.")] = None,
    concentration: Annotated[Optional[float], typer.Option(rich_help_panel="Sample and measurement", min=0.000001, help="Analyte concentration in mol/L when known.")] = None,
    path_length: Annotated[Optional[float], typer.Option(rich_help_panel="Sample and measurement", min=0.000001, help="Transmission or gas-cell path length in mm.")] = None,
    atr_crystal: Annotated[Optional[str], typer.Option(rich_help_panel="Sample and measurement", help="ATR crystal material when known.")] = None,
    atr_incidence_angle: Annotated[Optional[float], typer.Option(rich_help_panel="Sample and measurement", min=0.1, max=89.9, help="ATR incidence angle in degrees.")] = None,
    sample_refractive_index: Annotated[Optional[float], typer.Option(rich_help_panel="Sample and measurement", min=0.000001, help="Sample refractive index for ATR rendering when known.")] = None,
    instrument_resolution: Annotated[float, typer.Option(rich_help_panel="Sample and measurement", min=0.1, help="Nominal FTIR resolution in cm^-1.")] = 4.0,
    apodization: Annotated[Optional[str], typer.Option(rich_help_panel="Sample and measurement", help="Instrument line shape: gaussian, triangular, or happ-genzel.")] = None,
    residual_fwhm: Annotated[Optional[float], typer.Option(rich_help_panel="Advanced model settings", min=0.1, help="Residual physical linewidth; defaults by phase.")] = None,
    fidelity: Annotated[str, typer.Option(rich_help_panel="Compute and outputs", help="Experimental fidelity: fast, auto, or balanced.")] = "auto",
    max_clusters: Annotated[int, typer.Option(rich_help_panel="Compute and outputs", min=1, help="Maximum sampled environments sent to ORCA.")] = 7,
    cluster_energy_window: Annotated[float, typer.Option(rich_help_panel="Advanced model settings", min=0.1, help="Deprecated legacy force-field screening setting; retained for CLI compatibility.")] = 5.0,
    max_orca_jobs: Annotated[int, typer.Option(rich_help_panel="Compute and outputs", min=1, help="Hard cap across monomer and cluster frequency jobs.")] = 12,
    local_mode_orca_invocations: Annotated[int, typer.Option(rich_help_panel="Compute and outputs", min=0, help="Additional explicit hard cap for ORCA local-mode gradient process invocations; zero disables fallback execution.")] = 0,
    dry_run: Annotated[bool, typer.Option(rich_help_panel="Compute and outputs", help="Write and print the adaptive calculation plan without running ORCA.")] = False,
) -> None:
    """Compute harmonic IR from a SMILES, with optional sample conditions."""
    if cpcm is not None:
        cpcm = cpcm.strip().lower()
        if cpcm not in {"water", "ethanol", "methanol", "acetonitrile"}:
            raise typer.BadParameter("CPCM supports water, ethanol, methanol or acetonitrile")
        if ((phase or "solution").lower() != "solution" or (solvent or cpcm).lower() != cpcm
                or (spectrum_model or "experimental").lower() != "experimental"):
            raise typer.BadParameter("CPCM needs a consistent solution phase, solvent and condition-aware model")
        phase, solvent = "solution", cpcm
    wants_conditions = phase is not None or any(value is not None for value in (
        pressure, solvent, composition, concentration, path_length, atr_crystal,
        atr_incidence_angle, sample_refractive_index,
    )) or measurement != "auto"
    if phase is None and wants_conditions and spectrum_model != "experimental":
        raise typer.BadParameter("Declare --phase when supplying sample or measurement settings.")
    spectrum_model = (spectrum_model or ("experimental" if wants_conditions else "raw")).lower()
    phase = (phase or ("liquid" if spectrum_model == "experimental" else "gas")).lower()
    apodization = (apodization or ("gaussian" if phase == "gas" and concentration is not None
                                   else "happ-genzel")).lower()
    if phase not in {"gas", "solution", "liquid", "solid"}:
        raise typer.BadParameter("Phase must be gas, solution, liquid, or solid.")
    try:
        from src.molecule_tools import sanitize_smiles, smiles_to_conformers, smiles_to_xyz
        from .methods import harmonic_method_profile, resolve_scale_factor
        from .spectrum import run_goat_search, run_ir_spectrum
    except ImportError as error:
        raise typer.BadParameter("Spectrum calculations require RDKit. Reinstall STORCA to restore its Python dependencies.") from error

    run_dir = create_run_directory(output_dir, name or "spectrum")
    try:
        profile = harmonic_method_profile(method_profile)
        if cpcm:
            profile["orca_keywords"] = [*profile["orca_keywords"], f"CPCM({cpcm.upper()})"]
            profile["continuum_solvent"] = cpcm
        resolved_scale_factor, scale_factor_source = resolve_scale_factor(method_profile, scale_factor)
        canonical_smiles = sanitize_smiles(smiles)
        from rdkit import Chem
        molecule = Chem.MolFromSmiles(canonical_smiles)
        if len(Chem.GetMolFrags(molecule)) != 1:
            raise typer.BadParameter("Spectrum requires one connected species. Run molecule to describe mixtures.")
        if any(atom.GetIsotope() for atom in molecule.GetAtoms()):
            raise typer.BadParameter("XYZ generation loses isotope masses. Use isotope on a retained parent Hessian.")
        graph_charge = Chem.GetFormalCharge(molecule)
        if charge is not None and charge != graph_charge:
            raise typer.BadParameter("Charge disagrees with the SMILES. Specify the intended ion in the SMILES.")
        charge = graph_charge
        electrons = sum(atom.GetAtomicNum() for atom in Chem.AddHs(molecule).GetAtoms()) - charge
        radical = any(atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms())
        if multiplicity is None and (radical or electrons % 2):
            raise typer.BadParameter("Specify --multiplicity for an open-shell species.")
        multiplicity = 1 if multiplicity is None else multiplicity
        if (electrons - (multiplicity - 1)) % 2 or not 1 <= multiplicity <= electrons + 1:
            raise typer.BadParameter("Multiplicity is incompatible with the molecular electron count.")
        try:
            composition_map = json.loads(composition) if composition else {}
        except json.JSONDecodeError as error:
            raise typer.BadParameter("--composition must be a JSON object") from error
        if not isinstance(composition_map, dict):
            raise typer.BadParameter("--composition must be a JSON object")
        if not composition_map and phase in {"gas", "liquid"}:
            composition_map = {canonical_smiles: 1.0}
        resolved_solvent = solvent or ("neat" if phase.lower() == "liquid" else None)
        experimental_condition_details = {
            "pressure_bar": pressure,
            "composition": composition_map,
            "solvent": resolved_solvent,
            "concentration_mol_L": concentration,
            "path_length_mm": path_length,
            "atr_crystal": atr_crystal,
            "atr_incidence_angle_degrees": atr_incidence_angle,
            "sample_refractive_index": sample_refractive_index,
        }
        engine = conformer_engine.lower()
        if engine not in {"goat", "rdkit"}:
            raise typer.BadParameter("Conformer engine must be 'goat' or 'rdkit'.")
        if spectrum_model not in {"raw", "practical", "experimental"}:
            raise typer.BadParameter("spectrum_model must be 'raw', 'practical', or 'experimental'.")
        if spectrum_model == "experimental":
            from .experimental_ir import resolve_experimental_profile
            from .ir_contracts import build_experimental_condition
            try:
                measurement_profile = resolve_experimental_profile(
                    phase=phase, measurement=measurement,
                    instrument_resolution_cm_1=instrument_resolution,
                    apodization=apodization, residual_fwhm_cm_1=residual_fwhm,
                )
                build_experimental_condition(
                    phase=measurement_profile.phase,
                    measurement=measurement_profile.measurement,
                    temperature_K=temperature,
                    resolution_cm_1=measurement_profile.instrument_resolution_cm_1,
                    apodization=measurement_profile.apodization,
                    **experimental_condition_details,
                )
            except ValueError as error:
                raise typer.BadParameter(str(error)) from error
        fidelity = fidelity.lower()
        if fidelity not in {"fast", "auto", "balanced"}:
            raise typer.BadParameter("fidelity must be 'fast', 'auto', or 'balanced'; VPT2 and dynamics are not implemented yet.")
        from .cluster_ir import dimer_sampling_plan
        from .environment_selection import allocate_orca_budget, select_xtb_environment_representatives
        from .environment_convergence import EnvironmentConvergenceConfig, convergence_schedule
        from .xtb_sampling import sample_xtb_dimer_environments, xtb_sampling_defaults
        from .xtb_trajectory import xtb_trajectory_defaults
        cluster_plan = dimer_sampling_plan(
            canonical_smiles, phase=phase.lower(), charge=charge, multiplicity=multiplicity,
        )
        requested_clusters = (
            spectrum_model == "experimental" and fidelity in {"auto", "balanced"}
            and phase == "liquid" and resolved_solvent == "neat"
            and set(composition_map) == {canonical_smiles} and cluster_plan["eligible"]
        )
        orca_allocation = allocate_orca_budget(
            fidelity=fidelity, max_conformers=max_conformers,
            max_environments=max_clusters, max_orca_jobs=max_orca_jobs,
            environment_eligible=requested_clusters,
        )
        effective_max_conformers = orca_allocation["maximum_monomer_jobs"]
        xtb_environment_plan = xtb_sampling_defaults(fidelity)
        plan = {
            "schema_version": 1,
            "smiles": canonical_smiles,
            "charge": charge,
            "multiplicity": multiplicity,
            "phase": phase if spectrum_model == "experimental" else "unspecified",
            "spectrum_model": spectrum_model,
            "fidelity": fidelity,
            "experimental_condition_details": experimental_condition_details,
            "harmonic_method_profile": profile,
            "environment_scope": ("CPCM for optimization and frequencies only. Initial seeds lack solvent. "
                                  "No explicit solvent, solvent spectrum or solution population validation."
                                  if cpcm else "Solvent labels alone do not change the electronic calculation."),
            "maximum_monomer_jobs": effective_max_conformers,
            "maximum_cluster_jobs": orca_allocation["reserved_environment_jobs"],
            "maximum_total_orca_jobs": max_orca_jobs,
            "maximum_local_mode_orca_invocations": local_mode_orca_invocations,
            "orca_allocation": orca_allocation,
            "dimer_sampling": cluster_plan,
            "dimer_sampling_requested": requested_clusters,
            "xtb_environment_sampling": {
                **xtb_environment_plan,
                "requested": requested_clusters,
                "xtb_sampling_orca_jobs_consumed": 0,
                "representative_orca_jobs_reserved": orca_allocation["reserved_environment_jobs"],
                "representative_selection": "mode_class_coverage_then_frequency_geometry_diversity",
                "include_trimers": bool(cluster_plan.get("trimer_eligible")),
            },
            "xtb_trajectory_sampling": {
                **xtb_trajectory_defaults(fidelity),
                "temperature_K": temperature,
                "requested": requested_clusters,
                "seed_source": "diverse_restrained_xtb_optimized_strata",
                "snapshot_use": "decorrelated_occupancy_weighted_environment_ensemble",
            },
            "adaptive_environment_convergence": {
                "requested": requested_clusters,
                "configuration": asdict(EnvironmentConvergenceConfig()),
                "cumulative_batch_schedule": convergence_schedule(
                    fidelity, orca_allocation["reserved_environment_jobs"],
                ),
            },
            "unimplemented_tiers": ["microsolvation", "VPT2", "unrestrained_bulk_dynamics", "AIMD"],
        }
        plan_path = run_dir / "spectrum-plan.json"
        plan_path.write_text(json.dumps(plan, indent=2, sort_keys=True) + "\n")
        if dry_run:
            write_metadata(run_dir, workflow="ir_spectrum", smiles=canonical_smiles,
                           calculation_plan=str(plan_path), status="planned_not_run")
            typer.echo(json.dumps(plan, indent=2, sort_keys=True))
            typer.echo(f"Plan: {plan_path}")
            return
        seed_xyz = run_dir / "seed.xyz"
        smiles_to_xyz(canonical_smiles, seed_xyz)
        if engine == "goat":
            xyz_paths = run_goat_search(
                seed_xyz, run_dir, charge=charge, multiplicity=multiplicity,
                ncores=cores, population_cutoff=goat_population,
                max_conformers=effective_max_conformers, progress=typer.echo,
            )
        else:
            initial_dir = run_dir / "initial-conformers"
            xyz_paths = smiles_to_conformers(canonical_smiles, initial_dir, n_confs=initial_conformers, max_confs=effective_max_conformers)
            write_metadata(run_dir, conformer_engine="rdkit", smiles=canonical_smiles, initial_conformers=len(xyz_paths))
        cluster_paths: list[Path] = []
        xtb_sampling_records: list[dict] = []
        xtb_frequency_records: list[dict] = []
        xtb_sampling_manifest: Path | None = None
        environment_selection_error: str | None = None
        if requested_clusters:
            try:
                xtb_sampling_records, xtb_sampling_manifest = sample_xtb_dimer_environments(
                    canonical_smiles, run_dir, fidelity=fidelity,
                    monomer_xyz=xyz_paths[0], charge=charge, multiplicity=multiplicity,
                    ncores=cores, progress=typer.echo,
                    include_trimers=bool(cluster_plan.get("trimer_eligible")),
                )
                retained_xtb = sum(
                    record.get("sampling_status") == "retained"
                    for record in xtb_sampling_records
                )
                typer.echo(
                    f"Retained {retained_xtb}/{len(xtb_sampling_records)} restrained xTB environments: "
                    f"{xtb_sampling_manifest}"
                )
                try:
                    from .xtb_trajectory import sample_restrained_xtb_trajectories
                    trajectory_records, trajectory_manifest = sample_restrained_xtb_trajectories(
                        xtb_sampling_records, run_dir, fidelity=fidelity, charge=charge,
                        multiplicity=multiplicity, ncores=cores, temperature_K=temperature,
                        progress=typer.echo,
                    )
                    xtb_sampling_records = trajectory_records
                    typer.echo(
                        f"Retained {len(trajectory_records)} decorrelated restrained-xTB "
                        f"trajectory snapshots: {trajectory_manifest}"
                    )
                except Exception as trajectory_error:
                    write_metadata(
                        run_dir, xtb_trajectory_sampling_status="failed_static_fallback",
                        xtb_trajectory_sampling_error=str(trajectory_error),
                    )
                    typer.echo(
                        "Restrained xTB trajectory sampling failed; using the retained static "
                        f"coverage ensemble ({trajectory_error})", err=True,
                    )
                from .xtb_frequencies import sample_xtb_snapshot_frequencies
                xtb_frequency_records, frequency_manifest = sample_xtb_snapshot_frequencies(
                    xtb_sampling_records, run_dir, charge=charge,
                    multiplicity=multiplicity, ncores=cores, progress=typer.echo,
                )
                typer.echo(
                    f"Completed unrestrained xTB snapshot frequencies for "
                    f"{sum(item.get('frequency_status') == 'completed' for item in xtb_frequency_records)}"
                    f"/{len(xtb_frequency_records)} retained environments: {frequency_manifest}"
                )
            except Exception as error:
                write_metadata(
                    run_dir, xtb_environment_sampling_status="failed",
                    xtb_environment_sampling_error=str(error),
                )
                typer.echo(
                    f"Restrained xTB environment sampling failed; retaining the monomer spectrum ({error})",
                    err=True,
                )
            if xtb_sampling_records:
                try:
                    cluster_paths, cluster_manifest = select_xtb_environment_representatives(
                        xtb_sampling_records, run_dir,
                        representative_count=orca_allocation["reserved_environment_jobs"],
                        frequency_records=xtb_frequency_records,
                    )
                    typer.echo(
                        f"Selected {len(cluster_paths)} diverse xTB environment representatives: "
                        f"{cluster_manifest}"
                    )
                    from .environment_refinement import refine_selected_orca_environments
                    cluster_paths, refinement_manifest = refine_selected_orca_environments(
                        run_dir, charge=0, multiplicity=1, ncores=cores,
                        method_keywords=profile["orca_keywords"], progress=typer.echo,
                    )
                    typer.echo(
                        f"Completed environment-preserving DFT refinement and gradient gates: "
                        f"{refinement_manifest}"
                    )
                except Exception as error:
                    environment_selection_error = str(error)
                    write_metadata(
                        run_dir, environment_selection_status="failed",
                        environment_selection_error=environment_selection_error,
                    )
                    typer.echo(
                        f"xTB diversity selection failed; retaining the monomer spectrum ({error})",
                        err=True,
                    )
            if xtb_sampling_manifest and xtb_sampling_manifest.is_file():
                environment_report = json.loads(xtb_sampling_manifest.read_text())
                environment_report["orca_budget"] = orca_allocation
                xtb_sampling_manifest.write_text(
                    json.dumps(environment_report, indent=2, sort_keys=True) + "\n"
                )
        write_metadata(
            run_dir, workflow="ir_spectrum", smiles=canonical_smiles, charge=charge,
            multiplicity=multiplicity, ncores=cores, temperature=temperature,
            scale_factor=resolved_scale_factor, scale_factor_source=scale_factor_source,
            harmonic_method_profile=profile, vibrational_treatment="harmonic",
            spectrum_model=spectrum_model,
            spectrum_model_description=(
                "Calculated conformer ensemble plus condition-aware FTIR measurement transfer"
                if spectrum_model == "experimental"
                else "Boltzmann-weighted conformer ensemble with Gaussian broadening"
            ),
            fwhm_cm_1=fwhm, spectrum_style=spectrum_style,
            max_absorbance=max_absorbance, phase=phase, measurement=measurement,
            instrument_resolution_cm_1=instrument_resolution, apodization=apodization,
            residual_fwhm_cm_1=residual_fwhm, status="running",
            experimental_condition_details=experimental_condition_details,
            fidelity=fidelity, max_orca_jobs=max_orca_jobs,
            local_mode_orca_invocations=local_mode_orca_invocations,
            orca_allocation=orca_allocation,
            calculation_plan=str(plan_path), cluster_candidates=len(cluster_paths),
            xtb_environment_sampling_status=(
                "completed" if xtb_sampling_manifest is not None
                else "not_requested_or_failed"
            ),
            xtb_environment_candidates=len(xtb_sampling_records),
            xtb_environment_candidates_retained=sum(
                record.get("sampling_status") == "retained"
                for record in xtb_sampling_records
            ),
            xtb_environment_sampling_manifest=str(xtb_sampling_manifest or ""),
            environment_selection_status=(
                "completed" if cluster_paths else
                "failed" if environment_selection_error else
                "not_requested_or_unavailable"
            ),
            environment_selection_error=environment_selection_error,
        )
        result = run_ir_spectrum(
            xyz_paths,
            run_dir,
            charge=charge,
            multiplicity=multiplicity,
            ncores=cores,
            temperature=temperature,
            scale_factor=resolved_scale_factor,
            fwhm=fwhm,
            spectrum_style=spectrum_style,
            max_absorbance=max_absorbance,
            spectrum_model=spectrum_model,
            practical_smiles=canonical_smiles,
            phase=phase,
            measurement=measurement,
            instrument_resolution=instrument_resolution,
            apodization=apodization,
            residual_fwhm=residual_fwhm,
            experimental_condition_details=experimental_condition_details,
            method_keywords=profile["orca_keywords"],
            progress=typer.echo,
        )
        if cluster_paths:
            from .spectrum import assemble_self_dimer_environment
            from .environment_convergence import run_adaptive_environment_convergence
            cluster_dir = run_dir / "clusters"
            try:
                typer.echo(f"Adaptively calculating up to {len(cluster_paths)} dimer/trimer environments")
                def record_transfer_batch(endpoint: int, _batch_result: dict) -> list[Path]:
                    from .environment_acquisition import (record_acquisition_batch,
                                                           reprioritize_pending_representatives)
                    from .frequency_transfer import build_frequency_transfer_artifacts
                    transfer = build_frequency_transfer_artifacts(run_dir)
                    record_acquisition_batch(run_dir, endpoint, transfer)
                    return reprioritize_pending_representatives(run_dir, endpoint)

                cluster_result, convergence_report = run_adaptive_environment_convergence(
                    cluster_paths, cluster_dir, run_dir, fidelity=fidelity,
                    scale_factor=resolved_scale_factor,
                    run_batch=lambda paths: run_ir_spectrum(
                        paths, cluster_dir, charge=0, multiplicity=1,
                        ncores=cores, temperature=temperature,
                        scale_factor=resolved_scale_factor, fwhm=fwhm,
                        spectrum_style=spectrum_style, max_absorbance=max_absorbance,
                        spectrum_model="raw", method_keywords=profile["orca_keywords"],
                        geometry_role="environment_snapshot", progress=typer.echo,
                    ),
                    progress=typer.echo,
                    after_batch=record_transfer_batch,
                )
                result = assemble_self_dimer_environment(
                    result, cluster_result["conformers"], run_dir,
                    scale_factor=resolved_scale_factor, fwhm=fwhm,
                    spectrum_style=spectrum_style, max_absorbance=max_absorbance,
                    phase=phase, measurement=measurement,
                    instrument_resolution=instrument_resolution,
                    apodization=apodization, residual_fwhm=residual_fwhm,
                    environment_convergence=convergence_report,
                    experimental_condition_details=experimental_condition_details,
                )
                if local_mode_orca_invocations > 0:
                    from .environment_local_modes import run_environment_local_mode_fallbacks
                    from .spectroscopy_runtime import gradient_runtime

                    local_modes = run_environment_local_mode_fallbacks(
                        run_dir,
                        maximum_orca_invocations=local_mode_orca_invocations,
                        ncores=cores, method_keywords=profile["orca_keywords"],
                        progress=typer.echo,
                        campaign_runtime=gradient_runtime(run_dir, "local-mode-fallback", local_mode_orca_invocations, cores),
                    )
                    result["environment_local_modes"] = local_modes.get("artifact")
                    write_metadata(
                        run_dir,
                        environment_local_mode_status=local_modes.get("status"),
                        environment_local_mode_artifact=local_modes.get("artifact"),
                    )
                from .frequency_transfer import build_frequency_transfer_artifacts
                transfer_artifacts = build_frequency_transfer_artifacts(run_dir)
                result.update(transfer_artifacts)
                write_metadata(
                    run_dir,
                    frequency_transfer_status=transfer_artifacts.get("status"),
                    frequency_transfer_use_status=transfer_artifacts.get(
                        "frequency_transfer_use_status"
                    ),
                    frequency_transfer_display_basis=transfer_artifacts.get("display_basis"),
                    frequency_transfer_artifact=str(
                        transfer_artifacts.get("frequency_transfer") or ""
                    ),
                    frequency_transfer_validation_artifact=str(
                        transfer_artifacts.get("frequency_transfer_validation") or ""
                    ),
                )
            except Exception as error:
                write_metadata(run_dir, cluster_calculation_status="failed_fallback_to_monomer",
                               cluster_calculation_error=str(error), status="completed")
                typer.echo(f"Dimer calculations incomplete; retaining monomer spectrum ({error})", err=True)
        _report_spectrum_products(run_dir, result)
    except (ValueError, OSError) as error:
        typer.echo(f"Run directory retained for diagnosis: {run_dir}", err=True)
        raise typer.BadParameter(str(error)) from error
    except Exception:
        typer.echo(f"Run directory retained for diagnosis: {run_dir}", err=True)
        raise
    typer.echo(f"Spectrum run completed: {run_dir}")
    typer.echo(f"Spectrum CSV: {result['spectrum_csv']}")
    typer.echo(f"Spectrum PNG: {result['spectrum_png']}")
    if "raw_spectrum_csv" in result:
        typer.echo(f"Raw calculated spectrum CSV: {result['raw_spectrum_csv']}")
    if "ensemble_spectrum_csv" in result:
        typer.echo(f"Calculated ensemble spectrum CSV: {result['ensemble_spectrum_csv']}")
    if "intrinsic_spectrum_csv" in result:
        typer.echo(f"Intrinsic calculated spectrum CSV: {result['intrinsic_spectrum_csv']}")


@app.command(name="spectrum-extend-environments")
def spectrum_extend_environments(
    run_dir: Annotated[Path, typer.Argument(help="Existing experimental spectrum run.")],
    maximum_candidates: Annotated[int, typer.Option(min=41, max=500, help="Hard cumulative xTB candidate cap.")] = 100,
    batch_size: Annotated[int, typer.Option(min=5, max=100, help="New candidates per balanced acquisition round.")] = 20,
    cores: Annotated[int, typer.Option(min=1, help="xTB CPU cores.")] = 1,
) -> None:
    """Extend a retained xTB environment ensemble in convergence-controlled rounds."""
    from .adaptive_xtb_extension import extend_xtb_environment_ensemble

    run_dir = Path(run_dir)
    metadata_path = run_dir / "metadata.json"
    sampling_path = run_dir / "environment-sampling.json"
    if not metadata_path.is_file() or not sampling_path.is_file():
        raise typer.BadParameter("Run lacks retained experimental environment artifacts")
    metadata = json.loads(metadata_path.read_text())
    sampling = json.loads(sampling_path.read_text()).get("sampling") or {}
    configuration = sampling.get("configuration") or {}
    monomer_xyz = Path(str(configuration.get("monomer_xyz") or ""))
    smiles = metadata.get("smiles")
    if not smiles or not monomer_xyz.is_file():
        raise typer.BadParameter("Run lacks its retained SMILES or monomer sampling geometry")
    result = extend_xtb_environment_ensemble(
        run_dir, smiles=str(smiles), monomer_xyz=monomer_xyz,
        maximum_candidates=maximum_candidates, batch_size=batch_size,
        charge=int(metadata.get("charge", 0)),
        multiplicity=int(metadata.get("multiplicity", 1)),
        ncores=cores,
        include_trimers=bool(configuration.get("cluster_model") == "dimers_plus_trimers"),
        progress=typer.echo,
    )
    write_metadata(
        run_dir, xtb_extension_status=result["status"],
        xtb_extension_artifact=result["artifact"],
        xtb_environment_candidates=result["final_candidates"],
        xtb_extension_numerically_stable=result.get(
            "numerically_stable_across_acquisition_rounds"
        ),
        xtb_extension_bootstrap_precision_pass=result.get(
            "bootstrap_precision_pass"
        ),
    )
    if (run_dir / "spectrum.csv").is_file() and (run_dir / "spectrum.png").is_file():
        _report_spectrum_products(run_dir, {
            "spectrum_csv": run_dir / "spectrum.csv", "spectrum_png": run_dir / "spectrum.png",
        })
    typer.echo(f"xTB extension status: {result['status']}")
    typer.echo(f"Candidates evaluated: {result['final_candidates']}")
    typer.echo(f"Artifact: {result['artifact']}")


@app.command(name="spectrum-analyze")
def spectrum_analyze(
    calculated: Annotated[Path, typer.Argument(help="Calculated spectrum CSV.")],
    reference: Annotated[Path, typer.Argument(help="Experimental/reference spectrum CSV.")],
    output: Annotated[Path, typer.Option(help="Peak-level JSON report.")] = Path("spectrum-analysis.json"),
    overlay: Annotated[Optional[Path], typer.Option(help="Optional annotated PNG overlay.")] = None,
    min_prominence: Annotated[float, typer.Option(min=0.001, max=0.99, help="Minimum peak strength as a fraction of each trace's maximum.")] = 0.05,
    minimum_separation: Annotated[float, typer.Option(min=1.0, help="Minimum separation between reported peaks in cm^-1.")] = 12.0,
    match_window: Annotated[float, typer.Option(min=1.0, help="Maximum calculated/reference peak difference in cm^-1.")] = 40.0,
) -> None:
    """Match prominent IR bands without fitting or shifting either spectrum."""
    from .analysis import analyze_ir_spectra, write_peak_analysis, write_peak_analysis_plot

    report = analyze_ir_spectra(
        calculated, reference, min_prominence=min_prominence,
        minimum_separation_cm_1=minimum_separation, match_window_cm_1=match_window,
    )
    write_peak_analysis(output, report)
    if overlay:
        write_peak_analysis_plot(overlay, calculated=calculated, reference=reference, report=report)
        typer.echo(f"Overlay: {overlay}")
    typer.echo(f"Matched bands: {len(report['matches'])}")
    if report["mean_absolute_position_error_cm-1"] is not None:
        typer.echo(f"Mean absolute position error: {report['mean_absolute_position_error_cm-1']:.2f} cm^-1")
    typer.echo(f"Unmatched reference bands: {len(report['unmatched_reference'])}")
    typer.echo(f"Unmatched calculated bands: {len(report['unmatched_calculated'])}")
    typer.echo(f"Report: {output}")


@app.command(name="spectrum-resume")
def spectrum_resume(
    run_dir: Annotated[Path, typer.Argument(help="Interrupted spectrum run directory.")],
    charge: Annotated[Optional[int], typer.Option(help="Override retained charge.")] = None,
    multiplicity: Annotated[Optional[int], typer.Option(min=1, help="Override retained multiplicity.")] = None,
    cores: Annotated[Optional[int], typer.Option(min=1, help="Override retained ORCA core count.")] = None,
    temperature: Annotated[Optional[float], typer.Option(min=1.0, help="Override retained temperature.")] = None,
    scale_factor: Annotated[Optional[float], typer.Option(min=0.1, max=1.2, help="Override retained scale factor.")] = None,
    fwhm: Annotated[Optional[float], typer.Option(min=1.0, help="Override retained FWHM.")] = None,
    spectrum_style: Annotated[Optional[str], typer.Option(help="Override retained display style.")] = None,
    max_absorbance: Annotated[Optional[float], typer.Option(min=0.01, help="Override retained display absorbance.")] = None,
    phase: Annotated[Optional[str], typer.Option(help="Override retained sample phase.")] = None,
    measurement: Annotated[Optional[str], typer.Option(help="Override retained measurement geometry.")] = None,
    instrument_resolution: Annotated[Optional[float], typer.Option(min=0.1, help="Override retained FTIR resolution.")] = None,
    apodization: Annotated[Optional[str], typer.Option(help="Override retained apodization.")] = None,
    residual_fwhm: Annotated[Optional[float], typer.Option(min=0.1, help="Override retained residual linewidth.")] = None,
    local_mode_orca_invocations: Annotated[Optional[int], typer.Option(min=0, help="Explicit ORCA process-invocation allowance for local-mode fallbacks.")] = None,
) -> None:
    """Continue incomplete ORCA jobs using the original run settings by default."""
    from .spectrum import resume_ir_spectrum
    result = resume_ir_spectrum(
        run_dir, charge=charge, multiplicity=multiplicity, ncores=cores,
        temperature=temperature, scale_factor=scale_factor, fwhm=fwhm,
        spectrum_style=spectrum_style, max_absorbance=max_absorbance,
        phase=phase, measurement=measurement, instrument_resolution=instrument_resolution,
        apodization=apodization, residual_fwhm=residual_fwhm,
        local_mode_orca_invocations=local_mode_orca_invocations,
        progress=typer.echo,
    )
    _report_spectrum_products(run_dir, result)
    typer.echo(f"Spectrum CSV: {result['spectrum_csv']}")
    typer.echo(f"Spectrum PNG: {result['spectrum_png']}")


@app.command(name="ir-benchmark")
def ir_benchmark(
    manifest: Annotated[Path, typer.Argument(help="IR benchmark manifest JSON.")],
    profile: Annotated[str, typer.Option(help="Method profile to evaluate.")] = "b3lyp-def2-svp",
    output: Annotated[Path, typer.Option(help="Aggregate JSON report.")] = Path("ir-benchmark-report.json"),
) -> None:
    """Aggregate existing raw spectra for one profile; no ORCA jobs are run."""
    from .ir_benchmark import evaluate_ir_manifest, write_ir_benchmark

    try:
        report = evaluate_ir_manifest(manifest, profile)
    except (OSError, ValueError, json.JSONDecodeError) as error:
        raise typer.BadParameter(str(error)) from error
    write_ir_benchmark(output, report)
    aggregate = report["aggregate"]
    typer.echo(f"Evaluated entries: {report['evaluated_entries']}")
    typer.echo(f"Missing entries: {len(report['missing_entries'])}")
    if aggregate["mean_pearson_correlation"] is not None:
        typer.echo(f"Mean correlation: {aggregate['mean_pearson_correlation']:.4f}")
    if aggregate["mean_rmse"] is not None:
        typer.echo(f"Mean RMSE: {aggregate['mean_rmse']:.4f}")
    typer.echo(f"Report: {output}")


@app.command(name="calibrate-ir-scale")
def calibrate_ir_scale(
    manifest: Annotated[Path, typer.Argument(help="IR benchmark manifest JSON.")],
    training_ids: Annotated[str, typer.Option(help="Comma-separated benchmark IDs used to choose the scale.")],
    holdout_ids: Annotated[str, typer.Option(help="Comma-separated benchmark IDs reserved for evaluation.")],
    profile: Annotated[str, typer.Option(help="Existing ORCA method profile to recalibrate.")] = "b3lyp-def2-svp",
    scale_start: Annotated[float, typer.Option(min=0.1, max=1.2)] = 0.94,
    scale_stop: Annotated[float, typer.Option(min=0.1, max=1.2)] = 1.00,
    scale_step: Annotated[float, typer.Option(min=0.0001, max=0.1)] = 0.002,
    fwhm: Annotated[float, typer.Option(min=1.0, help="Fixed FWHM during scale selection in cm^-1.")] = 15.0,
    temperature: Annotated[float, typer.Option(min=1.0)] = 298.15,
    output: Annotated[Path, typer.Option(help="Calibration report JSON.")] = Path("ir-scale-calibration.json"),
) -> None:
    """Select a global harmonic scale on training IDs and score untouched holdouts."""
    from .calibration import calibrate_harmonic_scale, write_calibration

    train = [item.strip() for item in training_ids.split(",") if item.strip()]
    holdout = [item.strip() for item in holdout_ids.split(",") if item.strip()]
    try:
        report = calibrate_harmonic_scale(
            manifest, profile=profile, training_ids=train, holdout_ids=holdout,
            scale_start=scale_start, scale_stop=scale_stop, scale_step=scale_step,
            fwhm=fwhm, temperature=temperature,
        )
    except (OSError, ValueError, json.JSONDecodeError, RuntimeError) as error:
        raise typer.BadParameter(str(error)) from error
    write_calibration(output, report)
    selection = report["selection"]
    holdout = report["holdout"]["aggregate"]
    typer.echo(f"Selected scale factor: {selection['selected_scale_factor']:.6f}")
    typer.echo(f"Training mean position error: {selection['training_metrics']['mean_absolute_position_error_cm-1']:.2f} cm^-1")
    if holdout["mean_absolute_position_error_cm-1"] is not None:
        typer.echo(f"Holdout mean position error: {holdout['mean_absolute_position_error_cm-1']:.2f} cm^-1")
    typer.echo("No ORCA jobs were run and no existing spectra were overwritten.")
    typer.echo(f"Report: {output}")


@app.command(name="digitize-ir")
def digitize_ir(
    image: Annotated[Path, typer.Argument(help="IR plot image to trace.")],
    output: Annotated[Path, typer.Option(help="Output two-column CSV.")],
    overlay: Annotated[Optional[Path], typer.Option(help="Optional QA overlay PNG/JPG.")] = None,
    left: Annotated[int, typer.Option(help="Plot-area left pixel.")] = 29,
    right: Annotated[int, typer.Option(help="Plot-area right pixel.")] = 713,
    top: Annotated[int, typer.Option(help="Plot-area top pixel.")] = 96,
    bottom: Annotated[int, typer.Option(help="Plot-area bottom pixel.")] = 417,
    x_left: Annotated[float, typer.Option(help="Wavenumber at left axis edge.")] = 4000.0,
    x_right: Annotated[float, typer.Option(help="Wavenumber at right axis edge.")] = 400.0,
    axis: Annotated[str, typer.Option(help="Axis calibration: sdbs (non-linear printed ticks) or linear.")] = "sdbs",
) -> None:
    """Digitize a clean monochrome transmittance plot with explicit calibration."""
    from .digitize import PlotCalibration, digitize_transmittance, write_digitized_csv, write_trace_overlay
    if axis.lower() == "sdbs":
        from .digitize import SDBS_IR_CALIBRATION
        calibration = SDBS_IR_CALIBRATION
    elif axis.lower() == "linear":
        calibration = PlotCalibration(left, right, top, bottom, x_left, x_right)
    else:
        raise typer.BadParameter("axis must be 'sdbs' or 'linear'.")
    wavenumbers, transmittance, pixels = digitize_transmittance(image, calibration)
    write_digitized_csv(output, wavenumbers, transmittance)
    if overlay:
        write_trace_overlay(image, overlay, calibration, pixels)
        typer.echo(f"Overlay: {overlay}")
    typer.echo(f"Digitized {len(wavenumbers)} points: {output}")


@app.command(name="spectrum-finalize")
def spectrum_finalize(
    run_dir: Annotated[Path, typer.Argument(help="Existing spectrum run directory.")],
    temperature: Annotated[Optional[float], typer.Option(min=1.0, help="Override retained Boltzmann temperature.")] = None,
    scale_factor: Annotated[Optional[float], typer.Option(min=0.1, max=1.2, help="Override retained harmonic scale factor.")] = None,
    fwhm: Annotated[Optional[float], typer.Option(min=1.0, help="Override retained Gaussian FWHM.")] = None,
    spectrum_model: Annotated[Optional[str], typer.Option(help="Override retained model: raw, practical, or experimental.")] = None,
    spectrum_style: Annotated[Optional[str], typer.Option(help="Override retained display style.")] = None,
    max_absorbance: Annotated[Optional[float], typer.Option(min=0.01, help="Override retained display absorbance.")] = None,
    phase: Annotated[Optional[str], typer.Option(help="Override retained sample phase.")] = None,
    measurement: Annotated[Optional[str], typer.Option(help="Override retained measurement geometry.")] = None,
    instrument_resolution: Annotated[Optional[float], typer.Option(min=0.1, help="Override retained FTIR resolution.")] = None,
    apodization: Annotated[Optional[str], typer.Option(help="Override retained apodization.")] = None,
    residual_fwhm: Annotated[Optional[float], typer.Option(min=0.1, help="Override retained residual linewidth.")] = None,
) -> None:
    """Build artifacts from completed conformers using retained settings by default."""
    from .spectrum import finalize_ir_spectrum

    try:
        result = finalize_ir_spectrum(
            run_dir, temperature=temperature, scale_factor=scale_factor,
            fwhm=fwhm, spectrum_style=spectrum_style, max_absorbance=max_absorbance,
            spectrum_model=spectrum_model,
            phase=phase, measurement=measurement, instrument_resolution=instrument_resolution,
            apodization=apodization, residual_fwhm=residual_fwhm,
        )
    except Exception as error:
        raise typer.BadParameter(f"Could not finalize spectrum: {error}") from error
    _report_spectrum_products(run_dir, result)
    typer.echo(f"Spectrum CSV: {result['spectrum_csv']}")
    typer.echo(f"Spectrum PNG: {result['spectrum_png']}")


@app.command()
def orbitals(
    output_file: Annotated[Path, typer.Argument(help="ORCA output file to parse.")],
    json_output: Annotated[Optional[Path], typer.Option(help="Optional path for machine-readable results.")] = None,
) -> None:
    """Report HOMO and LUMO energies from an ORCA output file."""
    if not output_file.is_file():
        raise typer.BadParameter(f"ORCA output file not found: {output_file}")
    from src.parser import parse_orca_orbitals

    result = parse_orca_orbitals(output_file)
    if result["homo_number"] is None:
        raise typer.BadParameter("No occupied orbitals were found in this ORCA output.")
    typer.echo(f"HOMO {result['homo_number']}: {result['homo_energy']:.6f} eV")
    if result["lumo_number"] is None:
        typer.echo("LUMO: not found")
    else:
        typer.echo(f"LUMO {result['lumo_number']}: {result['lumo_energy']:.6f} eV")
        typer.echo(f"Gap: {result['lumo_energy'] - result['homo_energy']:.6f} eV")
    if json_output:
        json_output = Path(json_output)
        json_output.write_text(json.dumps(result, indent=2) + "\n")
        typer.echo(f"JSON: {json_output}")


@app.command()
def reactivity(
    output_file: Annotated[Path, typer.Argument(help="ORCA output containing an orbital-energy table.")],
    json_output: Annotated[Path, typer.Option(help="Machine-readable qualitative frontier summary.")] = Path("reactivity.json"),
) -> None:
    """Report qualitative molecule-level frontier-orbital reactivity proxies."""
    from .reactivity import frontier_reactivity_summary, write_frontier_reactivity

    if not output_file.is_file():
        raise typer.BadParameter(f"ORCA output file not found: {output_file}")
    try:
        result = frontier_reactivity_summary(output_file)
    except ValueError as error:
        raise typer.BadParameter(str(error)) from error
    write_frontier_reactivity(json_output, result)
    orbitals = result["frontier_orbitals"]
    proxies = result["derived_frontier_proxies"]
    typer.echo(f"HOMO/LUMO gap: {orbitals['gap_eV']:.4f} eV")
    typer.echo(f"Hardness proxy: {proxies['hardness_proxy_eV']:.4f} eV")
    typer.echo(f"Qualitative report: {json_output}")

if __name__ == "__main__":
    app()
