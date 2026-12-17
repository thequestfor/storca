"""Portable products of an association study. Measurement rendering is opt-in."""

from __future__ import annotations

import hashlib
import io
import json
import math
from pathlib import Path
import time

import numpy as np

from .association import BASELINES, DEFAULT_MODEL, TORR_PA, load_model, molecular_ratio, reference_spread, study
from .ir_contracts import build_experimental_condition, sha256_file
from .ir_measurement import InstrumentConfig, render_transmission
from .ir_render import _csv, _write_artifacts

COLORS = ("#6c7784", "#9356a2", "#00836f", "#1b52a5")


def _json(data):
    return (json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode()


def _plot(report):
    from matplotlib.figure import Figure

    model = report["model"]
    points = report["points"]
    bands = model["response"]["bands"]
    fig = Figure(figsize=(10, 7.3), layout="constrained")
    ax, bx, cx, dx = fig.subplots(2, 2).flat
    control = report["control"]
    pressure = control == "species_pressure_torr"
    x = [p["input"] for p in points]
    xlabel = "Species pressure (Torr)" if pressure else "Monomer equivalents (mmol/L)"
    fig.suptitle(f"{model['name']} vapor  /  {report['temperature_K']:g} K    ·    Model predictions",
                 fontsize=16, fontweight="bold")
    for key, color in zip(BASELINES, COLORS):
        label = {"A": "A  Monomer", "B": "B  Fixed", "C": "C  Reference", "D": "D  Theory"}[key]
        ax.plot(x, [100 * row[key]["fraction_of_units_paired"] for row in points],
                "o-", ms=4, color=color, label=label)
    ax.set(title="Association by monomer units", ylabel="Units in dimers (%)")
    ax.legend(fontsize=8, frameon=False, ncols=2)
    for band, color in zip(bands[:4], ("#0a5966", "#c15323", "#554381", "#277a2f")):
        label = band["label"]
        bx.plot(x, [100 * row["D"]["bands"][label]["dimer_area_fraction"] for row in points],
                "o-", color=color, label=label)
    bx.set(title="Dimer contribution to absorption  ·  D", ylabel="Share of paired band area (%)")
    bx.legend(frameon=False)
    for panel in (ax, bx):
        panel.set(xscale="log", xlabel=xlabel, ylim=(-3, 110))
    # Difference per mole of monomer equivalents separates chemistry from column amount.
    for panel, band in zip((cx, dx), [bands[0], bands[-1]]):
        label = band["label"]
        low, high = (row["D"]["bands"][label] for row in (points[0], points[-1]))
        change = high["centroid_cm_1"] - low["centroid_cm_1"]
        for species, color, corner in (("monomer", "#1b52a5", 0.02), ("dimer", "#c15323", 0.53)):
            nu = band[f"{species}_cm_1"]
            def per_unit(row):
                paired = row["D"]["fraction_of_units_paired"]
                return band[f"{species}_km_mol"] * ((1 - paired) if species == "monomer" else paired / 2)
            delta = per_unit(points[-1]) - per_unit(points[0])
            panel.vlines(nu, 0, delta, colors=color, lw=3)
            panel.scatter(nu, delta, color=color, s=28)
            panel.text(corner, .93, f"{species.title()}  {delta:+.2f}", transform=panel.transAxes,
                       color=color, fontsize=9)
        panel.axhline(0, lw=.8, color="#536274")
        panel.set(title=f"{label}   /   Δ centroid {change:+.1f} cm⁻¹", xlabel="Harmonic wavenumber (cm⁻¹)",
                  ylabel="Δ strength (km/mol of units)")
        panel.margins(x=.18, y=.22)
        panel.invert_xaxis()
    if len(bands) == 1:
        dx.remove()
    for panel in fig.axes:
        panel.spines[["right", "top"]].set_visible(False)
        panel.grid(axis="y", alpha=.18)
    fig.supxlabel(f"D   /   Signed stick differences from {x[0]:g} to {x[-1]:g} "
                  f"{'Torr' if pressure else 'mmol/L'}   ·   Selected modes only", fontsize=10)
    outputs = {}
    for extension in ("pdf", "png"):
        stream = io.BytesIO()
        fig.savefig(stream, format=extension, dpi=190,
                    metadata={"CreationDate": None} if extension == "pdf" else {})
        outputs[f"association.{extension}"] = stream.getvalue()
    return outputs


def _render(report, width, resolution):
    if not (math.isfinite(width) and .1 <= width <= 100 and math.isfinite(resolution)
            and .1 <= resolution <= 100):
        raise ValueError("Profile and instrument FWHM must be 0.1–100 cm⁻¹")
    bands = report["model"]["response"]["bands"]
    nu = [band[f"{s}_cm_1"] for band in bands for s in ("monomer", "dimer")]
    step = min(width / 8, resolution / 5, 1.)
    pad = 4 * (width + resolution)
    stop = max(nu) + pad
    start = min(nu) - pad
    size = (stop - start) / step
    if start <= 0 or size * max(len(report["points"]), len(bands)) > 600000 or resolution / step > 200:
        raise ValueError("Narrow the study or reduce the width contrast to resolve the grid within budget")
    wave = np.arange(start, stop + step, step)
    sigma = width / math.sqrt(8 * math.log(2))
    shapes = np.array([np.exp(-.5 * ((wave - n) / sigma)**2) / (sigma * math.sqrt(2 * math.pi)) for n in nu])
    files = {}
    previous = {}
    settings = InstrumentConfig(resolution)
    for index, point in enumerate(report["points"]):
        for key in BASELINES:
            row = point[key]
            areas = [v for pair in row["bands"].values() for v in pair["integrated_alpha_cm_2"]]
            alpha = np.asarray(areas) @ shapes
            frac = row["dimer_mole_fraction"]
            condition = build_experimental_condition(
                phase="gas", measurement="gas-cell", temperature_K=report["temperature_K"],
                pressure_bar=row["pressure_torr"] * TORR_PA / 1e5,
                composition=dict(zip(report["model"]["species"], [1 - frac, frac])),
                path_length_mm=report["path_length_mm"], resolution_cm_1=resolution,
                apodization="gaussian").as_dict()
            rendered = render_transmission(wave, alpha, path_length_cm=report["path_length_mm"] / 10,
                                           condition=condition, instrument=settings)
            mask = rendered.trusted_window
            absorbance = rendered.measured_absorbance[mask]
            if not np.isfinite(absorbance).all():
                raise ValueError("Saturated model exceeds numerical transmission limits. Reduce the path length or omit --assume-width.")
            initial = previous.setdefault(key, absorbance)
            name = f"{key}-{index+1:02d}"
            files[name + ".csv"] = _csv(
                ["wavenumber_cm-1", "alpha_cm-1", "transmission", "absorbance", "delta_absorbance"],
                zip(wave[mask], alpha[mask], rendered.measured_ratio[mask], absorbance, absorbance - initial))
            files[name + ".json"] = _json({
                "kind": "association_measurement_scenario", "scope": "Selected modes, assumed Gaussian width",
                "prediction_input_sha256": report["model_sha256"], "baseline": key,
                "assumed_fwhm_cm_1": width, "renderer": rendered.provenance,
                "comparison_trace": {"condition": condition, "spectrum": {
                    "path": name + ".csv", "sha256": hashlib.sha256(files[name + ".csv"]).hexdigest(),
                    "wavenumber_column": "wavenumber_cm-1", "value_column": "absorbance",
                    "quantity": "absorbance", "intensity_basis": "absolute"}}})
            row["measurement"] = name + ".json"
    return files


def write_study(smiles, output, *, model_path=None, temperature=None, path_mm=130.,
                pressures=None, loadings=None, width=None, resolution=None,
                area_sd=None, max_area=None, focus=None):
    started = time.perf_counter()
    model, digest = load_model(smiles, model_path)
    if temperature is None:
        temperature = model["reference_temperature_K"]
    report = study(model, temperature=temperature, path_mm=path_mm, pressures=pressures, loadings=loadings)
    report.update(
        schema_version=1, kind="gas_association_ir", model=model, model_sha256=digest,
        species_order=["monomer", "dimer"], native_jobs=0, experimental_predictor_validated=False,
        status="conditional_on_two_species_model", uncertainty="C–D differences are model sensitivity only",
        limitations=[
            "Ideal gas at equilibrium. Only the declared monomer and dimer are represented.",
            "Constant enthalpy and entropy. Fixed per-species harmonic intensities across conditions.",
            "Only the listed bands are included. The centroid can move while each harmonic frequency stays fixed.",
            "Intrinsic decadic areas precede the instrument. Shapes, interference and detectability need additional evidence.",
        ], implementation_sha256={f: sha256_file(Path(__file__).with_name(f))
                                   for f in ("association.py", "association_report.py", "ir_quantities.py")})
    if any(value is not None for value in (area_sd, max_area, focus)):
        from .gas_decisions import reference_design
        report["measurement_design"] = reference_design(report,focus,area_sd,max_area)
        report["implementation_sha256"]["gas_decisions.py"] = sha256_file(Path(__file__).with_name("gas_decisions.py"))
    fit = reference_spread(digest, temperature)
    if fit:
        report["reference_fit_uncertainty"] = fit
        for point in report["points"]:
            row = point["C"]
            p, d = row["partial_pressures_torr"]
            units = report["control"] == "monomer_equivalents_mmol_L"
            loading = p + (2 if units else 1) * d
            ratios = [molecular_ratio(row["K"] * math.exp(sign * fit["sd_log_K"]), loading,
                                      report["standard_pressure_torr"], acid_units=units) for sign in (-1, 1)]
            row["paired_fraction_at_fit_sd"] = [2 * r / (1 + 2 * r) for r in ratios]
            for b in model["response"]["bands"]:
                strength = b["dimer_km_mol"] / b["monomer_km_mol"]
                row["bands"][b["label"]]["dimer_area_fraction_at_fit_sd"] = [
                    r * strength / (1 + r * strength) for r in ratios]
        pair = report["design"].get("recommended_pair")
        if pair:
            # Both measurements depend on the very same K. Vary it jointly.
            p1, p2 = pair["pressures_torr"]
            values = []
            for sign in (-1, 1):
                k = report["points"][0]["C"]["K"] * math.exp(sign * fit["sd_log_K"])
                r1, r2 = (molecular_ratio(k, p, report["standard_pressure_torr"]) for p in (p1, p2))
                values.append(r2 / r1)
            fit["recommended_ratio_change_at_fit_sd"] = sorted(values)
            fit["theory_inside_fit_sensitivity"] = min(values) <= pair["predicted_area_ratio_change"]["D"] <= max(values)
    files = {}
    if width is not None:
        resolution = .5 if resolution is None else resolution
        report["scenario"] = {"assumed_molecular_fwhm_cm_1": width, "instrument_fwhm_cm_1": resolution,
                              "status": "illustrative_gaussian_line_shapes"}
        files.update(_render(report, width, resolution))
    elif resolution is not None:
        raise ValueError("Supply --assume-width to simulate instrument response to an explicit line profile")
    if model_path is None:
        for species in ("monomer", "dimer"):
            path = DEFAULT_MODEL.with_name(f"acetic_{species}.xyz")
            files[path.name] = path.read_bytes()
        report["geometry_role"] = "Published reference structures, independent of the harmonic line calculation"
    files.update(_plot(report))
    files["populations.csv"] = _csv(
        ["model", report["control"], "pM_Torr", "pD_Torr", "fraction_units_paired", "K_dimensionless"],
        ((key, point["input"], *point[key]["partial_pressures_torr"], point[key]["fraction_of_units_paired"],
          point[key]["K"]) for point in report["points"] for key in BASELINES))
    files["sticks.csv"] = _csv(
        ["model", report["control"], "band", "species", "frequency_cm-1", "alpha_area_cm-2",
         "decadic_area_cm-1", "delta_decadic_area_cm-1"],
        ((key, point["input"], b["label"], s, b[s + "_cm_1"], row["integrated_alpha_cm_2"][i],
          row["integrated_decadic_absorbance_cm_1"][i], row["area_change_cm_1"][i])
         for point in report["points"] for key in BASELINES for b in model["response"]["bands"]
         for row in (point[key]["bands"][b["label"]],) for i, s in enumerate(report["species_order"])))
    report["artifacts_sha256"] = {k: hashlib.sha256(v).hexdigest() for k, v in files.items()}
    files["study.json"] = _json(report)
    _write_artifacts(Path(output), files)
    return report, time.perf_counter() - started
