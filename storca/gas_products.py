"""Species-resolved line lists and optional forward instrument response for gas studies."""

from __future__ import annotations

import hashlib
import io
import json
import math

import numpy as np

from .association import TORR_PA
from .ir_contracts import build_experimental_condition
from .ir_measurement import InstrumentConfig, render_transmission
from .ir_quantities import LN_10, strength_density_to_absorption_coefficient
from .ir_render import _csv, _write_artifacts
from .xtb_sampling import _xyz_text


def _plot(report, profiles):
    from matplotlib.figure import Figure

    fig = Figure(figsize=(10.6, 7.5), layout="constrained")
    grid = fig.add_gridspec(3, 2, height_ratios=[1.35, 1, 0.86])
    left, right = [fig.add_subplot(grid[0, i]) for i in range(2)]
    ir, diff = [fig.add_subplot(grid[i, :]) for i in (1, 2)]
    settings = report["conditions"]
    series = report["series"]
    xs = settings["pressures"] or settings["loadings"]
    unit = "Torr" if settings["pressures"] else "mmol/L"
    fig.suptitle(
        f"{report['smiles']}   /   Ideal vapor equilibrium     ·     Sampled minima only",
        fontsize=15,
        weight="bold",
        x=0.07,
        ha="left",
    )
    for j, block in enumerate(series):
        pts = block["points"]
        t = block["thermochemistry"]["temperature_K"]
        band = block["focus"]
        order = np.argsort(xs)
        for axis, data in (
            (left, [p["fraction_of_units_paired"] for p in pts]),
            (right, [p["bands"].get(band, {}).get("dimer_area_fraction") for p in pts]),
        ):
            if all(v is not None for v in data):
                axis.plot(
                    np.array(xs)[order],
                    100 * np.array(data)[order],
                    "o-",
                    ms=4,
                    label=f"{t:g} K" + (f"  {band}" if axis is right else ""),
                )
            axis.set_ylim(-3, 103)
            if max(xs) / min(xs) > 10:
                axis.set_xscale("log")
            axis.set_xlabel(
                "Species pressure (Torr)" if settings["pressures"] else "Unit loading (mmol/L)"
            )
    for axis, title in ((left, "Monomer units paired (%)"), (right, "Dimer share of band area (%)")):
        axis.set_title(title, loc="left")
        if axis.lines:
            axis.legend(frameon=False, fontsize=8, ncol=2)
        else:
            axis.text(0.5, 0.5, "No shared band assignment", ha="center", transform=axis.transAxes)
    t0, t1 = settings["temperatures"][0], settings["temperatures"][-1]
    first, last = profiles[0], profiles[-1]
    for kind, color, name in ((1, "#12608c", "Monomer"), (2, "#b75228", "Dimer")):
        mask = last["size"] == kind
        ir.vlines(last["nu"][mask], 0, last["area"][mask], lw=1.65, color=color, label=name)
        diff.vlines(last["nu"][mask], 0, (last["area"] - first["area"])[mask], lw=1.65, color=color)
    ir.legend(frameon=False, ncol=2, fontsize=9)
    ir.set_title(
        f"Harmonic areas at {t1:g} K, {xs[-1]:g} {unit}    ·    {settings['path_mm']:g} mm path",
        loc="left",
    )
    diff.set_title(f"Change from {t0:g} K, {xs[0]:g} {unit} to {t1:g} K, {xs[-1]:g} {unit}", loc="left")
    if len(profiles) == 1:
        diff.remove()
        ir.set_xlabel("Wavenumber (cm⁻¹)")
    for axis in (ir, diff):
        axis.axhline(0, color="#374652", lw=0.6)
        axis.invert_xaxis()
        axis.set_ylabel("Area (cm⁻¹)" if axis is ir else "Δ area (cm⁻¹)")
    if len(profiles) > 1:
        diff.set_xlabel("Wavenumber (cm⁻¹)")
    for axis in fig.axes:
        axis.spines[["right", "top"]].set_visible(False)
        axis.grid(axis="y", alpha=0.22)
    files = {}
    for kind in ("png", "pdf"):
        buf = io.BytesIO()
        fig.savefig(buf, format=kind, dpi=185, metadata={"CreationDate": None} if kind == "pdf" else {})
        files["association." + kind] = buf.getvalue()
    return files


def _measurement(report, profiles):
    """Render the same grid for every condition, including signed differences.

    Keep positive wavenumbers only. Molecular Gaussians extending through zero
    are not renormalized. Do not interpret the lower edge as a full line area.
    """
    cfg = report["conditions"]
    w, r = cfg["width"], cfg["resolution"]
    step = min(w / 8, r / 5, 1.0)
    sigma = w / math.sqrt(8 * math.log(2))
    end = max(profiles[0]["nu"]) + 4 * (w + r)
    if (end / step) * len(profiles) > 1_500_000:
        raise ValueError("Grid exceeds 1.5 million points. Use a shorter series or coarser widths.")
    wave = np.arange(step, end + step, step)
    files, first = {}, None
    for index, profile in enumerate(profiles, 1):
        point = profile["point"]
        alpha = np.zeros_like(wave)
        for center, area in zip(profile["nu"], profile["alpha"]):
            i, j = np.searchsorted(wave, [center - 9 * sigma, center + 9 * sigma])
            alpha[i:j] += (
                area
                * np.exp(-0.5 * ((wave[i:j] - center) / sigma) ** 2)
                / (sigma * math.sqrt(2 * math.pi))
            )
        frac = point["dimer_mole_fraction"]
        condition = build_experimental_condition(
            phase="gas",
            measurement="gas-cell",
            temperature_K=profile["T"],
            pressure_bar=point["pressure_torr"] * TORR_PA / 1e5,
            composition={"monomer": 1 - frac, "dimer": frac},
            path_length_mm=cfg["path_mm"],
            resolution_cm_1=r,
            apodization="gaussian",
        ).as_dict()
        rendered = render_transmission(
            wave,
            alpha,
            path_length_cm=cfg["path_mm"] / 10,
            condition=condition,
            instrument=InstrumentConfig(r),
        )
        mask = rendered.trusted_window
        absorbance = rendered.measured_absorbance[mask]
        if not np.isfinite(absorbance).all():
            raise ValueError("Saturation exceeds numerical range. Shorten the path.")
        if first is None:
            first = absorbance
        name = f"scenario-{index:03d}"
        data = _csv(
            ["wavenumber_cm-1", "alpha_cm-1", "transmission", "absorbance", "delta_absorbance"],
            zip(wave[mask], alpha[mask], rendered.measured_ratio[mask], absorbance, absorbance - first),
        )
        files[name + ".csv"] = data
        descriptor = {
            "kind": "association_measurement_scenario",
            "prediction_input_sha256": report["manifest_sha256"],
            "scope": "Assumed Gaussian widths. Positive domain only. Use sticks for complete areas.",
            "assumed_fwhm_cm_1": w,
            "renderer": rendered.provenance,
            "comparison_trace": {
                "condition": condition,
                "spectrum": {
                    "path": name + ".csv",
                    "sha256": hashlib.sha256(data).hexdigest(),
                    "wavenumber_column": "wavenumber_cm-1",
                    "value_column": "absorbance",
                    "quantity": "absorbance",
                    "intensity_basis": "absolute",
                },
            },
        }
        files[name + ".json"] = (json.dumps(descriptor, indent=2, allow_nan=False) + "\n").encode()
    return files


def products(report, folder):
    files, pops, sticks, profiles = {}, [], [], []
    cfg = report["conditions"]
    for row in report["minima"]:
        files[row["id"] + ".xyz"] = _xyz_text(
            report["symbols"] * row["size"], row["xyz"], "unrestrained " + row["motif"]
        ).encode()
    for block in report["series"]:
        th = block["thermochemistry"]
        t = th["temperature_K"]
        for p in block["points"]:
            pops.append(
                [
                    t,
                    p["pressure_torr"],
                    p["monomer_equivalents_mmol_L"],
                    *p["partial_pressures_torr"],
                    *p["concentrations_mol_L"],
                    p["dimer_mole_fraction"],
                    p["fraction_of_units_paired"],
                    th["ln_K"],
                ]
            )
            modes = [(row, m) for row in report["minima"] for m in row["lines"]]
            alpha = np.array(
                [
                    float(
                        strength_density_to_absorption_coefficient(
                            m["km_mol"],
                            concentration_mol_L=p["concentrations_by_minimum_mol_L"][row["id"]],
                        )
                    )
                    for row, m in modes
                ]
            )
            area = alpha * cfg["path_mm"] / (10 * LN_10)
            profiles.append(
                {
                    "nu": np.array([m["cm_1"] for _, m in modes]),
                    "size": np.array([r["size"] for r, _ in modes]),
                    "alpha": alpha,
                    "area": area,
                    "point": p,
                    "T": t,
                }
            )
            for i, (row, m) in enumerate(modes):
                sticks.append(
                    [
                        t,
                        p["pressure_torr"],
                        row["size"],
                        row["id"],
                        th["within_species"][row["id"]],
                        p["concentrations_by_minimum_mol_L"][row["id"]],
                        m["index"],
                        m["character"],
                        m["cm_1"],
                        m["km_mol"],
                        alpha[i],
                        area[i],
                        area[i] - profiles[0]["area"][i],
                    ]
                )
    files["populations.csv"] = _csv(
        [
            "temperature_K",
            "pressure_Torr",
            "units_mM",
            "pM_Torr",
            "pD_Torr",
            "monomer_mol_L",
            "dimer_mol_L",
            "dimer_mole_fraction",
            "fraction_units_paired",
            "ln_K",
        ],
        pops,
    )
    files["sticks.csv"] = _csv(
        [
            "temperature_K",
            "pressure_Torr",
            "units",
            "minimum",
            "within_species_fraction",
            "concentration_mol_L",
            "mode",
            "character",
            "frequency_cm-1",
            "species_km_mol",
            "alpha_area_cm-2",
            "decadic_area_cm-1",
            "delta_decadic_area_cm-1",
        ],
        sticks,
    )
    files.update(_plot(report, profiles))
    if cfg["width"] is not None:
        try:
            extra = _measurement(report, profiles)
        except ValueError as error:
            report["scenario"] = {"status": "withheld", "reason": str(error)}
        else:
            files.update(extra)
            report["scenario"] = {
                "status": "assumed_width",
                "traces": [k for k in extra if k.endswith(".json")],
            }
    report["difference_reference"] = (
        "First temperature and first control. Stick differences precede convolution."
    )
    report["artifacts_sha256"] = {k: hashlib.sha256(v).hexdigest() for k, v in files.items()}
    _write_artifacts(folder, files)
