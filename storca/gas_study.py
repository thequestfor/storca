"""One gas experiment from species evidence, with no dependency on reference targets."""

from __future__ import annotations

import math

import numpy as np
from rdkit import Chem

from .gas_decisions import pressure_design
from .gas_search import _maps, _motions, fit_errors
from .gas_thermo import ensemble, population
from .ir_quantities import LN_10, strength_density_to_absorption_coefficient


def mirror_coverage(mol, rows):
    """Check distinct wells for an unrepresented mirror in an achiral gas.

    Inversion followed by a proper rotation spans all improper rotations.
    Reflect the *whole* pair. Reflecting its fragments independently would
    invent other arrangements with unknown energies and dipole responses.
    """
    if Chem.FindPotentialStereo(mol) or any(r.get("degeneracy", 1) != 1 for r in rows):
        return {"status": "excluded_stereochemistry_or_explicit_weights", "unmatched": []}
    maps = _maps(mol)
    matches, unmatched, ambiguous = {}, [], []
    for size in (1, 2):
        group = [r for r in rows if r["size"] == size]
        if not group:
            continue
        motions = _motions(maps, size)
        for row in group:
            mirror = -np.asarray(row["xyz"])
            # Allow a generous tolerance for declaring an image already covered,
            # but require a tight match to resolve its identity.
            near = {}
            for other in group:
                errors = fit_errors(mirror, other["xyz"], motions, 0.12)
                if errors.size and errors.min() <= 0.12:
                    near[other["id"]] = float(errors.min())
            key = row["id"]
            if not near:
                unmatched.append(key)
            elif len(near) != 1 or min(near.values()) > 0.01:
                ambiguous.append(key)
            else:
                matches[key] = next(iter(near))
    return {
        "status": "geometric_screen",
        "matches": matches,
        "unmatched": unmatched,
        "ambiguous": ambiguous,
        "limits": "An absent image can be a separate well or an unresolved large-amplitude motion.",
    }


def _response(rows, thermo, value, path_mm, by_loading, *, shift=0.0, intensity_factor=1.0):
    point = population(thermo, value, by_loading=by_loading, shift=shift)
    signals = {}
    concentrations = {}
    for row in rows:
        species = row["size"] - 1
        concentration = point["concentrations_mol_L"][species] * thermo["within_species"][row["id"]]
        concentrations[row["id"]] = concentration
        for mode in row["lines"]:
            # Use the intact complex intensity once. No division by aggregation number.
            strength = mode["km_mol"] * (intensity_factor if species else 1.0)
            area = float(
                strength_density_to_absorption_coefficient(strength, concentration_mol_L=concentration)
            )
            pair = signals.setdefault(mode["character"], [[0.0, 0.0], [0.0, 0.0]])
            pair[species][0] += area
            pair[species][1] += area * mode["cm_1"]
    bands = {}
    for key, values in signals.items():
        areas = [v[0] for v in values]
        total = sum(areas)
        bands[key] = {
            "integrated_alpha_cm_2": areas,
            "integrated_decadic_absorbance_cm_1": [a * path_mm / (10 * LN_10) for a in areas],
            "dimer_area_fraction": areas[1] / total if total else None,
            "area_ratio_D_over_M": areas[1] / areas[0] if areas[0] else None,
            "centroid_cm_1": sum(v[1] for v in values) / total if total else None,
        }
    return dict(point, concentrations_by_minimum_mol_L=concentrations, bands=bands)


def series(
    rows,
    temperatures,
    values,
    *,
    by_loading=False,
    path_mm=130.0,
    area_sd=None,
    max_area=None,
    focus=None,
    mirrors=None,
):
    """Use explicit, named stress tests instead of treating model spread as a confidence interval."""
    if not rows or not 0 < path_mm < math.inf:
        raise ValueError("Need matched minima and a physical path")
    result = []
    for t in temperatures:
        main = ensemble(rows, t)
        pts = [_response(rows, main, v, path_mm, by_loading) for v in values]
        shared = {
            key
            for key, b in pts[0]["bands"].items()
            if key.endswith(" stretch") and min(b["integrated_alpha_cm_2"]) > 0
        }
        band = focus
        if band is None and shared:
            band = max(sorted(shared), key=lambda k: min(pts[0]["bands"][k]["integrated_alpha_cm_2"]))
        design = pressure_design(
            pts, band if band in shared else None, area_sd=area_sd, max_area=max_area
        )
        if by_loading:
            design = {"status": "requires_control_of_species_pressure"}

        def summaries(points, band=band):
            return [
                {
                    "paired": p["fraction_of_units_paired"],
                    "total_decadic_area_cm_1": sum(
                        p["bands"].get(band, {}).get("integrated_decadic_absorbance_cm_1", [])
                    ),
                    "dimer_area_fraction": p["bands"].get(band, {}).get("dimer_area_fraction"),
                    "centroid_cm_1": p["bands"].get(band, {}).get("centroid_cm_1"),
                }
                for p in points
            ]

        scenarios = {}

        def add(name, subset, model, scenarios=scenarios, **kwargs):
            alt = [_response(subset, model, v, path_mm, by_loading, **kwargs) for v in values]
            scenarios[name] = {
                "delta_G_kJ_mol": model["delta_G_kJ_mol"] + kwargs.get("shift", 0.0),
                "points": summaries(alt),
            }

        add("soft_entropy_100_cm_1", rows, ensemble(rows, t, soft_cm=100.0))
        if mirrors and mirrors["unmatched"]:
            # One simultaneous stress test. Keep the frozen one-entry-per-well
            # baseline and the native minimum list unchanged.
            extra = [dict(r, degeneracy=2) if r["id"] in mirrors["unmatched"] else r for r in rows]
            model = ensemble(extra, t)
            add("distinct_mirror_wells", extra, model)
            scenarios["distinct_mirror_wells"].update(
                doubled_ids=mirrors["unmatched"],
                within_species=model["within_species"],
                delta_ln_K=model["ln_K"] - main["ln_K"],
            )

        for dg in [-5.0, 5.0]:
            add(f"dG_shift_{dg:+g}_kJ_mol", rows, main, shift=dg)
        for factor in [0.5, 2.0]:
            add(f"dimer_intensities_x{factor:g}", rows, main, intensity_factor=factor)
        for row in rows:
            subset = [r for r in rows if r["id"] != row["id"]]
            if len({r["size"] for r in subset}) == 2:
                add("omit_" + row["id"], subset, ensemble(subset, t))
        nominal = summaries(pts)
        for scenario in scenarios.values():
            differences = [
                abs(a["dimer_area_fraction"] - b["dimer_area_fraction"])
                for a, b in zip(scenario["points"], nominal)
                if None not in (a["dimer_area_fraction"], b["dimer_area_fraction"])
            ]
            scenario["max_change_in_dimer_area_fraction"] = max(differences, default=None)
            scenario["max_change_in_total_decadic_area_cm_1"] = (
                max(
                    abs(a["total_decadic_area_cm_1"] - b["total_decadic_area_cm_1"])
                    for a, b in zip(scenario["points"], nominal)
                )
                if band in shared
                else None
            )
            scenario["band_lost"] = any(
                a["dimer_area_fraction"] is None and b["dimer_area_fraction"] is not None
                for a, b in zip(scenario["points"], nominal)
            )
        largest = max(
            (k for k, v in scenarios.items() if v["max_change_in_dimer_area_fraction"] is not None),
            key=lambda k: scenarios[k]["max_change_in_dimer_area_fraction"],
            default=None,
        )
        lost = [k for k, v in scenarios.items() if v["band_lost"]]
        if lost:
            largest = lost[0]
        result.append(
            {
                "thermochemistry": main,
                "points": pts,
                "focus": band,
                "design": design,
                "scenarios": scenarios,
                "largest_tested_area_effect": largest,
                "next_calculation": _next(largest),
            }
        )
    return result


def _next(largest):
    if largest is None:
        return "Confirm a common assigned band and search additional contact classes."
    if largest == "distinct_mirror_wells":
        return "Check torsional barriers and the missing mirror configurations before interpreting populations."
    if largest.startswith("soft"):
        return "Check low modes with torsional scans or a hindered rotor calculation."
    if largest.startswith("omit"):
        return "Expand conformer sampling around " + largest[5:] + " and test other minima."
    if largest.startswith("dimer"):
        return "Test the intensity ratio with a second dipole response method or calibrated standards."
    return "Refine the monomer and dimer relative energies consistently and test the association free energy."
