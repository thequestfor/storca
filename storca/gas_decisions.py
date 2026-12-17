"""Transparent planning scores, kept separate from physical ensemble weights."""

from __future__ import annotations

import math
from itertools import combinations

from .association import R
from .gas_thermo import EH


def select(candidates, temperature, slots=2, stress_kj=5.0, *, focus=None, symbols=()):
    """Prioritize a plausible spectroscopic contribution, keeping one exploration slot.

    The contact count is a leverage proxy before a Hessian is available. The
    energy perturbation is a scenario, not a probability distribution. All
    candidates in one allocation have the same number of atoms.
    """
    if slots < 1 or temperature <= 0 or stress_kj < 0:
        raise ValueError("Invalid allocation settings")
    if not candidates:
        return {"selected": [], "energy_only": [], "diversity_only": [], "scores": {}}
    ordered = sorted(candidates, key=lambda c: (c["energy_Eh"], c["id"]))
    best = ordered[0]["energy_Eh"]
    scores = {}
    for row in ordered:
        gap = (row["energy_Eh"] - best) * EH
        relative = math.exp(-max(0.0, gap - stress_kj) * 1000 / (R * temperature))
        nominal = math.exp(-gap * 1000 / (R * temperature))
        # A donor stretch near an identified contact has explicit leverage.
        # Other bands have no validated pre-Hessian intensity surrogate.
        contacts = row["contacts"]
        if focus and symbols:
            contacts = [
                c
                for c in contacts
                if focus == symbols[c[0] % len(symbols)] + "-H stretch"
                or (focus == "C=O stretch" and symbols[c[2] % len(symbols)] == "O")
            ]
        leverage = 1 + len(contacts)
        scores[row["id"]] = {
            "gap_kJ_mol": gap,
            "nominal_energy_factor": nominal,
            "favorable_scenario_factor": relative,
            "contact_leverage": leverage,
            "priority": leverage * (0.75 * relative + 0.25 * nominal),
        }
    first = ordered[0]
    chosen = [first]
    diverse = [first]
    for i in range(1, min(slots, len(candidates))):

        def novelty(row, picked):
            return (
                int(all(row["motif"] != r["motif"] for r in picked)),
                int(all(row.get("parents") != r.get("parents") for r in picked)),
            )

        eligible = [r for r in ordered if r not in chosen]
        diverse.append(max((r for r in ordered if r not in diverse), key=lambda r: novelty(r, diverse)))
        chosen.append(
            max(
                eligible,
                key=lambda r: (
                    novelty(r, chosen)[0] if i == 1 else 0,
                    scores[r["id"]]["priority"],
                    novelty(r, chosen)[1],
                ),
            )
        )
    return {
        "selected": [r["id"] for r in chosen],
        "energy_only": [r["id"] for r in ordered[:slots]],
        "diversity_only": [r["id"] for r in diverse],
        "scores": scores,
        "stress_kJ_mol": stress_kj,
        "focus": focus,
        "rule": "Minimum energy first. Reserve a new motif if available. Rank remaining ties "
        "by (75% favorable + 25% nominal) energy factor times 1 + relevant contact count. "
        "Equal cost per structure within a stoichiometry. Heuristic only.",
    }


def pressure_design(points, band, *, area_sd=None, max_area=None):
    """Local information for ln K from a difference in log area ratios.

    Noise is an independently specified SD of each resolved integrated area,
    including reduction and baseline errors. No extrapolation to unknown noise.
    """
    if area_sd is not None and not 0 < area_sd < math.inf:
        raise ValueError("Area SD must be positive and finite")
    if max_area is not None and not 0 < max_area < math.inf:
        raise ValueError("Maximum usable area must be positive and finite")
    if not band or len(points) < 2:
        return {"status": "requires_two_pressures_and_a_resolved_band_pair"}
    options = []
    for a, b in combinations(points, 2):
        areas = [v for p in (a, b) for v in p["bands"][band]["integrated_decadic_absorbance_cm_1"]]
        sensitivity = abs(1 / (1 + a["dimer_mole_fraction"]) - 1 / (1 + b["dimer_mole_fraction"]))
        row = {
            "pressures_torr": [a["pressure_torr"], b["pressure_torr"]],
            "absolute_log_sensitivity": sensitivity,
            "weakest_area_cm_1": min(areas),
            "strongest_area_cm_1": max(areas),
            "score": None,
        }
        if min(areas) <= 0 or sensitivity <= 1e-12:
            row["reason"] = "unresolved ratio or limiting pressure law"
        elif max_area is not None and max(areas) > max_area:
            row["reason"] = "above declared linear area range"
        elif area_sd and min(areas) < 5 * area_sd:
            row["reason"] = "below five times declared area SD"
        elif area_sd:
            row["score"] = sensitivity / math.hypot(*(area_sd / v for v in areas))
            row["linearized_sd_log_K"] = 1 / row["score"]
        else:
            row["score"] = sensitivity
        options.append(row)
    best = max((r for r in options if r["score"] is not None), key=lambda r: r["score"], default=None)
    return {
        "status": "conditional" if best else "no_usable_pair",
        "band": band,
        "pairs": options,
        "recommended_pair": best,
        "area_sd_cm_1": area_sd,
        "maximum_area_cm_1": max_area,
        "criterion": (
            "log K sensitivity divided by propagated log-ratio SD, independent equal "
            "absolute area errors, minimum 5 SD"
            if area_sd
            else "log K sensitivity only, equal fractional precision assumed"
        ),
        "limits": "Exact pressures, equal cost, fixed T, constant relative strength, resolved linear areas. "
        "Check actual resolution, path linearity and transmission range separately.",
    }


def reference_design(report, focus, area_sd, max_area):
    """A single pair must be usable under both equilibrium explanations."""
    if report["control"] != "species_pressure_torr":
        raise ValueError("Measurement design needs a series at controlled species pressure")
    band = focus or report["model"]["response"]["bands"][0]["label"]
    if band not in report["points"][0]["D"]["bands"]:
        raise ValueError("Choose an existing reference band")
    alternatives = {
        model: pressure_design(
            [p[model] for p in report["points"]], band, area_sd=area_sd, max_area=max_area
        )
        for model in ("C", "D")
    }
    if "pairs" not in alternatives["D"]:
        raise ValueError("Measurement design needs at least two pressures")
    pairs = [
        {"pressures_torr": a["pressures_torr"], "worst_score": min(a["score"], b["score"])}
        for a, b in zip(alternatives["C"]["pairs"], alternatives["D"]["pairs"])
        if None not in (a["score"], b["score"])
    ]
    return {
        "band": band,
        "alternatives": alternatives,
        "criterion": "maximize worst score across C and D",
        "recommended_pair": max(pairs, key=lambda p: p["worst_score"], default=None),
    }
