"""Ideal-gas thermodynamics of sets of distinct nonlinear singlet minima.

Energies are per mole of the species indicated, including whole dimers.
The native Gibbs energy is an independent audit, never added to these terms.
"""

from __future__ import annotations

import math

import numpy as np

from .association import TORR_PA, R, molecular_ratio

H = 6.62607015e-34
KB = 1.380649e-23
C = 29979245800.0  # cm/s
AMU = 1.66053906660e-27
EH = 2625.49963948  # kJ/mol
P0 = 101325.0


def rrho(row, temperature, standard_pa=P0, *, soft_cm=0.0, electronic=None):
    """Use the recorded mass, Å geometry and unscaled frequencies at the specified T and p°."""
    t = float(temperature)
    if not (
        math.isfinite(t)
        and 1 <= t <= 5000
        and 0 < standard_pa < math.inf
        and math.isfinite(soft_cm)
        and soft_cm >= 0
    ):
        raise ValueError("Outside temperature, pressure or soft-mode domain")
    m = np.asarray(row["masses_u"], float)
    x = np.asarray(row["xyz"], float)
    nu = np.array([line["cm_1"] for line in row["lines"]], float)
    sigma = row["symmetry"]
    if (
        m.ndim != 1
        or len(m) < 3
        or x.shape != (len(m), 3)
        or len(nu) != len(m) * 3 - 6
        or not np.isfinite(m).all()
        or not np.isfinite(x).all()
        or np.any(m <= 0)
        or not np.isfinite(nu).all()
        or np.any(nu <= 0)
        or type(sigma) is not int
        or sigma < 1
        or row.get("multiplicity", 1) != 1
    ):
        raise ValueError("Incomplete or nonpositive minimum, symmetry or state")
    centered = (x - np.average(x, weights=m, axis=0)) * 1e-10
    second = (centered.T * (m * AMU)) @ centered
    moments = np.linalg.eigvalsh(np.eye(3) * np.trace(second) - second)
    if moments[0] <= 1e-7 * moments[-1]:
        raise ValueError("Linear or degenerate rotor")
    # One molecular partition function at volume kT/p°, no extra homodimer factorial.
    trans = (2 * math.pi * m.sum() * AMU * KB * t / H**2) ** 1.5 * KB * t / standard_pa
    rot = math.sqrt(math.pi) * np.prod(np.sqrt(8 * math.pi**2 * KB * t * moments)) / H**3 / sigma
    theta = H * C * nu / (KB * t)
    n = np.exp(-theta) / (-np.expm1(-theta))
    s_modes = theta * n - np.log(-np.expm1(-theta))
    if soft_cm:
        # Grimme-type free rotor interpolation applied to entropy only.
        inertia = H / (8 * math.pi**2 * C * nu)
        effective = inertia / (1 + inertia / 1e-44)
        rotor = 0.5 * (1 + np.log(8 * math.pi**3 * effective * KB * t / H**2))
        w = 1 / (1 + (soft_cm / nu) ** 4)
        s_modes = w * s_modes + (1 - w) * rotor
    entropy = {
        "translation": R * (math.log(trans) + 2.5),
        "rotation": R * (math.log(rot) + 1.5),
        "vibration": float(R * s_modes.sum()),
        "electronic": 0.0,
    }
    rt = R * t / 1000
    correction = {
        "translation_including_pV": 2.5 * rt,
        "rotation": 1.5 * rt,
        "zpe": float(rt * 0.5 * theta.sum()),
        "thermal_vibration": float(rt * (theta * n).sum()),
    }
    el = row["energy_Eh"] if electronic is None else electronic
    if not math.isfinite(el):
        raise ValueError("Invalid electronic energy")
    enthalpy = el * EH + sum(correction.values())
    return {
        "G_kJ_mol": enthalpy - t * sum(entropy.values()) / 1000,
        "H_kJ_mol": enthalpy,
        "electronic_Eh": el,
        "H_corrections_kJ_mol": correction,
        "entropy_J_mol_K": entropy,
        "moments_kg_m2": moments.tolist(),
        "sigma": sigma,
        "temperature_K": t,
        "standard_Pa": standard_pa,
        "entropy_interpolation_cm_1": soft_cm,
    }


def ensemble(rows, t, *, soft_cm=0.0, standard_pa=P0, refinement=None):
    """Log-sum over explicit structures. An electronic refinement must cover the same entire set."""
    ids = {r["id"] for r in rows}
    if len(ids) != len(rows) or (refinement is not None and set(refinement) != ids):
        raise ValueError("Inconsistent minimum IDs or partial electronic refinement")
    terms, weights, free = {}, {}, {}
    rt = R * t / 1000
    for size in (1, 2):
        logw = {}
        for row in rows:
            if row["size"] != size:
                continue
            key = row["id"]
            g = row.get("degeneracy", 1)
            if type(g) is not int or g < 1:
                raise ValueError("Invalid degeneracy")
            terms[key] = rrho(
                row,
                t,
                standard_pa,
                soft_cm=soft_cm,
                electronic=None if refinement is None else refinement[key],
            )
            logw[key] = math.log(g) - terms[key]["G_kJ_mol"] / rt
        if not logw:
            raise ValueError("Both monomer and bound dimer minima are required")
        offset = max(logw.values())
        factors = {k: math.exp(v - offset) for k, v in logw.items()}
        z = math.fsum(factors.values())
        free[size] = -rt * (offset + math.log(z))
        weights.update({key: f / z for key, f in factors.items()})
    if set(weights) != ids:
        raise ValueError("Unknown aggregate size")
    dg = free[2] - 2 * free[1]
    logk = -dg / rt
    return {
        "temperature_K": t,
        "standard_Pa": standard_pa,
        "terms": terms,
        "G_species_kJ_mol": [free[1], free[2]],
        "delta_G_kJ_mol": dg,
        "ln_K": logk,
        "K": math.exp(logk) if -708 < logk < 709 else None,
        "within_species": weights,
    }


def population(thermo, value, *, by_loading=False, shift=0.0):
    """Solve r(1 + b r) = K p/p° with b=1 for pressure or 2 for monomer equivalents."""
    t = thermo["temperature_K"]
    p = value * R * t if by_loading else value * TORR_PA
    if not math.isfinite(p) or not 1e-12 <= p <= 1e8:
        raise ValueError("Pressure outside numerical domain")
    b = 2 if by_loading else 1
    logk = thermo["ln_K"] - 1000 * shift / (R * t)
    z = logk + math.log(p / thermo["standard_Pa"])
    logr = math.log(2) + z - float(np.logaddexp(0.0, 0.5 * np.logaddexp(0.0, math.log(4 * b) + z)))
    logm = math.log(p) - float(np.logaddexp(0.0, math.log(b) + logr))
    logd = logm + logr
    pm, pd = math.exp(logm), math.exp(logd)
    balance = (pm + b * pd) / p - 1
    law = logd + math.log(thermo["standard_Pa"]) - 2 * logm - logk
    if abs(balance) > 1e-9 or abs(law) > 1e-9:
        raise ValueError("Population conservation failure")
    if abs(logk) < 300:
        analytic = molecular_ratio(math.exp(logk), p, thermo["standard_Pa"], acid_units=by_loading)
        if not math.isclose(analytic, math.exp(logr), rel_tol=1e-9):
            raise ValueError("Population differs from analytical mass action")
    return {
        "input": value,
        "pressure_torr": (pm + pd) / TORR_PA,
        "partial_pressures_torr": [pm / TORR_PA, pd / TORR_PA],
        "monomer_equivalents_mmol_L": (pm + 2 * pd) / (R * t),
        "concentrations_mol_L": [pm / (1000 * R * t), pd / (1000 * R * t)],
        "dimer_mole_fraction": pd / (pm + pd),
        "fraction_of_units_paired": 2 * pd / (pm + 2 * pd),
        "relative_mass_error": balance,
        "log_mass_action_error": law,
        "numerical_trace_underflow": min(pm, pd) == 0.0,
    }
