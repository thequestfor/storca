"""Reuse an unscaled ORCA force field for harmonic mass substitution."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .ir_contracts import sha256_file
from .ir_modes import NormalModeSet, match_normal_modes, _section
from .ir_render import _csv, _write_artifacts
from .local_mode_fd import (
    ANGSTROM_PER_BOHR, ATOMIC_MASS_UNIT_IN_ELECTRON_MASSES, DEBYE_PER_ATOMIC_DIPOLE,
    HARTREE_VIBRATIONAL_WAVENUMBER_CM_1, IR_INTENSITY_CONVERSION_KM_MOL,
)


def _solve(labels, xyz, masses, hessian, dipole):
    """Project out rigid motion using the center of mass for this isotopologue."""
    root = np.sqrt(masses)
    centered = xyz - np.average(xyz, axis=0, weights=masses)
    rigid = []
    for axis in np.eye(3):
        rigid.extend([(root[:, None] * axis).ravel(), (root[:, None] * np.cross(centered, axis)).ravel()])
    u, values, _ = np.linalg.svd(np.array(rigid).T, full_matrices=True)
    rank = int(np.sum(values > values[0] * 1e-9))
    if rank not in (5, 6) or rank == 3 * len(labels):
        raise ValueError("Degenerate geometry or no internal vibrational modes")
    basis = u[:, rank:] / root.repeat(3)[:, None]
    force, vectors = np.linalg.eigh(basis.T @ hessian @ basis)
    if np.any(force <= 0):
        raise ValueError("Nonpositive internal curvature. Supply a verified minimum.")
    modes = (basis @ vectors).T
    freq = HARTREE_VIBRATIONAL_WAVENUMBER_CM_1 * np.sqrt(force / ATOMIC_MASS_UNIT_IN_ELECTRON_MASSES)
    change = (modes @ dipole) * (DEBYE_PER_ATOMIC_DIPOLE / ANGSTROM_PER_BOHR)
    strengths = IR_INTENSITY_CONVERSION_KM_MOL * np.sum(change**2, axis=1)
    return NormalModeSet(freq, modes.reshape(len(freq), -1, 3), labels, xyz), strengths


def _parse(lines):
    def rows(section):
        return [line.split() for line in _section(lines, section)
                if line.strip() and not line.lstrip().startswith("#")]

    def data(section, size, width):
        header, *values = rows(section)
        if int(header[0]) != size or len(values) != size or any(len(r) < width for r in values):
            raise ValueError(f"Expected {size} complete {section} rows")
        return values

    if float(rows("frequency_scale_factor")[0][0]) != 1:
        raise ValueError("Use an unscaled frequency calculation")
    n = int(rows("atoms")[0][0])
    if not 2 <= n <= 300:
        raise ValueError("Isotope replay supports complete molecular Hessians for 2–300 atoms")
    atoms = data("atoms", n, 5)
    labels = tuple(r[0] for r in atoms)
    masses = np.array([float(r[1]) for r in atoms])
    xyz = np.array([r[2:5] for r in atoms], dtype=float)
    count = 3 * n
    dipole = np.array(data("dipole_derivatives", count, 3), dtype=float)
    ir = np.array(data("ir_spectrum", count, 3), dtype=float)
    if dipole.shape != (count, 3) or np.any(masses <= 0):
        raise ValueError("Malformed masses or dipole derivatives")
    records = iter(rows("hessian"))
    if int(next(records)[0]) != count:
        raise ValueError("Incomplete Hessian")
    hessian = np.full((count, count), np.nan)
    for header in records:
        cols = list(map(int, header))
        if min(cols) < 0 or max(cols) >= count or len(set(cols)) != len(cols) or np.isfinite(hessian[:, cols]).any():
            raise ValueError("Invalid or repeated Hessian columns")
        for i in range(count):
            row, *values = next(records)
            if int(row) != i or len(values) != len(cols):
                raise ValueError("Malformed Hessian block")
            hessian[i, cols] = values
    if not all(np.isfinite(array).all() for array in (xyz, masses, dipole, ir, hessian)):
        raise ValueError("Incomplete or nonfinite vibrational data")
    if not np.allclose(hessian, hessian.T, atol=1e-8, rtol=1e-6):
        raise ValueError("Asymmetric force constants")
    return labels, xyz, masses, hessian, dipole, ir


def isotope_report(path, substitutions):
    """Validate a parent spectrum, then change specified masses using RDKit isotope data."""
    from rdkit.Chem import GetPeriodicTable

    path = Path(path)
    source = sha256_file(path)
    try:
        labels, xyz, masses, hessian, dipole, ir = _parse(path.read_text().splitlines())
    except (IndexError, StopIteration) as exc:
        raise ValueError("Incomplete ORCA Hessian record") from exc
    if sha256_file(path) != source:
        raise ValueError("Hessian changed during analysis")
    isotope_masses = masses.copy()
    table = GetPeriodicTable()
    edits = []
    for spec in substitutions:
        site, number = map(int, spec.split("="))
        if not 1 <= site <= len(masses) or not 1 <= number <= 300:
            raise ValueError("Use a one-based atom index and isotope mass number")
        element = labels[site-1]
        mass = table.GetMassForIsotope(element, number)
        if mass <= 0 or isotope_masses[site-1] != masses[site-1] or abs(mass - masses[site-1]) < 1e-5:
            raise ValueError(f"Unknown, unchanged or repeated isotope at atom {site}")
        isotope_masses[site-1] = mass
        edits.append({"atom": site, "element": element, "mass_number": number, "parent_u": float(masses[site-1]),
                      "new_u": mass})
    if not edits:
        raise ValueError("Specify at least one atom to change")
    parent, original_i = _solve(labels, xyz, masses, hessian, dipole)
    offset = len(ir) - len(original_i)
    freq_error = abs(parent.frequencies_cm_1 - ir[offset:, 0])
    intensity_error = abs(original_i - ir[offset:, 2])
    if (np.any(ir[:offset, 0] != 0) or np.any(ir[offset:, 0] <= 0)
            or np.any(freq_error > 0.2) or not np.allclose(original_i, ir[offset:, 2], rtol=.005, atol=.1)):
        raise ValueError("Parent frequency/intensity replay disagrees with the ORCA IR table")
    changed, new_i = _solve(labels, xyz, isotope_masses, hessian, dipole)
    pairs = []
    for pair in match_normal_modes(parent, changed):
        i, j = pair["reference_mode"], pair["candidate_mode"]
        a, b = float(parent.frequencies_cm_1[i]), float(changed.frequencies_cm_1[j])
        pairs.append({"parent_mode": i+offset, "isotope_mode": j+offset,
                      "parent_cm_1": a, "isotope_cm_1": b, "shift_cm_1": b-a,
                      "parent_km_mol": float(original_i[i]), "isotope_km_mol": float(new_i[j]),
                      "overlap": pair["displacement_overlap"]})
    return {"kind": "harmonic_mass_substitution", "hessian_sha256": source, "edits": edits,
            "parent_max_error_cm_1": float(freq_error.max()), "parent_max_error_km_mol": float(intensity_error.max()),
            "native_jobs": 0, "modes": pairs, "experimental_predictor_validated": False,
            "scope": "Fixed geometry, Cartesian Hessian and dipole derivatives. Mode pairs are displacement matches. "
                     "Mixing and degeneracy can make individual assignments ambiguous. Parent replay checks "
                     "numerical consistency only. Verify the stationary point, molecular identity and environment independently."}


def write_isotope(path, substitutions, output):
    report = isotope_report(path, substitutions)
    _write_artifacts(Path(output), {
        "isotope.json": (json.dumps(report, indent=2, allow_nan=False) + "\n").encode(),
        "isotope.csv": _csv(report["modes"][0].keys(), [r.values() for r in report["modes"]])})
    return report
