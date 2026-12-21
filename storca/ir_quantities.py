"""Physical IR conversions, without peak normalization or spectral fitting.

The input ``strength_density`` is sum(I_i * phi_i(wavenumber)), where the
integrated molecular intensities I_i are in km/mol and each line profile phi_i
has unit area on a wavenumber axis in cm^-1. It is *not* ORCA's ``eps`` column
or an arbitrary/peak-normalized plotted spectrum. Ensemble/cluster weights must
already be normalized per molecule by the caller.

Convention basis (accessed 2026-11-01):
* ORCA 6.1 manual 5.18.1 calls ``Int`` the integrated coefficient in km/mol:
  https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/vibrations.html
* Dundas et al., JCTC 17 (2021), Table 1 identifies the km/mol intensity as
  Napierian integrated attenuation: https://doi.org/10.1021/acs.jctc.0c01323
* HITRAN defines molecular cross section by -ln(T)/(number_density * path_cm):
  https://hitran.org/docs/cross-sections-definitions/
* PNNL's liquid-methanol metadata defines ln(10)*K_decadic=4*pi*wavenumber*k:
  https://webbook.nist.gov/chemistry/silmarils-liquids-n-k/docs/META.MIR.PUR.Methanol.LIQ.SIGMA-ALDRICH.PNNL516863.pdf

Thus 1 km/mol = 1e5 cm/mol and division by N_A gives an integrated molecular
cross section in cm/molecule. With concentration in mol/L, the Napierian
linear coefficient is 100*c*strength_density (cm^-1); the decadic molar
coefficient is 100*strength_density/ln(10) (L mol^-1 cm^-1).

These are dimensional conversions of the modeled strengths, not a validation
of double-harmonic intensities, equilibrium populations, condensed-phase local
field corrections, or experimental agreement. Transmission here excludes
surface reflection, scattering and the instrument response. Those effects
must be applied separately to physical intensities before logarithms.
"""

from __future__ import annotations

import math
import numpy as np


AVOGADRO_MOL_1 = 6.02214076e23  # Exact SI value.
LN_10 = math.log(10.0)
INTENSITY_CONVENTION = "napierian_integrated_km_per_mol"


def _values(value, name: str) -> np.ndarray:
    result = np.asarray(value, dtype=float)
    if result.size == 0 or result.ndim > 1 or np.any(~np.isfinite(result)) or np.any(result < 0):
        raise ValueError(f"{name} must be a nonempty finite nonnegative scalar or vector")
    return result


def _positive(value: float, name: str) -> float:
    result = float(value)
    if not math.isfinite(result) or result <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return result


def _scaled(values: np.ndarray, factor: float) -> np.ndarray:
    with np.errstate(over="ignore", invalid="ignore"):
        result = values * factor
    if np.any(~np.isfinite(result)):
        raise ValueError("Physical quantity overflow")
    return result


def integrated_intensity_to_cross_section(intensity_km_mol) -> np.ndarray:
    """Napierian km/mol -> integrated cross section, cm/molecule.

    Integral is against wavenumber in cm^-1, not wavelength or log(wavenumber).
    """
    return _scaled(_values(intensity_km_mol, "Integrated intensity"), 1.0e5 / AVOGADRO_MOL_1)


def strength_density_to_cross_section(strength_density) -> np.ndarray:
    """Unit-area broadened Napierian km/mol -> cross section, cm^2/molecule."""
    return _scaled(_values(strength_density, "Strength density"), 1.0e5 / AVOGADRO_MOL_1)


def strength_density_to_molar_absorptivity(strength_density) -> np.ndarray:
    """Return decadic epsilon in L mol^-1 cm^-1, without any rescaling."""
    return _scaled(_values(strength_density, "Strength density"), 100.0 / LN_10)


def concentration_from_density(density_g_cm3: float, molar_mass_g_mol: float) -> float:
    """Pure-component density -> mol/L; mixtures require component concentration."""
    concentration = 1000.0 * _positive(density_g_cm3, "Density") / _positive(molar_mass_g_mol, "Molar mass")
    return _positive(concentration, "Calculated concentration")


def frame_class_concentrations(densities_g_cm3, class_counts, *, molecules_per_frame: int,
                               molar_mass_g_mol: float, frame_times_ps) -> dict:
    """Uniform-time mean class concentrations, retaining density correlations.

    The concentration for class j is <1000*rho(t)/M * N_j(t)/N>, not
    <1000*rho(t)/M>*<N_j(t)/N>. Missing classes remain missing concentration.
    This defines an average of snapshot linear coefficients, not a validation
    of equilibrium weights, finite-size corrections or a bulk-limit spectrum.
    """
    density = _values(densities_g_cm3, "Frame density")
    time = np.asarray(frame_times_ps, dtype=float)
    if (density.ndim != 1 or len(density) < 2 or np.any(density <= 0)
            or time.shape != density.shape or not np.isfinite(time).all()
            or np.any(np.diff(time) <= 0)
            or not np.allclose(np.diff(time), np.diff(time)[0], rtol=1e-5, atol=1e-4)):
        raise ValueError("Positive densities and uniformly spaced ordered frame times are required")
    if (isinstance(molecules_per_frame, (bool, np.bool_))
            or not isinstance(molecules_per_frame, (int, np.integer)) or molecules_per_frame < 1):
        raise ValueError("A positive integer molecule count is required")
    if isinstance(molar_mass_g_mol, (bool, np.bool_)):
        raise ValueError("Invalid molar mass")
    mass = _positive(molar_mass_g_mol, "Molar mass")
    rows = list(class_counts)
    if len(rows) != len(density) or any(not isinstance(row, dict) for row in rows):
        raise ValueError("One class-count dictionary is required for each frame")
    for row in rows:
        if any(not isinstance(key, str) or not key for key in row):
            raise ValueError("Class labels must be nonempty strings")
        if any(isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or n < 0
               for n in row.values()) or sum(row.values()) > molecules_per_frame:
            raise ValueError("Class counts must be nonnegative integers without overlapping population")
    concentration = _scaled(density, 1000.0/mass)
    total = float(concentration.mean())
    classes = {}
    for label in sorted({key for row in rows for key in row}):
        fraction = np.asarray([row.get(label,0)/molecules_per_frame for row in rows])
        mean_concentration = float(np.mean(concentration*fraction))
        classes[label] = {"mean_concentration_mol_L": mean_concentration,
                          "observed_molecule_fraction": float(fraction.mean()),
                          "coefficient_weight_fraction": mean_concentration/total}
    missing = np.asarray([1-sum(row.values())/molecules_per_frame for row in rows])
    unrepresented = float(np.mean(concentration*missing))
    return {"frame_count": len(rows), "mean_total_concentration_mol_L": total,
            "classes": classes, "unrepresented_concentration_mol_L": unrepresented,
            "represented_coefficient_fraction": 1-unrepresented/total,
            "molecules_per_frame": int(molecules_per_frame), "molar_mass_g_mol": mass,
            "frame_weighting": "uniform_time", "renormalization_performed": False,
            "scope": "Mean of snapshot linear coefficients at simulated volumes; bulk-limit and equilibrium validation remain required",
            "equilibrium_population_validated": False}


def strength_density_to_absorption_coefficient(
    strength_density, *, concentration_mol_L: float | None = None,
    density_g_cm3: float | None = None, molar_mass_g_mol: float | None = None,
) -> np.ndarray:
    """Return Napierian linear alpha in cm^-1.

    Supply exactly one concentration source: component mol/L, or pure-component
    density and molar mass. Zero concentration is allowed and yields no signal.
    """
    strength = _values(strength_density, "Strength density")
    has_density = density_g_cm3 is not None or molar_mass_g_mol is not None
    if concentration_mol_L is not None:
        if has_density:
            raise ValueError("Supply concentration or density/molar mass, not both")
        concentration = float(concentration_mol_L)
        if not math.isfinite(concentration) or concentration < 0:
            raise ValueError("Concentration must be finite and nonnegative")
    elif density_g_cm3 is not None and molar_mass_g_mol is not None:
        concentration = concentration_from_density(density_g_cm3, molar_mass_g_mol)
    else:
        raise ValueError("Supply concentration or both density and molar mass")
    return _scaled(strength, 100.0 * concentration)


def optical_k_to_absorption_coefficient(wavenumber_cm_1, extinction_index_k) -> np.ndarray:
    """Return Napierian alpha(cm^-1) = 4*pi*wavenumber(cm^-1)*k.

    k is the dimensionless imaginary refractive index, not an absorption
    coefficient or a molar absorptivity. Arrays must have exactly equal shapes;
    broadcasting a scalar over an unmatched spectrum is rejected.
    """
    wave = _values(wavenumber_cm_1, "Wavenumber")
    optical_k = _values(extinction_index_k, "Extinction index k")
    if wave.shape != optical_k.shape or np.any(wave <= 0):
        raise ValueError("Positive wavenumbers and k must have identical shapes")
    with np.errstate(over="ignore", invalid="ignore"):
        alpha = 4.0 * math.pi * wave * optical_k
    if np.any(~np.isfinite(alpha)):
        raise ValueError("Absorption coefficient overflow")
    return alpha


def napierian_to_decadic_coefficient(alpha_cm_1) -> np.ndarray:
    """Napierian alpha -> decadic linear coefficient, both in cm^-1."""
    return _values(alpha_cm_1, "Absorption coefficient") / LN_10


def absorbance_from_absorption_coefficient(alpha_cm_1, *, path_length_cm: float) -> np.ndarray:
    """Return base-10 absorbance A = alpha*path/ln(10)."""
    return _scaled(napierian_to_decadic_coefficient(alpha_cm_1), _positive(path_length_cm, "Path length"))


def transmission_from_absorption_coefficient(
    alpha_cm_1, *, path_length_cm: float, percent: bool = False,
) -> np.ndarray:
    """Physical T=exp(-alpha*path), optionally percent; no peak normalization.

    Numerical underflow at optically thick points correctly yields T=0. The
    direct absorbance function retains finite A where taking log(T) would fail.
    """
    alpha = _values(alpha_cm_1, "Absorption coefficient")
    path = _positive(path_length_cm, "Path length")
    with np.errstate(over="ignore", under="ignore"):
        result = np.exp(-alpha * path)
    return result * 100.0 if percent else result
