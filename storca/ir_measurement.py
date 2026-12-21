"""Quantitative transmission and ideal planar ATR measurement operators.

Input alpha is Napierian cm^-1; no target spectrum, fitting, arbitrary maximum
absorbance or implicit conversion from relative strength is accepted. The
detector model convolves sample and reference *intensities*, divides them,
then takes -log10. Gaussian FWHM is a standardized line-spread function, not a
claim to implement Norton--Beer, Happ--Genzel, or particular FTIR firmware.

Array edges use endpoint continuation; the returned trusted_window excludes
points whose finite kernel reaches outside the supplied spectrum. For real
measurements, acquire/model adequate guard bands rather than score these edges.
No noise, stray light, nonlinear detector response or window reflections are
invented. Arrays and canonical provenance/condition JSON are immutable.

References (retrieved 2026-11-01):
https://hitran.org/docs/cross-sections-definitions/
https://doi.org/10.1016/j.jqsrt.2013.11.018 (intensity/ILS convolution)
https://webs.optics.arizona.edu/gsmith/Fresnel.html (field and power coefficients)
https://webs.optics.arizona.edu/gsmith/FresnelCalculator.html (complex substrate)

The ATR path assumes a homogeneous isotropic semi-infinite passive sample, a
lossless real-index crystal, a single fixed incidence angle, and uncoupled
incoherent multiple reflections with fixed s/p power fractions. It requires
the entire complex sample response n+i*k, not alpha plus an invented constant
n. Supplying experimental optical standards tests the optical operator only;
it does not predict molecular absorption or validate novel chemical accuracy.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import json
import math
from pathlib import Path
from typing import Mapping

import numpy as np

from .ir_quantities import (
    absorbance_from_absorption_coefficient,
    strength_density_to_absorption_coefficient,
    transmission_from_absorption_coefficient,
)


@dataclass(frozen=True)
class InstrumentConfig:
    gaussian_fwhm_cm_1: float | None = None
    kernel_truncation_sigma: float = 8.0

    def __post_init__(self):
        if self.gaussian_fwhm_cm_1 is not None:
            _positive(self.gaussian_fwhm_cm_1, "Gaussian FWHM")
        if not math.isfinite(self.kernel_truncation_sigma) or self.kernel_truncation_sigma < 6:
            raise ValueError("Gaussian kernel truncation must be finite and at least six sigma")


@dataclass(frozen=True)
class IRMeasurementResult:
    wavenumber_cm_1: np.ndarray
    intrinsic_ratio: np.ndarray
    measured_ratio: np.ndarray
    intrinsic_absorbance: np.ndarray
    measured_absorbance: np.ndarray
    trusted_window: np.ndarray
    provenance_json: str

    @property
    def provenance(self) -> dict:
        """A disposable decoded copy; changing it cannot alter the stored record."""
        return json.loads(self.provenance_json)


def _positive(value: float, name: str) -> float:
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return value


def _vector(value, name: str, *, positive: bool = False) -> np.ndarray:
    value = np.asarray(value, dtype=float)
    if value.ndim != 1 or len(value) < 3 or not np.all(np.isfinite(value)):
        raise ValueError(f"{name} must be a finite vector with at least three points")
    if np.any(value <= 0 if positive else value < 0):
        raise ValueError(f"{name} must be {'positive' if positive else 'nonnegative'}")
    return value


def _grid(value) -> tuple[np.ndarray, float]:
    wave = _vector(value, "Wavenumber", positive=True)
    steps = np.diff(wave)
    if np.any(steps <= 0) or not np.allclose(steps, steps[0], rtol=1e-6, atol=1e-9):
        raise ValueError("Measurement requires a uniformly spaced increasing wavenumber grid")
    return wave, float(steps[0])


def _same(value, wave: np.ndarray, name: str, *, positive=False) -> np.ndarray:
    value = _vector(value, name, positive=positive)
    if value.shape != wave.shape:
        raise ValueError(f"{name} must match the wavenumber shape without broadcasting")
    return value


def _frozen_array(value) -> np.ndarray:
    value = np.ascontiguousarray(value)
    return np.frombuffer(value.tobytes(), dtype=value.dtype).reshape(value.shape)


def _array_hash(value) -> str:
    value = np.asarray(value)
    canonical = np.ascontiguousarray(value, dtype="<f8")
    digest = hashlib.sha256()
    digest.update(json.dumps({"shape": list(value.shape), "dtype": "float64-little-endian"}, sort_keys=True).encode())
    digest.update(canonical.tobytes())
    return digest.hexdigest()


def _kernel(step: float, config: InstrumentConfig) -> np.ndarray:
    fwhm = config.gaussian_fwhm_cm_1
    if fwhm is None:
        return np.ones(1)
    if step > fwhm / 4.0:
        raise ValueError("Grid must provide at least four samples per Gaussian FWHM")
    sigma = fwhm / (2 * math.sqrt(2 * math.log(2)))
    half_width = math.ceil(config.kernel_truncation_sigma * sigma / step)
    if half_width > 1_000_000:
        raise ValueError("Requested instrument kernel exceeds supported allocation")
    offsets = np.arange(-half_width, half_width + 1) * step
    kernel = np.exp(-0.5 * (offsets / sigma) ** 2)
    return kernel / kernel.sum()


def _blur(signal: np.ndarray, kernel: np.ndarray) -> np.ndarray:
    half = len(kernel) // 2
    if not half:
        return signal.copy()
    return np.convolve(np.pad(signal, (half, half), mode="edge"), kernel, mode="valid")


def _finish(wave, numerator, denominator, *, instrument, condition, source_arrays,
            details, intrinsic_absorbance=None) -> IRMeasurementResult:
    wave, step = _grid(wave)
    metadata = dict(condition or {})
    measurement = metadata.get("measurement") or {}
    if not isinstance(measurement, Mapping):
        raise ValueError("Condition measurement must be a mapping")
    geometry = measurement.get("geometry")
    allowed = {None, details["measurement_geometry"]}
    if details["measurement_geometry"] == "transmission":
        allowed.add("gas-cell")
    if geometry not in allowed:
        raise ValueError("Measurement geometry disagrees with physical renderer")
    resolution = measurement.get("resolution_cm_1")
    if resolution is not None and (instrument.gaussian_fwhm_cm_1 is None or not
            math.isclose(_positive(resolution, "Recorded resolution"), instrument.gaussian_fwhm_cm_1, rel_tol=1e-9)):
        raise ValueError("Recorded resolution disagrees with instrument model")
    apodization = measurement.get("apodization")
    if apodization is not None and str(apodization).lower() != "gaussian":
        raise ValueError("Only a standardized Gaussian line-spread model is implemented")
    if apodization is not None and instrument.gaussian_fwhm_cm_1 is None:
        raise ValueError("An apodized measurement cannot use the ideal instrument model")
    if details["measurement_geometry"] == "atr":
        angle = measurement.get("atr_incidence_angle_degrees")
        if angle is not None and not math.isclose(float(angle), details["incidence_angle_degrees"], abs_tol=1e-9):
            raise ValueError("Recorded ATR angle disagrees with optical model")
    numerator = _same(numerator, wave, "Sample intensity")
    denominator = _same(denominator, wave, "Reference intensity", positive=True)
    kernel = _kernel(step, instrument)
    sampled_reference = _blur(denominator, kernel)
    if np.any(sampled_reference <= 0):
        raise ValueError("Instrument reference intensity underflow")
    intrinsic = numerator / denominator
    sampled_signal = _blur(numerator, kernel)
    measured = sampled_signal / sampled_reference
    with np.errstate(divide="ignore"):
        intrinsic_a = -np.log10(intrinsic) if intrinsic_absorbance is None else intrinsic_absorbance
        measured_a = -np.log10(measured)
    trusted = np.ones(wave.shape, dtype=bool)
    half = len(kernel) // 2
    tail_limited = np.zeros_like(trusted)
    if half:
        # A finite log can be very wrong in a black band. For the sampled
        # Gaussian, the integral from the last included point bounds the
        # omitted mass. With endpoint extension each convolution can change
        # by at most that fraction of the input range. Require 0.1% per arm.
        tail = math.erfc(instrument.kernel_truncation_sigma / math.sqrt(2))
        tail_limited = ((sampled_signal < 1000 * tail * np.ptp(numerator))
                        | (sampled_reference < 1000 * tail * np.ptp(denominator)))
        # Preserve exact underflow as +inf. Keep the edge mask contiguous
        # so downstream comparison cannot interpolate across a rejected band.
        measured_a[tail_limited & (measured > 0)] = np.nan
        trusted[:half] = False
        trusted[-half:] = False
    hashes = {name: _array_hash(value) for name, value in source_arrays.items()}
    hashes.update({"wavenumber_cm_1": _array_hash(wave), "instrument_kernel": _array_hash(kernel),
                   "intrinsic_ratio": _array_hash(intrinsic), "measured_ratio": _array_hash(measured),
                   "intrinsic_absorbance": _array_hash(intrinsic_a), "measured_absorbance": _array_hash(measured_a),
                   "trusted_window": _array_hash(trusted)})
    provenance = {
        "schema_version": 1, "kind": "physical_ir_measurement",
        "condition": metadata, "instrument": asdict(instrument),
        "line_spread_model": "ideal" if instrument.gaussian_fwhm_cm_1 is None else "standardized_gaussian",
        "operation_order": "convolve_sample_and_reference_intensities_then_ratio_then_negative_log10",
        "edge_policy": "constant_endpoint_extension_with_guard_band_mask",
        "trusted_points": int(trusted.sum()), "points": len(wave),
        "kernel_tail_limited_points": int(tail_limited.sum()),
        "kernel_tail_relative_tolerance_per_arm": .001 if half else None,
        "zero_measured_ratio_points": int(np.count_nonzero(measured == 0)),
        "array_hashes": hashes, "experimental_validation": "not_established_by_rendering",
        "implementation_sources": {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
            for name in ("ir_measurement.py", "ir_quantities.py")},
        **details,
    }
    encoded = json.dumps(provenance, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return IRMeasurementResult(*(_frozen_array(a) for a in
        (wave, intrinsic, measured, intrinsic_a, measured_a, trusted)), encoded)


def render_transmission(
    wavenumber_cm_1, alpha_cm_1, *, path_length_cm: float,
    instrument: InstrumentConfig | None = None, incident_intensity=None,
    condition: Mapping | None = None,
) -> IRMeasurementResult:
    """Render physical transmission; no interface/reflection losses are assumed.

    condition records sample metadata but does not by itself assert experimental
    compatibility. Explicit path_length_cm is authoritative; contradictory
    measurement.path_length_mm metadata is rejected.
    """
    wave, _ = _grid(wavenumber_cm_1)
    alpha = _same(alpha_cm_1, wave, "Napierian absorption coefficient")
    path = _positive(path_length_cm, "Path length")
    metadata = dict(condition or {})
    measurement = metadata.get("measurement") or {}
    if not isinstance(measurement, Mapping):
        raise ValueError("Condition measurement must be a mapping")
    if measurement.get("geometry") not in {None, "transmission", "gas-cell"}:
        raise ValueError("Transmission renderer requires transmission/gas-cell metadata")
    recorded_path = measurement.get("path_length_mm")
    if recorded_path is not None and not math.isclose(float(recorded_path) / 10, path, rel_tol=1e-9):
        raise ValueError("Explicit path length disagrees with condition metadata")
    incident = np.ones_like(wave) if incident_intensity is None else _same(incident_intensity, wave, "Incident intensity", positive=True)
    transmission = transmission_from_absorption_coefficient(alpha, path_length_cm=path)
    return _finish(wave, incident * transmission, incident,
        instrument=instrument or InstrumentConfig(), condition=metadata,
        source_arrays={"alpha_cm_1": alpha, "incident_intensity": incident},
        details={"measurement_geometry": "transmission", "path_length_cm": path,
                 "incident_model": "flat_unit_intensity" if incident_intensity is None else "supplied_physical_intensity",
                 "sample_model": "homogeneous_absorption_no_surface_or_scattering_losses"},
        intrinsic_absorbance=absorbance_from_absorption_coefficient(alpha, path_length_cm=path))


def render_strength_density_transmission(
    wavenumber_cm_1, strength_density, *, path_length_cm: float,
    concentration_mol_L: float | None = None, density_g_cm3: float | None = None,
    molar_mass_g_mol: float | None = None, instrument: InstrumentConfig | None = None,
    incident_intensity=None, condition: Mapping | None = None,
) -> IRMeasurementResult:
    """Convert area-normalized Napierian km/mol profiles and render transmission."""
    wave, _ = _grid(wavenumber_cm_1)
    strength = _same(strength_density, wave, "Strength density")
    alpha = strength_density_to_absorption_coefficient(strength,
        concentration_mol_L=concentration_mol_L, density_g_cm3=density_g_cm3,
        molar_mass_g_mol=molar_mass_g_mol)
    result = render_transmission(wave, alpha, path_length_cm=path_length_cm,
        instrument=instrument, incident_intensity=incident_intensity, condition=condition)
    provenance = result.provenance
    provenance["array_hashes"]["napierian_strength_density"] = _array_hash(strength)
    provenance["strength_conversion"] = {"input_convention": "unit_area_broadened_napierian_km_per_mol",
        "concentration_mol_L": concentration_mol_L, "density_g_cm3": density_g_cm3,
        "molar_mass_g_mol": molar_mass_g_mol}
    return IRMeasurementResult(result.wavenumber_cm_1, result.intrinsic_ratio,
        result.measured_ratio, result.intrinsic_absorbance, result.measured_absorbance,
        result.trusted_window, json.dumps(provenance, sort_keys=True, separators=(",", ":"), allow_nan=False))


def fresnel_reflectance(sample_n, sample_k, *, crystal_n, incidence_angle_degrees: float):
    """Return s/p power reflectance for a passive isotropic half-space n+i*k.

    Input vectors must share shape; crystal_n may be scalar or a matched real
    positive spectrum. The passive square-root branch is selected explicitly.
    """
    n = _vector(sample_n, "Sample n", positive=True)
    k = _same(sample_k, n, "Sample k")
    crystal = np.asarray(crystal_n, dtype=float)
    if crystal.ndim == 0:
        crystal = np.full_like(n, _positive(float(crystal), "Crystal n"))
    else:
        crystal = _same(crystal, n, "Crystal n", positive=True)
    angle = float(incidence_angle_degrees)
    if not math.isfinite(angle) or not 0 <= angle < 90:
        raise ValueError("Incidence angle must be in [0, 90) degrees")
    theta = math.radians(angle)
    substrate = n + 1j * k
    q = np.sqrt(substrate ** 2 - (crystal * math.sin(theta)) ** 2 + 0j)
    q = np.where((q.imag < 0) | ((q.imag == 0) & (q.real < 0)), -q, q)
    incident_q = crystal * math.cos(theta)
    rs = (incident_q - q) / (incident_q + q)
    rp = (substrate ** 2 * math.cos(theta) - crystal * q) / (substrate ** 2 * math.cos(theta) + crystal * q)
    s, p = np.abs(rs) ** 2, np.abs(rp) ** 2
    if np.any(~np.isfinite(s)) or np.any(~np.isfinite(p)) or np.any(s > 1 + 1e-12) or np.any(p > 1 + 1e-12):
        raise ValueError("Nonfinite/nonpassive Fresnel result")
    return np.minimum(s, 1), np.minimum(p, 1)


def render_atr_from_optical_constants(
    wavenumber_cm_1, sample_n, sample_k, *, crystal_n,
    incidence_angle_degrees: float, reflections: int, p_power_fraction: float,
    reference_n: float, optical_response_role: str,
    instrument: InstrumentConfig | None = None, condition: Mapping | None = None,
) -> IRMeasurementResult:
    """Ideal planar ATR relative to an explicitly specified nonabsorbing blank.

    optical_response_role is modeled_sample or independent_optical_standard.
    The latter is an optics check and must never be called molecular prediction.
    The reference must be in total internal reflection throughout the grid.
    """
    wave, _ = _grid(wavenumber_cm_1)
    n = _same(sample_n, wave, "Sample n", positive=True)
    k = _same(sample_k, wave, "Sample k")
    if optical_response_role not in {"modeled_sample", "independent_optical_standard"}:
        raise ValueError("Declare modeled_sample or independent_optical_standard optical response")
    if isinstance(reflections, bool) or not isinstance(reflections, int) or reflections < 1:
        raise ValueError("Reflections must be a positive integer")
    fraction = float(p_power_fraction)
    if not math.isfinite(fraction) or not 0 <= fraction <= 1:
        raise ValueError("p power fraction must be in [0,1]")
    reference_n = _positive(reference_n, "Reference n")
    crystal = np.broadcast_to(np.asarray(crystal_n, dtype=float), wave.shape)
    if np.any(crystal * math.sin(math.radians(incidence_angle_degrees)) <= reference_n):
        raise ValueError("ATR reference must satisfy total internal reflection at every point")
    s, p = fresnel_reflectance(n, k, crystal_n=crystal, incidence_angle_degrees=incidence_angle_degrees)
    ref_s, ref_p = fresnel_reflectance(np.full_like(wave, reference_n), np.zeros_like(wave),
        crystal_n=crystal, incidence_angle_degrees=incidence_angle_degrees)
    sample = (1 - fraction) * s ** reflections + fraction * p ** reflections
    reference = (1 - fraction) * ref_s ** reflections + fraction * ref_p ** reflections
    return _finish(wave, sample, reference, instrument=instrument or InstrumentConfig(), condition=condition,
        source_arrays={"sample_n": n, "sample_k": k, "crystal_n": crystal},
        details={"measurement_geometry": "atr", "incidence_angle_degrees": incidence_angle_degrees,
            "reflections": reflections, "p_power_fraction": fraction, "reference_n": reference_n,
            "optical_response_role": optical_response_role,
            "incident_model": "flat_unit_intensity",
            "sample_model": "homogeneous_isotropic_semi_infinite_passive_sample_lossless_crystal"})
