"""Render a declared IR sample/measurement from source-bound data."""

from __future__ import annotations

import csv
from hashlib import sha256
import io
import json
import math
from pathlib import Path

import numpy as np

from .ir_contracts import ExperimentalCondition, MeasurementCondition, sha256_file
from .ir_evaluation import OBSERVABLE, _read
from .ir_measurement import InstrumentConfig, render_atr_from_optical_constants, render_transmission
from .ir_quantities import concentration_from_density


_COMMON = {"path", "sha256", "wavenumber_column", "quantity"}
_STRENGTH_DENSITY = "napierian_strength_density"
_ATR_OPTIONS = {"crystal_n", "incidence_angle_degrees", "reflections", "p_power_fraction",
                "reference_n", "optical_response_role"}


def _fields(value, *, required, optional=(), name):
    if not isinstance(value, dict) or not required <= value.keys() or value.keys() - required - set(optional):
        raise ValueError(f"{name} needs {', '.join(sorted(required))} and only the supported fields")
    return value


def _number(value, *, name, positive=False):
    if (isinstance(value, bool) or not isinstance(value, (int, float))
            or not math.isfinite(value) or (positive and value <= 0)):
        raise ValueError(f"{name} must be a finite {'positive ' if positive else ''}number")
    return float(value)


def _instrument(raw, condition):
    fields = {"gaussian_fwhm_cm_1", "kernel_truncation_sigma"}
    _fields(raw, required=set(), optional=fields, name="Instrument")
    kwargs = {key: _number(value, name=key, positive=True) for key, value in raw.items()}
    if "gaussian_fwhm_cm_1" not in kwargs:
        kwargs["gaussian_fwhm_cm_1"] = condition.measurement.resolution_cm_1
    return InstrumentConfig(**kwargs)


def _descriptor_path(descriptor, root, columns):
    if (not isinstance(descriptor["path"], str) or not descriptor["path"]
            or not isinstance(descriptor["sha256"], str) or len(descriptor["sha256"]) != 64
            or any(not isinstance(column, str) or not column for column in columns)
            or len(columns) != len(set(columns))):
        raise ValueError("A source path, SHA-256 and distinct explicit CSV columns are required")
    return (root / descriptor["path"]).resolve()


def _read_optical_constants(descriptor, root):
    columns = [descriptor[key] for key in ("wavenumber_column", "n_column", "k_column")]
    path = _descriptor_path(descriptor, root, columns)
    source = path.read_bytes()
    if sha256(source).hexdigest() != descriptor["sha256"]:
        raise ValueError(f"Source hash changed: {path}")
    reader = csv.DictReader(io.StringIO(source.decode("utf-8-sig"), newline=""))
    if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
        raise ValueError("Optical CSV needs unique column names")
    if not set(columns) <= set(reader.fieldnames):
        raise ValueError("Optical CSV lacks declared wavenumber, n or k columns")
    try:
        rows = np.asarray([[float(row[key]) for key in columns] for row in reader])
    except (TypeError, ValueError) as error:
        raise ValueError("Optical CSV contains a missing or nonnumeric value") from error
    if len(rows) < 3:
        raise ValueError("Optical CSV requires at least three data points")
    return (*rows.T, path)


def _strength_scope(descriptor, condition):
    if descriptor["normalization"] != "unit_area_profiles_per_molecule":
        raise ValueError("Use an explicitly unit-area-normalized strength density per molecule")
    if descriptor["population_weight_mode"] != "absolute_recorded":
        raise ValueError("Strength density must use absolute recorded population weights")
    fraction = _number(descriptor["represented_population_fraction"], name="Represented population", positive=True)
    if fraction > 1:
        raise ValueError("Represented population fraction cannot exceed 1")
    concentrations = _fields(descriptor["concentration"], required=set(),
                             optional={"concentration_mol_L", "density_g_cm3", "molar_mass_g_mol"},
                             name="Concentration")
    concentrations = {key: _number(value, name=key, positive=True) for key, value in concentrations.items()}
    if concentrations.keys() == {"concentration_mol_L"}:
        concentration = concentrations["concentration_mol_L"]
    elif concentrations.keys() == {"density_g_cm3", "molar_mass_g_mol"}:
        if (sum(value > 0 for value in condition.composition.values()) != 1 or condition.phase == "solution"
                or (condition.solvent is not None and condition.solvent.lower() != "neat")):
            raise ValueError("Density and molar mass conversion requires explicitly pure composition")
        concentration = concentration_from_density(**concentrations)
    else:
        raise ValueError("Declare either concentration or pure-component density and molar mass")
    recorded = condition.concentration_mol_L
    if recorded is not None and not math.isclose(concentration, recorded, rel_tol=1e-9):
        raise ValueError("Source concentration disagrees with condition concentration")
    return fraction


def _render(manifest, root, condition, instrument):
    geometry = condition.measurement.geometry
    if geometry == "atr":
        descriptor = _fields(manifest["spectrum"], required=_COMMON | {"n_column", "k_column"},
                             optional={"source"}, name="ATR spectrum")
        if descriptor["quantity"] != "optical_constants":
            raise ValueError("Physical ATR requires optical constants n and k")
        if condition.measurement.path_length_mm is not None:
            raise ValueError("ATR uses explicit optics rather than a transmission path length")
        options = _fields(manifest.get("atr"), required=_ATR_OPTIONS, name="ATR optics")
        for key in _ATR_OPTIONS - {"reflections", "optical_response_role"}:
            _number(options[key], name=key)
        wave, n, k, path = _read_optical_constants(descriptor, root)
        scalar_n = condition.measurement.sample_refractive_index
        if scalar_n is not None and not np.allclose(n, scalar_n, rtol=1e-9, atol=0):
            raise ValueError("Condition sample refractive index disagrees with the supplied dispersion")
        result = render_atr_from_optical_constants(wave, n, k, **options, instrument=instrument,
                                                   condition=condition.as_dict())
        return result, path, None

    if geometry not in {"transmission", "gas-cell"} or not condition.measurement.path_length_mm:
        raise ValueError("Physical transmission requires declared transmission or gas-cell geometry and positive path length")
    if "atr" in manifest:
        raise ValueError("ATR optics require ATR measurement geometry")
    base = _COMMON | {"value_column"}
    descriptor = manifest["spectrum"]
    if not isinstance(descriptor, dict):
        raise ValueError("Spectrum descriptor required")
    quantity = descriptor.get("quantity")
    fraction = None
    if quantity == _STRENGTH_DENSITY:
        _fields(descriptor, required=base | {"normalization", "concentration", "population_weight_mode",
                                            "represented_population_fraction"}, optional={"source"},
                name="Strength density spectrum")
        fraction = _strength_scope(descriptor, condition)
    elif quantity == OBSERVABLE:
        _fields(descriptor, required=base, optional={"source"}, name="Absorption coefficient spectrum")
    else:
        raise ValueError("Physical transmission requires a Napierian coefficient or absolute per-molecule strength density")
    columns = [descriptor["wavenumber_column"], descriptor["value_column"]]
    path = _descriptor_path(descriptor, root, columns)
    try:
        wave, alpha, _ = _read(descriptor, root)
    except (KeyError, TypeError) as error:
        raise ValueError("Invalid or missing declared spectrum columns") from error
    result = render_transmission(wave, alpha, path_length_cm=condition.measurement.path_length_mm / 10,
                                 instrument=instrument, condition=condition.as_dict())
    return result, path, fraction


def _csv(header, rows):
    output = io.StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return output.getvalue().encode("utf-8")


def _write_artifacts(directory, artifacts):
    directory.mkdir(parents=True, exist_ok=True)
    for name, data in artifacts.items():
        target = directory / name
        if target.exists() and (not target.is_file() or target.read_bytes() != data):
            raise ValueError(f"Refusing to replace existing output: {target}")
    for name, data in artifacts.items():
        target = directory / name
        try:
            with target.open("xb") as handle:
                handle.write(data)
        except FileExistsError:
            if target.read_bytes() != data:
                raise ValueError(f"Refusing to replace existing output: {target}") from None


def write_ir_render(manifest_path: Path, output_dir: Path) -> dict:
    """Write absolute optical output and a guard-band-safe optional ir-check trace."""
    manifest_path = Path(manifest_path).resolve()
    output_dir = Path(output_dir)
    raw = manifest_path.read_bytes()
    manifest = _fields(json.loads(raw), required={"schema_version", "spectrum", "condition"},
                       optional={"instrument", "atr"}, name="Physical IR manifest")
    if type(manifest["schema_version"]) is not int or manifest["schema_version"] != 1:
        raise ValueError("Physical IR rendering requires manifest schema_version 1")
    try:
        details = dict(manifest["condition"])
        measurement = MeasurementCondition(**details.pop("measurement"))
        condition = ExperimentalCondition(measurement=measurement, **details)
    except (KeyError, TypeError, AttributeError) as error:
        raise ValueError("Declare a sample condition and a measurement geometry") from error
    instrument = _instrument(manifest.get("instrument", {}), condition)
    result, source_path, fraction = _render(manifest, manifest_path.parent, condition, instrument)
    manifest_hash = sha256(raw).hexdigest()
    source_hash = manifest["spectrum"]["sha256"]
    if sha256_file(manifest_path) != manifest_hash or sha256_file(source_path) != source_hash:
        raise ValueError("A source changed during physical rendering")

    wave, absorbance, trusted = result.wavenumber_cm_1, result.measured_absorbance, result.trusted_window
    physical_header = ["wavenumber_cm-1", "intrinsic_ratio", "measured_ratio", "absorbance", "trusted_window"]
    artifacts = {"spectrum.csv": _csv(physical_header, (
        (x, intrinsic, measured, a if math.isfinite(a) else None, bool(valid))
        for x, intrinsic, measured, a, valid in zip(wave, result.intrinsic_ratio, result.measured_ratio, absorbance, trusted)
    ))}
    comparison = None
    reason = None
    if fraction is not None and fraction != 1:
        reason = "incomplete_recorded_population"
    elif trusted.sum() < 3:
        reason = "insufficient_trusted_points"
    elif not np.isfinite(absorbance[trusted]).all():
        reason = "saturated_trusted_trace"
    else:
        data = _csv(["wavenumber_cm-1", "absorbance"], zip(wave[trusted], absorbance[trusted]))
        artifacts["comparison.csv"] = data
        comparison = {
            "spectrum": {"path": "comparison.csv", "sha256": sha256(data).hexdigest(),
                         "wavenumber_column": "wavenumber_cm-1", "value_column": "absorbance",
                         "quantity": "absorbance", "intensity_basis": "absolute"},
            "condition": condition.as_dict(),
        }
    report = {
        "schema_version": 1, "kind": "storca_physical_ir_render",
        "status": "rendered_physical_trace",
        "manifest_sha256": manifest_hash,
        "source_spectrum": {**manifest["spectrum"], "resolved_path": str(source_path)},
        "measurement": result.provenance,
        "represented_population_fraction": fraction,
        "comparison_trace": comparison,
        "comparison_unavailable_reason": reason,
        "outputs": {"trace": "spectrum.csv", "report": "render.json",
                    **({"comparison": "comparison.csv"} if comparison else {})},
        "fitting_performed": False,
        "predictor_qualified": False,
    }
    artifacts["render.json"] = (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    _write_artifacts(output_dir, artifacts)
    return report
