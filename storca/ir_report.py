"""Source-bound IR band and envelope comparisons without spectrum fitting."""

from __future__ import annotations

import csv
from dataclasses import dataclass, replace
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np

from .analysis import match_ir_peaks
from .ir_contracts import (ExperimentalCondition, IntrinsicIRCondition, MeasurementCondition,
                           condition_compatibility, intrinsic_condition_compatibility, sha256_file)
from .ir_quantities import optical_k_to_absorption_coefficient


ALPHA = "napierian_absorption_coefficient_cm-1"
QUANTITIES = {"absorbance", "transmittance_fraction", "transmittance_percent",
              "relative_intensity", ALPHA, "absorption_index_k"}


@dataclass(frozen=True)
class Trace:
    path: Path
    source: dict
    condition: dict
    x: np.ndarray
    y: np.ndarray


def _positive(value, name):
    if (isinstance(value, bool) or not isinstance(value, (float, int))
            or not math.isfinite(value) or value <= 0):
        raise ValueError(f"{name} must be finite and positive")
    return float(value)


def _regions(mapping, name):
    if not isinstance(mapping, dict):
        raise ValueError(f"{name} must map labels to two ascending wavenumbers")
    result = {}
    for label, pair in sorted(mapping.items()):
        if not label.strip() or not isinstance(pair, list) or len(pair) != 2:
            raise ValueError(f"Each {name} window needs a label and two wavenumbers")
        low, high = (_positive(value, f"{name}.{label}") for value in pair)
        if high <= low:
            raise ValueError(f"{name}.{label} must have a positive width")
        result[label] = [low, high]
    return result


def _trace(entry, root, label):
    try:
        descriptor = entry["spectrum"]
        path = (root / descriptor["path"]).resolve()
        x_column, y_column = descriptor["wavenumber_column"], descriptor["value_column"]
        expected_hash, quantity = descriptor["sha256"], descriptor["quantity"]
        basis = descriptor.get("intensity_basis", "as_reported")
        condition = dict(entry["condition"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(f"{label} requires an explicit spectrum descriptor and condition") from error
    if not x_column or not y_column or x_column == y_column or quantity not in QUANTITIES:
        raise ValueError(f"{label} requires distinct column names and an explicit supported quantity")
    if basis not in {"absolute", "as_reported"} or quantity == "relative_intensity" and basis == "absolute":
        raise ValueError(f"{label} has an incompatible intensity_basis")
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected_hash:
        raise ValueError(f"{label} spectrum source hash changed: {path}")
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""))
    fields = reader.fieldnames or []
    if not {x_column, y_column} <= set(fields) or len(fields) != len(set(fields)):
        raise ValueError(f"{label} CSV lacks unique declared columns")
    try:
        rows = np.asarray([(float(row[x_column]), float(row[y_column])) for row in reader], dtype=float)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{label} CSV contains a nonnumeric or empty sample") from error
    if len(rows) < 3 or not np.isfinite(rows).all():
        raise ValueError(f"{label} spectrum requires at least three finite samples")
    x, y = rows.T
    if np.all(np.diff(x) < 0):
        x, y = x[::-1], y[::-1]
    if np.any(x <= 0) or np.any(np.diff(x) <= 0):
        raise ValueError(f"{label} wavenumbers must be positive and strictly ordered")
    canonical, conversion = quantity, "identity"
    if quantity in {"transmittance_fraction", "transmittance_percent"}:
        scale = 100.0 if quantity == "transmittance_percent" else 1.0
        # Zero transmission has no finite absorbance. Preserve it as unavailable
        # so its region and any interpolation requiring it are unassessable.
        with np.errstate(divide="ignore", invalid="ignore"):
            y = np.where(y > 0, -np.log10(y / scale), np.nan)
        canonical, conversion = "absorbance", f"A=-log10(T/{scale:g})"
    if quantity in {ALPHA, "absorption_index_k"}:
        if condition.get("observable") != quantity:
            raise ValueError(f"{label} intrinsic condition observable must match the CSV quantity")
        try:
            condition = IntrinsicIRCondition(**condition).as_dict()
        except TypeError as error:
            raise ValueError(f"{label} has an invalid intrinsic IR condition") from error
        if quantity == "absorption_index_k":
            y = optical_k_to_absorption_coefficient(x, y)
            canonical, conversion = ALPHA, "alpha=4*pi*wavenumber*k"
        condition["observable"] = canonical
    else:
        try:
            measurement = MeasurementCondition(**condition.pop("measurement", {"geometry": "unspecified"}))
            condition = ExperimentalCondition(measurement=measurement, **condition).as_dict()
        except (AttributeError, TypeError) as error:
            raise ValueError(f"{label} has an invalid measured-trace condition") from error
    return Trace(path, {**descriptor, "input_quantity": quantity, "analysis_quantity": canonical,
                        "conversion": conversion, "intensity_basis": basis}, condition, x, y)


def _half_width(x, y, peak):
    half = y[peak] / 2
    above = y >= half
    if above[0] or above[-1]:
        return {"width_status": "missing_half_height_edge"}
    crossings = np.flatnonzero(above[1:] != above[:-1])
    if len(crossings) != 2:
        return {"width_status": "multiple_half_height_intervals"}
    left, right = (float(x[i] + (half - y[i]) * (x[i+1] - x[i]) / (y[i+1] - y[i]))
                   for i in crossings)
    width = right - left
    if width <= 0:
        return {"width_status": "unresolved_half_height_width"}
    return {"width_status": "resolved", "fwhm_cm-1": width, "half_height_crossings_cm-1": [left, right],
            "asymmetry": float((right + left - 2*x[peak]) / width)}


def _envelope(trace, low, high, masks):
    if masks:
        return {"status": "masked", "intersecting_masks": masks}
    x, y = trace.x, trace.y
    if low < x[0] or high > x[-1]:
        return {"status": "incomplete_coverage", "available_range_cm-1": [float(x[0]), float(x[-1])]}
    first, last = np.searchsorted(x, [low, high])
    first = first if x[first] == low else first-1
    source_x, source_y = x[first:last+1], y[first:last+1]
    if not np.isfinite(source_y).all() or np.any(source_y < 0):
        return {"status": "invalid_absorption_in_window"}
    interior = source_x[(source_x > low) & (source_x < high)]
    if len(interior) < 3:
        return {"status": "insufficient_samples"}
    x = np.concatenate(([low], interior, [high]))
    y = np.interp(x, source_x, source_y)
    peak = int(np.argmax(y))
    if y[peak] <= 0:
        return {"status": "no_positive_signal"}
    # Piecewise-linear integration, including the exact first moment of each segment.
    dx = np.diff(x)
    area = float(np.sum(dx*(y[:-1]+y[1:])/2))
    centroid = float(np.sum(dx*((2*x[:-1]+x[1:])*y[:-1] + (x[:-1]+2*x[1:])*y[1:])/6) / area)
    peaks = np.flatnonzero((y[1:-1] >= y[:-2]) & (y[1:-1] > y[2:]) & (y[1:-1] >= 0.05*y[peak]))+1
    prominent = [{"wavenumber_cm-1": float(x[i]), "relative_intensity": float(y[i]/y[peak])} for i in peaks]
    return {"status": "characterized", "peak_cm-1": float(x[peak]), "peak_height": float(y[peak]),
            "centroid_cm-1": centroid, "integrated_signal_times_cm-1": area,
            "largest_sample_gap_cm-1": float(np.max(np.diff(source_x))), "prominent_bands": prominent,
            **_half_width(x, y, peak)}


def _compare(observed, predicted, allowed, reason, tolerance, resolution, absolute_area):
    if not allowed:
        return {"status": "unassessable", "reason": reason}
    if any(row["status"] != "characterized" for row in (observed, predicted)):
        return {"status": "unassessable", "reason": "incomplete_or_invalid_envelope"}
    fields = ["peak_cm-1", "centroid_cm-1", "fwhm_cm-1", "asymmetry"]
    if absolute_area:
        fields.append("integrated_signal_times_cm-1")
    differences = {key: predicted[key] - observed[key] for key in fields if key in observed and key in predicted}
    report = {"predicted_minus_observed": differences, "absolute_area_comparison": absolute_area}
    if tolerance is None:
        return {**report, "status": "unassessable", "reason": "no_position_tolerance_declared"}
    left, right = (row["prominent_bands"] for row in (observed, predicted))
    if max(len(left), len(right)) > 128:
        return {**report, "status": "unassessable", "reason": "too_many_prominent_bands"}
    report["band_matches"] = match_ir_peaks(left, right, window_cm_1=tolerance)
    if len(left) != 1 or len(right) != 1 or any(row["width_status"] != "resolved" for row in (observed, predicted)):
        return {**report, "status": "unassessable", "reason": "envelope_not_isolated_or_width_unresolved"}
    gap = max(row["largest_sample_gap_cm-1"] for row in (observed, predicted))
    width = min(row["fwhm_cm-1"] for row in (observed, predicted))
    if gap > min(tolerance/2, width/4) or max(resolution, gap) >= tolerance:
        return {**report, "status": "unassessable", "reason": "insufficient_resolution_for_position_tolerance"}
    peak, centroid = (differences[key] for key in ("peak_cm-1", "centroid_cm-1"))
    margin = max(resolution, gap)
    if max(abs(peak), abs(centroid)) <= tolerance - margin:
        return {**report, "status": "supports", "reason": "envelope_positions_agree_within_declared_tolerance"}
    if min(abs(peak), abs(centroid)) > tolerance + margin and peak*centroid > 0:
        return {**report, "status": "conflicts", "reason": "envelope_positions_differ_consistently_beyond_declared_tolerance"}
    return {**report, "status": "unassessable", "reason": "inconclusive_position_residuals"}


def _for_shape_comparison(trace: Trace) -> Trace:
    if trace.source["analysis_quantity"] not in {"absorbance", "relative_intensity"}:
        raise ValueError("Relative shape comparison requires absorbance, transmittance, or relative intensity")
    finite = trace.y[np.isfinite(trace.y)]
    peak = float(np.max(finite)) if finite.size else 0.0
    if peak <= 0:
        raise ValueError("Relative shape comparison requires a positive signal in both traces")
    source = {**trace.source, "analysis_quantity": "relative_intensity", "intensity_basis": "as_reported",
              "conversion": trace.source["conversion"] + "; divide by own positive trace maximum"}
    return replace(trace, source=source, y=trace.y / peak)


def evaluate_ir_report(
    manifest_path: Path, *, prediction_report: Path | None = None, relative_shape: bool = False,
) -> dict:
    """Read a versioned manifest and compare explicitly bounded IR envelopes."""
    manifest_path = Path(manifest_path)
    raw = manifest_path.read_bytes()
    manifest = json.loads(raw)
    if not isinstance(manifest, dict) or type(manifest.get("schema_version")) is not int or manifest["schema_version"] != 1:
        raise ValueError("Expected an IR comparison manifest with schema_version 1")
    regions = _regions(manifest.get("regions_cm-1"), "regions_cm-1")
    if not regions:
        raise ValueError("At least one named IR envelope region is required")
    masks = _regions(manifest.get("masked_regions_cm-1", {}), "masked_regions_cm-1")
    tolerance = manifest.get("prominent_band_tolerance_cm-1")
    if tolerance is not None:
        tolerance = _positive(tolerance, "prominent_band_tolerance_cm-1")
    observed = _trace(manifest.get("observed"), manifest_path.parent, "observed")
    prediction_hash = None
    if prediction_report is None:
        predicted = _trace(manifest.get("predicted"), manifest_path.parent, "predicted")
    else:
        if manifest.get("predicted") is not None:
            raise ValueError("Choose either the manifest's predicted trace or --prediction")
        prediction_report = Path(prediction_report)
        product_bytes = prediction_report.read_bytes()
        product = json.loads(product_bytes)
        if not isinstance(product, dict) or not product.get("comparison_trace"):
            reason = (product.get("comparison_unavailable_reason") if isinstance(product, dict) else None)
            raise ValueError(f"The prediction report has no comparison-ready trace: {reason or 'see its scope and physical status'}")
        predicted = _trace(product["comparison_trace"], prediction_report.parent, "predicted")
        prediction_hash = hashlib.sha256(product_bytes).hexdigest()
    if relative_shape:
        observed, predicted = _for_shape_comparison(observed), _for_shape_comparison(predicted)
    same_quantity = observed.source["analysis_quantity"] == predicted.source["analysis_quantity"]
    both_intrinsic = all(t.source["analysis_quantity"] == ALPHA for t in (observed, predicted))
    compare_conditions = intrinsic_condition_compatibility if both_intrinsic else condition_compatibility
    if same_quantity:
        conditions = compare_conditions(predicted.condition, observed.condition)
    else:
        conditions = {"status": "unassessable", "quantitative_comparison_allowed": False}
    independent = observed.source["sha256"] != predicted.source["sha256"]
    allowed = conditions["quantitative_comparison_allowed"] and independent
    blocked = ("incompatible_analysis_quantities" if not same_quantity else
               "identical_source_bytes" if not independent else conditions["status"])
    resolution = max((t.condition.get("measurement", t.condition).get("resolution_cm_1") or 0)
                     for t in (observed, predicted))
    absolute_area = all(t.source["intensity_basis"] == "absolute" for t in (observed, predicted))
    envelopes = []
    for label, (low, high) in regions.items():
        intersections = [name for name, (a, b) in masks.items() if a <= high and b >= low]
        o, p = (_envelope(t, low, high, intersections) for t in (observed, predicted))
        comparison = _compare(o, p, allowed, blocked, tolerance, resolution, absolute_area)
        envelopes.append({"label": label, "range_cm-1": [low, high], "observed": o, "predicted": p,
                          "comparison": comparison})
    # Put contradictions first for triage, retaining deterministic named order for ties.
    priority = {"conflicts": 0, "supports": 1, "unassessable": 2}
    envelopes.sort(key=lambda e: (priority[e["comparison"]["status"]], e["label"]))
    manifest_hash = hashlib.sha256(raw).hexdigest()
    if sha256_file(manifest_path) != manifest_hash or any(
            sha256_file(t.path) != t.source["sha256"] for t in (observed, predicted)):
        raise ValueError("A source changed during the IR comparison")
    if prediction_report is not None and sha256_file(prediction_report) != prediction_hash:
        raise ValueError("The prediction report changed during the IR comparison")
    return {"schema_version": 1, "kind": "storca_ir_envelope_report", "manifest_sha256": manifest_hash,
            "prediction_report_sha256": prediction_hash, "relative_shape_normalization": relative_shape,
            "observed": {"spectrum": observed.source, "condition": observed.condition},
            "predicted": {"spectrum": predicted.source, "condition": predicted.condition},
            "conditions": conditions, "identical_source_bytes": not independent,
            "masked_regions_cm-1": masks, "prominent_band_tolerance_cm-1": tolerance,
            "envelopes": envelopes, "fitting_performed": False, "identity_established": False,
            "limits": ["Metrics use the supplied zero baseline and bounds. Optional shape normalization divides each trace by its own maximum.",
                       "Asymmetry is (right half-width minus left half-width) divided by FWHM.",
                       "Supports or conflicts describes a local positional comparison at a declared tolerance.",
                       "Comparison does not validate the producing model, establish identity, or attribute a discrepancy."]}


def write_ir_report(
    manifest_path: Path, output: Path, *, prediction_report: Path | None = None, relative_shape: bool = False,
) -> dict:
    """Write immutable deterministic JSON. Reusing identical output is harmless."""
    report = evaluate_ir_report(
        manifest_path, prediction_report=prediction_report, relative_shape=relative_shape,
    )
    content = json.dumps(report, allow_nan=False, indent=2, sort_keys=True) + "\n"
    output = Path(output)
    try:
        with output.open("x", encoding="utf-8") as handle:
            handle.write(content)
    except FileExistsError:
        if output.read_text(encoding="utf-8") != content:
            raise ValueError(f"Refusing to replace a different report: {output}") from None
    return report
