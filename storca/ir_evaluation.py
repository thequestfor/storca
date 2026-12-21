"""Source-bound physical IR comparison; no spectral fitting or native jobs.

Run: python -m storca.ir_evaluation manifest.json --output report.json
Descriptors explicitly name CSV columns and units. A condition-matched trace
comparison is not admission of a predictor, population model or chemical domain.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from .ir_contracts import intrinsic_condition_compatibility, sha256_file
from .ir_quantities import optical_k_to_absorption_coefficient, strength_density_to_absorption_coefficient

_integrate = getattr(np, "trapezoid", None) or np.trapz
OBSERVABLE = "napierian_absorption_coefficient_cm-1"


def _read(descriptor, root):
    path = (root / descriptor["path"]).resolve()
    if sha256_file(path) != descriptor["sha256"]:
        raise ValueError(f"Source hash changed: {path}")
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    x = np.asarray([float(row[descriptor["wavenumber_column"]]) for row in rows])
    y = np.asarray([float(row[descriptor["value_column"]]) for row in rows])
    if (len(x) < 3 or not np.isfinite(x).all() or not np.isfinite(y).all()
            or np.any(x <= 0) or np.any(np.diff(x) <= 0) or np.any(y < 0)):
        raise ValueError("Expected ascending positive wavenumbers and finite nonnegative values")
    quantity = descriptor["quantity"]
    if quantity == "napierian_strength_density":
        if descriptor.get("normalization") != "unit_area_profiles_per_molecule":
            raise ValueError("Physical strength conversion requires explicit per-molecule normalization")
        y = strength_density_to_absorption_coefficient(y, **descriptor["concentration"])
    elif quantity == "absorption_index_k":
        y = optical_k_to_absorption_coefficient(x, y)
    elif quantity != OBSERVABLE:
        raise ValueError("Unsupported quantity; relative display values cannot be compared as physical absorption")
    return x, y, {"path": str(path), "sha256": descriptor["sha256"], "input_quantity": quantity}


def _moments(x, y):
    area = float(_integrate(y, x))
    center = float(_integrate(x*y, x)/area) if area > 0 else None
    variance = float(_integrate((x-center)**2*y, x)/area) if center is not None else None
    return {"integrated_coefficient_cm-2": area, "centroid_cm-1": center,
            "moment_equivalent_fwhm_cm-1": float(np.sqrt(max(0, variance))*2.354820045) if variance is not None else None}


def compare_line_measure(frequencies, intensities_km_mol, reference_x, reference_alpha, regions):
    """Diagnostic moments of unbroadened lines versus a measured coefficient.

    No linewidth or concentration is inferred. Different absolute units are
    retained, so neither an absolute-strength error nor trace RMSE is defined.
    """
    f, w, x, y = [np.asarray(a, dtype=float) for a in
                   (frequencies, intensities_km_mol, reference_x, reference_alpha)]
    if (any(a.ndim != 1 or not len(a) or not np.isfinite(a).all() for a in (f,w,x,y))
            or f.shape != w.shape or x.shape != y.shape or len(x) < 3
            or np.any(f <= 0) or np.any(w < 0) or np.any(x <= 0)
            or np.any(np.diff(x) <= 0) or np.any(y < 0)):
        raise ValueError("Invalid line measure or measured reference")
    result = {}
    for name, bounds in regions.items():
        low, high = map(float, bounds)
        if not np.isfinite([low,high]).all() or low >= high:
            raise ValueError("Invalid fixed spectral region")
        if low < x[0] or high > x[-1]:
            result[name] = {"status": "insufficient_reference_coverage"}
            continue
        # Include exact bounds without extrapolating the measured trace.
        xx = np.r_[low, x[(x > low) & (x < high)], high]
        yy = np.interp(xx, x, y)
        reference = _moments(xx, yy)
        mask = (f >= low) & (f <= high)
        ff, ww = f[mask], w[mask]
        area = float(ww.sum())
        center = float(ff @ ww / area) if area else None
        width = float(2.354820045*np.sqrt(((ff-center)**2) @ ww/area)) if area else None
        result[name] = {"status": "diagnostic_only", "range_cm-1": [low,high],
            "predicted": {"line_count": int(mask.sum()), "integrated_intensity_km_mol": area,
                          "centroid_cm-1": center, "moment_equivalent_fwhm_cm-1": width},
            "reference": reference,
            "centroid_difference_cm-1": center-reference["centroid_cm-1"]
                if center is not None and reference["centroid_cm-1"] is not None else None,
            "absolute_strength_error": None, "trace_rmse": None}
    return result


def evaluate_manifest(manifest_path: Path, *, prediction_report: Path | None = None) -> dict:
    manifest_path = Path(manifest_path).resolve()
    manifest_bytes = manifest_path.read_bytes()
    manifest = json.loads(manifest_bytes)
    if manifest.get("schema_version") != 1:
        raise ValueError("Unsupported physical IR evaluation schema")
    root = manifest_path.parent
    reference = manifest["reference"]
    prediction_root = root
    prediction_hash = None
    if prediction_report is None:
        prediction = manifest["prediction"]
    else:
        if manifest.get("prediction") is not None:
            raise ValueError("Choose either the manifest's prediction or --prediction")
        prediction_report = Path(prediction_report).resolve()
        source = prediction_report.read_bytes()
        product = json.loads(source)
        prediction = product.get("physical", {}).get("intrinsic_trace")
        if not prediction:
            raise ValueError("The spectrum report contains no absolute absorption coefficient")
        prediction_hash = hashlib.sha256(source).hexdigest()
        prediction_root = prediction_report.parent
    px, py, ps = _read(prediction["spectrum"], prediction_root)
    rx, ry, rs = _read(reference["spectrum"], root)
    # Contracts describe the converted coefficient, not a fabricated path or
    # the pre-conversion k/strength-density quantity.
    for item in (prediction, reference):
        if item["condition"].get("observable") != OBSERVABLE:
            raise ValueError("Evaluation contracts must identify the converted Napierian coefficient")
    compatibility = intrinsic_condition_compatibility(prediction["condition"], reference["condition"])
    coverage = prediction.get("represented_population_fraction")
    if coverage is not None and (isinstance(coverage, bool) or not np.isfinite(coverage) or not 0 <= coverage <= 1):
        raise ValueError("Invalid represented population fraction")
    regions = manifest.get("regions_cm-1", {"full": [400,4000], "fingerprint": [400,1800],
                                           "ch_stretch": [2800,3100], "oh_envelope": [2800,3900]})
    results = {}
    for name, bounds in regions.items():
        low, high = map(float, bounds)
        if not np.isfinite([low,high]).all() or low >= high:
            raise ValueError("Invalid fixed spectral region")
        mask = (rx >= max(low,px[0])) & (rx <= min(high,px[-1]))
        x, target = rx[mask], ry[mask]
        if len(x) < 3:
            results[name] = {"status": "insufficient_common_coverage"}
            continue
        predicted = np.interp(x, px, py)  # Inside overlap only; never extrapolate.
        p, r = _moments(x,predicted), _moments(x,target)
        difference = predicted-target
        results[name] = {"status": "scored", "requested_range_cm-1": [low,high],
            "actual_range_cm-1": [float(x[0]),float(x[-1])], "points": len(x),
            "complete_requested_coverage": bool(px[0] <= low and px[-1] >= high and rx[0] <= low and rx[-1] >= high),
            "predicted": p, "reference": r,
            "rmse_cm-1": float(np.sqrt(_integrate(difference**2,x)/(x[-1]-x[0]))),
            "integrated_strength_relative_error": (p["integrated_coefficient_cm-2"]-r["integrated_coefficient_cm-2"])/r["integrated_coefficient_cm-2"] if r["integrated_coefficient_cm-2"] else None,
            "centroid_error_cm-1": p["centroid_cm-1"]-r["centroid_cm-1"] if p["centroid_cm-1"] is not None and r["centroid_cm-1"] is not None else None}
    identical_source = ps["sha256"] == rs["sha256"]
    for source in (ps, rs):
        if sha256_file(Path(source["path"])) != source["sha256"]:
            raise ValueError("Source changed during physical comparison")
    if prediction_report is not None and sha256_file(prediction_report) != prediction_hash:
        raise ValueError("Prediction report changed during evaluation")
    manifest_hash = hashlib.sha256(manifest_bytes).hexdigest()
    if sha256_file(manifest_path) != manifest_hash:
        raise ValueError("Evaluation manifest changed during comparison")
    eligible = compatibility["quantitative_comparison_allowed"] and coverage == 1 and not identical_source
    return {"schema_version": 1, "kind": "physical_ir_trace_comparison",
            "status": "condition_matched_trace_comparison" if eligible else "diagnostic_only",
            "conditions": compatibility, "represented_population_fraction": coverage,
            "identical_prediction_reference_source": identical_source,
            "source_files": {"prediction": ps, "reference": rs},
            "evaluation_manifest_sha256": manifest_hash, "prediction_report_sha256": prediction_hash,
            "regions": results,
            "fitting_performed": False, "peak_normalization_performed": False,
            "experimental_predictor_validated": False,
            "limitations": ["Trace metrics do not independently validate predictor provenance, population completeness, uncertainty, or molecular transfer.",
                            "Region widths are moment-equivalent, not peak-by-peak fitted FWHM."]}


def write_evaluation(manifest_path: Path, output: Path, *, prediction_report: Path | None = None) -> dict:
    """Evaluate and preserve a report without overwriting conflicting evidence."""
    report = evaluate_manifest(manifest_path, prediction_report=prediction_report)
    content = json.dumps(report, indent=2, allow_nan=False)+"\n"
    output = Path(output)
    if output.exists() and output.read_text() != content:
        raise RuntimeError("Refusing to overwrite a different retained evaluation")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(content)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    report = write_evaluation(args.manifest, args.output)
    print(report["status"])


if __name__ == "__main__":
    main()
