"""Signed changes between two supplied, condition-specific IR traces."""

from __future__ import annotations

from hashlib import sha256
import io
import json
from pathlib import Path

import numpy as np

from .ir_contracts import condition_compatibility, intrinsic_condition_compatibility
from .ir_render import _csv, _write_artifacts
from .ir_report import ALPHA, _envelope, _regions, _trace


def _load(path, side, low, high):
    path = Path(path).resolve()
    raw = path.read_bytes()
    doc = json.loads(raw)
    if not isinstance(doc, dict):
        raise ValueError(f"{side} needs a trace descriptor or prediction report")
    if "comparison_trace" in doc:
        entry = doc["comparison_trace"]
        # Gas runs without a path may have an absolute coefficient and a
        # relative display. Prefer the coefficient for a quantitative change.
        if doc.get("kind") == "storca_spectrum_products":
            physical = doc.get("physical", {})
            if not physical.get("measured_trace") and physical.get("intrinsic_trace"):
                entry = physical["intrinsic_trace"]
        if not entry:
            raise ValueError(f"{side} report has no comparison-ready trace")
        role = "modeled"
    else:
        entry = doc
        role = doc.get("role", "unspecified")
        if role not in {"measured", "modeled", "synthetic", "unspecified"}:
            raise ValueError(f"{side} has an invalid trace role")
    trace = _trace(entry, path.parent, side)
    masks = _regions(doc.get("masked_regions_cm-1", {}), "masked_regions_cm-1")
    overlapping = [name for name, (a, b) in masks.items() if a <= high and b >= low]
    band = _envelope(trace, low, high, overlapping)
    if band["status"] not in {"characterized", "no_positive_signal"}:
        raise ValueError(f"{side} cannot support subtraction in this window ({band['status']})")
    return trace, {
        "path": str(path), "sha256": sha256(raw).hexdigest(), "role": role,
        "condition": trace.condition, "spectrum": trace.source, "envelope": band,
        **{k: doc[k] for k in ("kind", "scope", "baseline", "assumed_fwhm_cm_1", "smiles") if k in doc},
    }


def _changes(before, after):
    def flat(condition):
        return {**{k: v for k, v in condition.items() if k != "measurement"},
                **{f"measurement.{k}": v for k, v in condition.get("measurement", {}).items()}}

    left, right = flat(before), flat(after)
    return sorted(key for key in left.keys() & right.keys() if left[key] != right[key]
                  and all(v not in (None, "unspecified", {}) for v in (left[key], right[key])))


def _plot(report, wave, first, last):
    from matplotlib.figure import Figure

    fig = Figure(figsize=(8, 5.8), layout="constrained")
    ax, bx = fig.subplots(2, sharex=True, height_ratios=[3, 2])
    fig.suptitle("Infrared spectra   /   Signed change", fontsize=15, fontweight="bold")
    for key, y, color, style in (("before", first, "#274571", "--"), ("after", last, "#b64817", "-")):
        meta = report[key]
        c = meta["condition"]
        sample = c.get("solvent") or c["phase"]
        label = f"{key.title()}  ·  {sample}  ·  {meta['role']}"
        ax.plot(wave, y, style, color=color, lw=1.8, label=label.replace("$", r"\$"))
    ax.legend(frameon=False, fontsize=9)
    ax.set_ylabel(report["signal_label"])
    diff = last - first
    bx.axhline(0, color="#748398", lw=.8)
    bx.plot(wave, diff, color="#27384b", lw=1.2)
    for sign, color in ((1, "#b64817"), (-1, "#274571")):
        bx.fill_between(wave, diff, 0, where=diff*sign >= 0, interpolate=True, color=color, alpha=.28)
    bx.set(xlabel="Wavenumber (cm⁻¹)", ylabel="After − before", xlim=(wave[-1], wave[0]))
    for panel in (ax, bx):
        panel.spines[["top", "right"]].set_visible(False)
        panel.grid(axis="y", alpha=.18)
    files = {}
    for ext in ("png", "pdf"):
        stream = io.BytesIO()
        fig.savefig(stream, format=ext, dpi=220, metadata={"CreationDate": None} if ext == "pdf" else {})
        files[f"change.{ext}"] = stream.getvalue()
    return files


def write_ir_change(before: Path, after: Path, output: Path, *, window: tuple[float, float]) -> dict:
    """Compare two sampled spectra without fitting, extrapolation or causal inference."""
    low, high = _regions({"change": list(window)}, "window")["change"]
    a, first = _load(before, "before", low, high)
    b, last = _load(after, "after", low, high)
    quantity = a.source["analysis_quantity"]
    if quantity != b.source["analysis_quantity"]:
        raise ValueError("Subtraction requires the same analysis quantity for both traces")
    # The union of the original knots preserves each piecewise-linear integral.
    wave = np.union1d(a.x, b.x)
    wave = np.r_[low, wave[(wave > low) & (wave < high)], high]
    y, z = (np.interp(wave, t.x, t.y) for t in (a, b))
    relative = quantity == "relative_intensity"
    absolute = all(t.source["intensity_basis"] == "absolute" for t in (a, b))
    limits = ["Common window, supplied baseline and linear interpolation. No frequency alignment or fit.",
              "Envelope motion can reflect changing band weights. A difference alone cannot identify its cause."]
    if relative:
        if min(y.max(), z.max()) <= 0:
            raise ValueError("Relative changes need a positive maximum in both windows")
        y, z = y / y.max(), z / z.max()
        limits.append("Relative spectra are divided by their individual window maxima for shape comparison.")
    if not absolute:
        limits.append("A physical integrated strength change requires both inputs on a declared absolute scale.")
    changed = _changes(a.condition, b.condition)
    compatibility = intrinsic_condition_compatibility if quantity == ALPHA else condition_compatibility
    unknown = compatibility(a.condition, b.condition)["unknown_or_unspecified"]
    if unknown:
        limits.append("Missing condition information may hide other differences.")
    if len(changed) > 1:
        limits.append("Several conditions differ. Their individual contributions are confounded.")
    if first["role"] != last["role"]:
        limits.append("Different evidence types are mixed. Treat the subtraction as a diagnostic residual.")
    if "modeled" in {first["role"], last["role"]}:
        limits.append("Modeled traces inherit the source approximations. A solvent or phase label supplies no physics.")

    left, right = first["envelope"], last["envelope"]
    changes = {}
    if absolute:
        area = "integrated_signal_times_cm-1"
        changes[area] = right.get(area, 0.) - left.get(area, 0.)
    if "centroid_cm-1" in left and "centroid_cm-1" in right:
        changes["centroid_cm-1"] = right["centroid_cm-1"] - left["centroid_cm-1"]
    if all(len(row.get("prominent_bands", [])) == 1 and row["width_status"] == "resolved"
           and row["largest_sample_gap_cm-1"] <= row["fwhm_cm-1"]/4 for row in (left, right)):
        for key in ("peak_cm-1", "fwhm_cm-1", "asymmetry"):
            changes[key] = right[key] - left[key]
    else:
        limits.append("Single-band changes withheld for overlap, incomplete half-height crossings or sparse sampling.")

    status = "shape_only" if relative else "difference_computed"
    report = {
        "schema_version": 1, "kind": "storca_ir_change",
        "status": "no_signal_difference" if np.array_equal(y, z) else status,
        "before": first, "after": last, "window_cm-1": [low, high],
        "changed_conditions": changed, "unknown_conditions": unknown,
        "quantity": quantity, "absolute_scale_declared": absolute,
        "signal_label": {ALPHA: "Absorption coefficient (cm⁻¹)", "absorbance": "Absorbance",
                         "relative_intensity": "Window-normalized intensity"}[quantity],
        "after_minus_before": changes, "limitations": limits, "cause_established": False,
    }
    files = _plot(report, wave, y, z)
    files["change.csv"] = _csv(["wavenumber_cm-1", "before", "after", "after_minus_before"],
                                zip(wave, y, z, z-y))
    report["outputs_sha256"] = {name: sha256(data).hexdigest() for name, data in files.items()}
    files["change.json"] = (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    _write_artifacts(Path(output), files)
    return report
