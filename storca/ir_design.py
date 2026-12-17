"""Design one gas-cell measurement for a specified impurity and fraction."""

from __future__ import annotations

from hashlib import sha256
from heapq import heappop, heappush
import json
import math
from pathlib import Path
from statistics import NormalDist

import numpy as np

from .ir_contracts import sha256_file
from .ir_design_statistics import detectability, gaussian_power
from .ir_evaluation import OBSERVABLE, _read
from .ir_measurement import InstrumentConfig, _blur, _kernel, render_transmission


MIXTURE_MODEL = "additive_trace_gas_absorption"
_NOISE_ROLES = {"measured_blank_summary", "planning_assumption"}


def _number(value, name, *, low=0, high=math.inf, include_low=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{name} must be finite")
    if value > high or value < low or (value == low and not include_low):
        raise ValueError(f"{name} is outside its supported range")
    return float(value)


def _identity(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Declare {name}")
    return value.strip()


def _ideal_total(condition):
    return 100 * condition["pressure_bar"] / (8.31446261815324 * condition["temperature_K"])


def _standard(record, root, condition, label):
    name = _identity(record["name"], f"{label} name")
    certificate = record["condition"]
    if certificate.get("phase") != "gas":
        raise ValueError(f"{label} coefficient must describe a gas")
    for key in ("temperature_K", "pressure_bar"):
        actual = _number(certificate[key], f"{label} {key}")
        if not math.isclose(actual, condition[key], rel_tol=1e-6):
            raise ValueError(f"{label} {key} must match the declared gas design")
    if certificate.get("carrier") != condition["carrier"]:
        raise ValueError(f"{label} broadening carrier must match the declared gas design")
    analyte = _number(certificate["analyte_concentration_mol_L"], f"{label} calibration concentration")
    if analyte > _ideal_total(certificate) * (1 + 1e-6):
        raise ValueError(f"{label} calibration exceeds the ideal total gas concentration")
    descriptor = record["spectrum"]
    if descriptor.get("quantity") != OBSERVABLE:
        raise ValueError("Design requires absolute Napierian absorption coefficients")
    if descriptor.get("processing") != "intrinsic_or_deconvolved":
        raise ValueError("Design needs intrinsic or deconvolved coefficients before instrument rendering")
    wave, alpha, source = _read(descriptor, root)
    return wave, alpha * (condition["target_total_concentration_mol_L"] / analyte), {
        **source, "name": name, "condition": certificate,
        "provenance": _identity(record.get("provenance"), f"{label} coefficient provenance"),
        "processing": descriptor["processing"],
    }


def _max_host_score(depth, weights):
    """Bound sup over loading s >= 0 of sum(w_i exp(-s depth_i)).

    Positive terms are convex, hence below their chord. Negative terms
    exceed their chord by at most h² max|f''|/8 on a finite interval of
    length h, and by at most their total rise on any interval. Always use
    an upper bound, even if refinement runs out before the requested gap.
    """
    negative = weights < 0
    tau, mass = depth[negative], -weights[negative]
    queue = []

    def add(left, right, lower_score, upper_score):
        with np.errstate(over="ignore", under="ignore"):
            if math.isinf(right):
                error = mass @ (np.exp(-left * tau) * (tau > 0))
            else:
                error = mass @ (np.exp(-left * tau) * np.minimum(1, ((right-left) * tau)**2 / 8))
        bound = max(lower_score, upper_score) + error
        heappush(queue, (-bound, left, right, lower_score, upper_score))

    empty, nominal, limit = weights.sum(), weights @ np.exp(-depth), weights @ (depth == 0)
    add(0.0, 1.0, empty, nominal)
    add(1.0, math.inf, nominal, limit)
    best = max(empty, nominal, limit)
    for _ in range(128):
        if -queue[0][0] - best <= 1e-4:  # in score SD, power gap below 4e-5
            break
        _, left, right, a, b = heappop(queue)
        middle = left * 2 if math.isinf(right) else (left + right) / 2
        with np.errstate(over="ignore", under="ignore"):
            score = weights @ np.exp(-middle * depth)
        best = max(best, score)
        add(left, middle, a, score)
        add(middle, right, score, b)
    return float(-queue[0][0]), float(-queue[0][0] - best)


def _score_fraction(wave, use, null, alternative, tangent, depth, kernel, sigma, length, alpha):
    """Choose a local direction, then control its size for nonlinear host loading."""
    local = detectability(
        wave[use], null[use], alternative[use], tangent[use],
        noise_sd=sigma, correlation_length_cm_1=length, false_positive_rate=alpha,
        return_weights=True,
    )
    weights = local.pop("weights")
    local.pop("power")  # Only the recalibrated power is meaningful for the gas cell.
    if not local["projected_separation"]:
        return {**local, "status": "no_resolved_contrast", "power": 0.0,
                "guarded_separation": 0.0}, None

    # Adjoint through the symmetric Gaussian and flat reference. The guard
    # bands exclude detector rows that depend on constant endpoint padding.
    sampled = np.zeros_like(depth)
    sampled[use] = weights
    intrinsic_weights = np.convolve(sampled, kernel, mode="same") / kernel.sum()
    maximum, gap = _max_host_score(depth, intrinsic_weights)
    # Resolve no contrast whose size depends on floating-point cancellation
    # in convolution or accumulation of signed score weights.
    guard = 16 * np.finfo(float).eps * (len(depth) + len(kernel)) * np.abs(weights).sum()
    ceiling = maximum + guard
    margin = float(weights @ alternative[use] - ceiling)
    if not math.isfinite(margin):
        raise ValueError("Cannot resolve detector score at the specified noise level")
    return {
        **local,
        "status": "scored" if margin > 0 else "no_guaranteed_separation",
        "guarded_separation": margin,
        "host_maximum_search_gap_sd": gap,
        "roundoff_guard_sd": float(guard),
        "rejection_threshold_sd": float(ceiling - NormalDist().inv_cdf(alpha)),
        "power": gaussian_power(margin, alpha),
    }, weights


def _evaluate_setup(setup, wave, host, impurity, fractions, unmasked, false_alarm, required_power, target=None):
    name = _identity(setup["name"], "setup name")
    path_mm = _number(setup["path_length_mm"], "Path length (mm)")
    resolution = _number(setup["gaussian_fwhm_cm_1"], "Gaussian resolution")
    floor = _number(setup["minimum_transmission"], "Minimum trusted transmission", high=1.0)
    if floor == 1:
        raise ValueError("Minimum trusted transmission must be below 1")
    noise = setup["noise"]
    uncertainty = _number(noise["transmission_sd"], "Transmission noise standard deviation", high=1.0)
    correlation = _number(noise["correlation_length_cm_1"], "Correlation length", include_low=True)
    if noise["role"] not in _NOISE_ROLES:
        raise ValueError("Noise role must be measured_blank_summary or planning_assumption")
    source = _identity(noise.get("source"), "noise source")
    stride = setup.get("channel_stride", 1)
    if type(stride) is not int or stride < 1:
        raise ValueError("Channel stride must be a positive integer")

    instrument = InstrumentConfig(resolution)
    path_cm = path_mm / 10
    null = render_transmission(wave, host, path_length_cm=path_cm, instrument=instrument)
    alternatives = [
        render_transmission(wave, (1 - fraction) * host + fraction * impurity,
                            path_length_cm=path_cm, instrument=instrument).measured_ratio
        for fraction in fractions
    ]
    # One channel mask is frozen for the full grid of hypotheses. Nothing is
    # removed based on the subsequently observed signal.
    usable = unmasked & null.trusted_window & (null.measured_ratio >= floor)
    for ratio in alternatives:
        usable &= ratio >= floor
    sampled = np.zeros_like(usable)
    sampled[::stride] = True
    use = usable & sampled
    result = {"name": name, "path_length_mm": path_mm, "gaussian_fwhm_cm_1": resolution,
              "minimum_transmission": floor, "channel_stride": stride, "channels": int(use.sum()),
              "noise": {"transmission_sd": uncertainty, "correlation_length_cm_1": correlation,
                        "role": noise["role"], "source": source}}
    if use.sum() < 4:
        return {**result, "status": "insufficient_usable_channels", "estimates": []}

    # Differentiate exp(-s tau) at s=1 before blurring. This tangent is
    # only a direction heuristic, never the basis for the rejection threshold.
    depth = host * path_cm
    kernel = _kernel(float(wave[1] - wave[0]), instrument)
    tangent = _blur(-depth * null.intrinsic_ratio, kernel) / kernel.sum()
    estimates = []
    for fraction, ratio in zip(fractions, alternatives):
        estimate, weights = _score_fraction(
            wave, use, null.measured_ratio, ratio, tangent, depth, kernel,
            uncertainty, correlation, false_alarm,
        )
        estimates.append({"fraction": fraction, **estimate})
        if fraction == target:
            result["target"] = estimates[-1]
            if weights is not None:
                result["target_score"] = {"wavenumber_cm_1": wave[use].tolist(),
                                          "transmission_fraction_weights": weights.tolist()}
    return {**result, "status": "scored", "estimates": estimates,
            "smallest_tested_fraction_meeting_power": next(
                (row["fraction"] for row in estimates if row["power"] >= required_power), None)}


def evaluate_ir_design(manifest_path: Path) -> dict:
    """Evaluate a frozen experiment-design problem without native calculations."""
    manifest_path = Path(manifest_path).resolve()
    data = manifest_path.read_bytes()
    manifest = json.loads(data)
    if (not isinstance(manifest, dict) or type(manifest.get("schema_version")) is not int
            or manifest["schema_version"] != 1 or manifest.get("mixture_model") != MIXTURE_MODEL):
        raise ValueError(f"Design requires schema_version 1 and mixture_model {MIXTURE_MODEL}")
    condition = manifest["condition"]
    if condition.get("phase") != "gas":
        raise ValueError("Impurity design currently covers additive, homogeneous gas-cell transmission")
    condition = {
        "phase": "gas",
        "temperature_K": _number(condition["temperature_K"], "Temperature (K)"),
        "pressure_bar": _number(condition["pressure_bar"], "Pressure (bar)"),
        "carrier": _identity(condition["carrier"], "broadening carrier"),
        "target_total_concentration_mol_L": _number(
            condition["target_total_concentration_mol_L"], "Total modeled analyte concentration"),
    }
    # The host and impurity share a declared total analyte concentration. In
    # the ideal carrier model it cannot exceed the total gas concentration.
    ideal_total = _ideal_total(condition)
    if condition["target_total_concentration_mol_L"] > ideal_total * (1 + 1e-6):
        raise ValueError("Modeled analyte concentration exceeds the ideal total gas concentration")

    host_wave, host, host_source = _standard(manifest["host"], manifest_path.parent, condition, "host")
    impurity_wave, impurity, impurity_source = _standard(
        manifest["impurity"], manifest_path.parent, condition, "impurity",
    )
    if host_source["name"].casefold() == impurity_source["name"].casefold():
        raise ValueError("Declare distinct host and impurity identities")
    if not np.array_equal(host_wave, impurity_wave):
        raise ValueError("Both standards must use the same native coefficient grid")
    raw_fractions = manifest.get("candidate_fractions", [])
    if not isinstance(raw_fractions, list):
        raise ValueError("candidate_fractions must be a list")
    target = _number(manifest["target_fraction"], "Target impurity fraction", high=1.0)
    fractions = sorted({target, *(
        _number(value, "Candidate impurity fraction", high=1.0) for value in raw_fractions
    )})
    decision = manifest["decision"]
    false_alarm = _number(decision["false_alarm_probability"], "False alarm probability", high=0.5)
    required_power = _number(decision["minimum_detection_power"], "Minimum detection power", high=1.0)
    if not false_alarm < required_power < 1:
        raise ValueError("Minimum detection power must exceed false alarm probability and be below 1")

    unmasked = np.ones_like(host_wave, dtype=bool)
    for low, high in manifest.get("excluded_regions_cm_1", []):
        low = _number(low, "Excluded region lower wavenumber")
        high = _number(high, "Excluded region upper wavenumber")
        if high <= low:
            raise ValueError("Excluded region must be ascending")
        unmasked &= ~((host_wave >= low) & (host_wave <= high))

    designs = [_evaluate_setup(setup, host_wave, host, impurity, fractions, unmasked, false_alarm, required_power, target)
               for setup in manifest["setups"]]
    if not designs or len({row["name"] for row in designs}) != len(designs):
        raise ValueError("Declare one or more uniquely named setups")
    designs.sort(key=lambda row: (-row.get("target", {}).get("guarded_separation", -math.inf), row["name"]))
    best = designs[0] if designs[0]["estimates"] else None
    selected = best if best and best["target"]["power"] >= required_power else None

    for source in (host_source, impurity_source):
        if sha256_file(Path(source["path"])) != source["sha256"]:
            raise ValueError("An absorption coefficient source changed during design")
    manifest_hash = sha256(data).hexdigest()
    if sha256_file(manifest_path) != manifest_hash:
        raise ValueError("The experiment design changed during evaluation")
    return {
        "schema_version": 1, "kind": "storca_ir_impurity_design", "manifest_sha256": manifest_hash,
        "status": "qualified_under_declared_model" if selected else "unresolved_under_declared_model",
        "condition": condition, "mixture_model": MIXTURE_MODEL, "target_fraction": target,
        "false_alarm_probability": false_alarm, "minimum_detection_power": required_power,
        "recommended_setup": selected["name"] if selected else None, "setups": designs,
        "sources": {"host": host_source, "impurity": impurity_source},
        "blank_nuisance_terms": ["offset", "linear_slope", "nonnegative_host_loading"],
        "power_basis": "one_sided_gaussian_lower_bound_all_nonnegative_host_loadings",
        "excluded_regions_cm_1": manifest.get("excluded_regions_cm_1", []),
        "laboratory_detection_limit_established": False,
        "limitations": [
            "Fractions replace host within the declared total analyte concentration.",
            "Power assumes the supplied coefficient traces, additive gas absorption, Gaussian line spread, and the declared correlated Gaussian noise.",
            "A local host tangent selects the score direction. Its threshold covers the entire nonlinear host-only curve.",
            "Power refers to the specified alternative loading. No resolved contrast means no test is proposed.",
            "All retained channels must operate in the stated noise range. Independently check detector validity before testing.",
            "Other interfering species, concentration-dependent line shapes and model discrepancy are outside this calculation.",
            "The false alarm probability applies to the single predeclared test at the selected setup, with no post-acquisition selection.",
            "The smallest reported fraction comes from the evaluated grid.",
        ],
    }


def write_ir_design(manifest_path: Path, output: Path) -> dict:
    report = evaluate_ir_design(manifest_path)
    content = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    output = Path(output)
    try:
        with output.open("x", encoding="utf-8") as stream:
            stream.write(content)
    except FileExistsError:
        if output.read_text(encoding="utf-8") != content:
            raise ValueError(f"Refusing to replace a different design report: {output}") from None
    return report
