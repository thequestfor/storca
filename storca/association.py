"""Ideal-vapor 2 M ⇌ D, harmonic line areas, and two-pressure inference."""

from __future__ import annotations

import hashlib
import json
import math
from itertools import combinations
from pathlib import Path

from .describe import canonical_identity_smiles
from .ir_quantities import LN_10

R = 8.31446261815324  # J/(mol K)
TORR_PA = 101325 / 760
DEFAULT_MODEL = Path(__file__).with_name("data") / "acetic_acid.json"
BASELINES = {
    "A": "isolated monomer",
    "B": "fixed molecular ratio from C at the reference condition",
    "C": "reference thermodynamics and harmonic sticks",
    "D": "computed thermodynamics and harmonic sticks",
}


def _number(x, name, *, positive=True):
    if (type(x) not in (float, int) or not math.isfinite(x)
            or (positive and x <= 0)):
        raise ValueError(f"Invalid {name}")
    return float(x)


def _text(x, name):
    if not isinstance(x, str) or not x.strip():
        raise ValueError(f"Missing {name}")


def load_model(smiles, path=None):
    raw = (DEFAULT_MODEL if path is None else Path(path)).read_bytes()
    model = json.loads(raw)
    if not isinstance(model, dict) or type(model.get("schema_version")) is not int or model["schema_version"] != 1:
        raise ValueError("Expected association model version 1")
    if canonical_identity_smiles(smiles) != canonical_identity_smiles(model["smiles"]):
        raise ValueError("No matching association data. Supply --model for this pair or use spectrum for molecular IR.")
    _text(model["name"], "name")
    if not isinstance(model["species"], list) or len(model["species"]) != 2:
        raise ValueError("Describe the monomer and its dimer")
    for species in model["species"]:
        _text(species, "species")
    from rdkit import Chem
    if len(Chem.GetMolFrags(Chem.MolFromSmiles(model["smiles"]))) != 1:
        raise ValueError("An association model needs one connected monomer")
    if model["species"][0] == model["species"][1]:
        raise ValueError("Monomer and dimer must have different labels")
    lo, hi = model["temperature_K"]
    anchor = _number(model["reference_temperature_K"], "reference temperature")
    if not _number(lo, "minimum temperature") <= anchor <= _number(hi, "maximum temperature"):
        raise ValueError("Reference temperature outside model range")
    _number(model["standard_pressure_torr"], "standard pressure")
    if _number(model["reference_pressure_torr"], "reference pressure") > _number(
            model["species_pressure_limit_torr"], "pressure limit"):
        raise ValueError("Reference pressure exceeds model limit")
    for key in ("reference", "theory"):
        params = model["thermochemistry"][key]
        for name in ("enthalpy_kcal_mol", "entropy_cal_mol_K"):
            _number(params[name], name, positive=False)
        _text(params["method"], "thermochemistry method")
        _text(params["source"], "thermochemistry source")
    response = model["response"]
    _text(response["source"], "line source")
    _text(response["method"], "line method")
    if not isinstance(response["bands"], list) or not 1 <= len(response["bands"]) <= 100:
        raise ValueError("Supply 1–100 paired harmonic bands")
    labels = set()
    for band in response["bands"]:
        _text(band["label"], "band label")
        if band["label"] in labels:
            raise ValueError("Duplicate band label")
        labels.add(band["label"])
        for species in ("monomer", "dimer"):
            for unit in ("cm_1", "km_mol"):
                _number(band[f"{species}_{unit}"], unit)
    return model, hashlib.sha256(raw).hexdigest()


def equilibrium_constant(params, temperature):
    """Dimensionless association K at the declared standard pressure."""
    g = 4.184 * (1000 * params["enthalpy_kcal_mol"] - temperature * params["entropy_cal_mol_K"])
    return _number(math.exp(-g / (R * temperature)), "equilibrium constant")


def molecular_ratio(k, pressure, standard, *, acid_units=False):
    """Stable positive root for r=pD/pM. Input is pM+pD or pM+2pD."""
    x = k * pressure / standard
    return 2 * x / (1 + math.sqrt(1 + (8 if acid_units else 4) * x))


def infer_pair(p1, p2, ratio1, ratio2, *, standard=760., relative_bound=None):
    """Infer K without knowing the common ratio of dimer and monomer strengths.

    Pressure is measured species pressure, never monomer-equivalent loading.
    Bounds describe errors in each *area ratio* at exact known pressures.
    """
    for value in (p1, p2, ratio1, ratio2, standard):
        _number(value, "pressure, integrated D/M ratio or standard pressure")
    if p2 <= p1:
        raise ValueError("Two different species pressures in ascending order are required")
    s = p2 / p1
    q = ratio2 / ratio1
    if not math.isfinite(s) or not math.isfinite(q):
        raise ValueError("Contrast outside numerical range")
    result = {"pressure_ratio": s, "area_ratio_change": q, "standard_pressure_torr": standard,
              "physical_open_interval": [math.sqrt(s), s], "K": None, "K_bounds": None}

    def solve(change):
        # r2/r1 = change, s = change*(1+change*r1)/(1+r1)
        r1 = (s - change) / (change * change - s)
        return _number(standard * r1 * (1 + r1) / p1, "inferred K")

    low, high = q, q
    if relative_bound is not None:
        if not 0 <= _number(relative_bound, "ratio error bound", positive=False) < 1:
            raise ValueError("Fractional bound must be in [0, 1)")
        factor = (1 + relative_bound) / (1 - relative_bound)
        low, high = q / factor, q * factor
        result.update(relative_bound=relative_bound, ratio_change_bounds=[low, high])
    tol = 64 * math.ulp(s)
    if high < math.sqrt(s) - tol or low > s + tol:
        return dict(result, status="inconsistent_with_equilibrium_model")
    if low <= math.sqrt(s) + tol or high >= s - tol:
        return dict(result, status="unresolved_near_limiting_law")
    if relative_bound is not None:
        result["K_bounds"] = [solve(high), solve(low)]
    return dict(result, status="conditional", K=solve(q))


def _point(model, temperature, path_cm, pressure, ratio, k, acid_units):
    monomer = pressure / (1 + (2 if acid_units else 1) * ratio)
    dimer = monomer * ratio
    total = monomer + dimer
    if total > model["species_pressure_limit_torr"] * (1 + 1e-12):
        raise ValueError("Predicted species pressure exceeds model scope")
    concentrations = [p * TORR_PA / (1000 * R * temperature) for p in (monomer, dimer)]
    bands = {}
    for band in model["response"]["bands"]:
        # One km/mol is 1e5 cm/mol. A dimer line is per mole of dimers.
        am, ad = [100 * c * band[f"{species}_km_mol"] for c, species in
                  zip(concentrations, ("monomer", "dimer"))]
        fraction = ad / (am + ad)
        bands[band["label"]] = {
            "integrated_alpha_cm_2": [am, ad],
            "integrated_decadic_absorbance_cm_1": [value * path_cm / LN_10 for value in (am, ad)],
            "dimer_area_fraction": fraction, "area_ratio_D_over_M": ad / am,
            "centroid_cm_1": (1 - fraction) * band["monomer_cm_1"] + fraction * band["dimer_cm_1"],
        }
    return {
        "K": k, "pressure_torr": total, "partial_pressures_torr": [monomer, dimer],
        "concentrations_mol_L": concentrations,
        "monomer_equivalents_mmol_L": 1000 * (concentrations[0] + 2 * concentrations[1]),
        "dimer_mole_fraction": ratio / (1 + ratio),
        "fraction_of_units_paired": 2 * ratio / (1 + 2 * ratio), "bands": bands,
    }


def reference_spread(model_hash, temperature):
    """Propagate only the joint fit covariance, keeping the frozen center unchanged."""
    fit = json.loads(DEFAULT_MODEL.with_name("acetic_fit.json").read_bytes())
    if fit["model_sha256"] != model_hash:
        return None
    variance = (fit["sd_H_kcal_mol"] ** 2 + (temperature * fit["sd_S_kcal_mol_K"]) ** 2
                - 2 * temperature * fit["cov_H_S_kcal2_mol2_K"])
    sd_g = math.sqrt(variance)
    return {"source": fit, "sd_delta_G_kcal_mol": sd_g, "sd_log_K": sd_g * 4184 / (R * temperature),
            "scope": "Sensitivity at ±1 fit SD in log K, conditional on NMR inference. No model discrepancy or intensity error."}


def _design(points):
    """Maximize the worst sensitivity to log K across C and D at two pressures."""
    if len(points) < 2:
        return {"status": "requires_two_distinct_species_pressures"}
    pairs = []
    for first, second in combinations(points, 2):
        sensitivity = {}
        for model in ("C", "D"):
            # d log r / d log K = 1/(1 + x_D). The common response cancels.
            sensitivity[model] = (1 / (1 + first[model]["dimer_mole_fraction"])
                                  - 1 / (1 + second[model]["dimer_mole_fraction"]))
        # Ratio of ratios cancels the unknown dimer/monomer line strength factor.
        def change(key):
            m1, d1 = first[key]["partial_pressures_torr"]
            m2, d2 = second[key]["partial_pressures_torr"]
            return (d2 / m2) / (d1 / m1)
        q = {key: change(key) for key in ("B", "C", "D")}
        # A fractional bound e per observation expands each predicted q by
        # (1+e)/(1-e) each way. Two resulting intervals must be disjoint.
        threshold = math.tanh(abs(math.log(q["D"] / q["C"])) / 4)
        pairs.append({"pressures_torr": [row["input"] for row in (first, second)],
                      "predicted_area_ratio_change": q,
                      "C_D_fractional_error_threshold_per_ratio": threshold,
                      "absolute_log_sensitivity": sensitivity, "worst_case": min(sensitivity.values())})
    best = max(pairs, key=lambda x: x["worst_case"])
    if best["worst_case"] <= 1e-12:
        return {"status": "insensitive", "pairs": pairs}
    return {"status": "conditional_design", "recommended_pair": best, "pairs": pairs,
            "model_discrimination": "To distinguish C and D point hypotheses, bound each ratio error strictly below the stated threshold. The fit and systematic uncertainties can still prevent discrimination.",
            "local_log_error_amplification": 1 / best["worst_case"],
            "criterion": "Maximize minimum absolute d log(area-ratio change)/d log K across C and D.",
            "assumptions": "Exact species pressures, equal fractional precision and cost, resolved intrinsic areas, constant response ratio at fixed T. Confirm dynamic range separately."}


def study(model, *, temperature, path_mm, pressures=None, loadings=None):
    """Hold the pressure convention fixed across competing explanations."""
    _number(temperature, "temperature")
    _number(path_mm, "optical path")
    if not model["temperature_K"][0] <= temperature <= model["temperature_K"][1]:
        raise ValueError("Temperature outside association model range")
    if pressures is not None and loadings is not None:
        raise ValueError("Choose species pressures or monomer-equivalent loadings")
    acid_units = loadings is not None
    values = loadings if acid_units else model["study_pressures_torr"] if pressures is None else pressures
    if not isinstance(values, list) or not 1 <= len(values) <= 100:
        raise ValueError("Choose 1–100 sample conditions")
    values = sorted(_number(x, "sample pressure or loading") for x in values)
    if len(set(values)) != len(values):
        raise ValueError("Duplicate sample conditions")
    thermo = model["thermochemistry"]
    standard = model["standard_pressure_torr"]
    fixed = molecular_ratio(equilibrium_constant(thermo["reference"], model["reference_temperature_K"]),
                            model["reference_pressure_torr"], standard)
    kc, kd = [equilibrium_constant(thermo[source], temperature) for source in ("reference", "theory")]
    points = []
    for value in values:
        p = value * R * temperature / TORR_PA if acid_units else value
        if p < 1e-12 or p > model["species_pressure_limit_torr"]:
            raise ValueError("Outside pressure range for the four models including isolated monomer")
        rows = {"input": value}
        for label, k in zip(BASELINES, (None, None, kc, kd)):
            ratio = molecular_ratio(k, p, standard, acid_units=acid_units) if k else (0 if label == "A" else fixed)
            rows[label] = _point(model, temperature, path_mm / 10, p, ratio, k, acid_units)
            for key, band in rows[label]["bands"].items():
                ref = points[0][label]["bands"][key] if points else band
                band["area_change_cm_1"] = [x - y for x, y in zip(
                    band["integrated_decadic_absorbance_cm_1"], ref["integrated_decadic_absorbance_cm_1"])]
                band["centroid_change_cm_1"] = band["centroid_cm_1"] - ref["centroid_cm_1"]
        points.append(rows)
    return {"temperature_K": temperature, "path_length_mm": path_mm,
            "control": "monomer_equivalents_mmol_L" if acid_units else "species_pressure_torr",
            "points": points, "models": BASELINES, "standard_pressure_torr": standard,
            "design": {"status": "requires_species_pressure_control"} if acid_units else _design(points)}
