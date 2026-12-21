"""Recompute the frozen offline study, then read reference-only observations."""

import csv
from hashlib import sha256
import json
import math
from pathlib import Path

from storca.association import R, infer_pair, load_model, study

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def response_linearity():
    with (ROOT / "monomer_oh.csv").open(newline="") as stream:
        pairs = [(float(row["number_density_cm_3"]), float(row["integrated_absorbance_cm_1"]))
                 for row in csv.DictReader(stream)]
    if len(pairs) != 8 or not all(x > 0 and y > 0 for x, y in pairs) or pairs != sorted(pairs):
        raise ValueError("Expected the eight ordered monomer markers")
    density, area = pairs[-1]
    residual = [x/density - y/area for x, y in pairs[:-1]]
    return {"anchor": "highest density", "n_scored": len(residual),
            "rmse": math.sqrt(sum(v**2 for v in residual) / len(residual)),
            "max_absolute_difference": max(map(abs, residual)),
            "scope": read("linearity-protocol.json")["scope"]}


def score():
    protocol = read("protocol.json")
    model, digest = load_model("CC(=O)O")
    if digest != protocol["prediction_sha256"]:
        raise ValueError("Prediction inputs differ from the frozen benchmark")
    settings = protocol["settings"]
    result = study(model, temperature=settings["temperature_K"], path_mm=settings["path_length_mm"])
    first, last = result["points"][0], result["points"][-1]
    carbonyl = next(b for b in model["response"]["bands"] if b["label"] == "C=O")
    targets = read("observations.json")
    ref, lines = targets["static_cell"], targets["assignments"]
    if ref["temperature_K"] != result["temperature_K"]:
        raise ValueError("Temperature mismatch")
    m = carbonyl["monomer_cm_1"] - lines["monomer_CO_cm_1"]
    d = carbonyl["dimer_cm_1"] - lines["dimer_CO_cm_1"]
    scores = {}
    for key in result["models"]:
        row = {"monomer_error_cm_1": m, "dimer_error_cm_1": None if key == "A" else d,
               "splitting_error_cm_1": None if key == "A" else m - d,
               "paired_fraction_endpoints": [p[key]["fraction_of_units_paired"] for p in (first, last)]}
        scores[key] = row
        if key in ("A", "B"):
            row["K_comparison"] = "no dimer" if key == "A" else "no pressure-independent equilibrium"
            continue
        # K° = pD p° / pM². Both constants must use the same standard pressure.
        predicted = first[key]["K"] * ref["standard_pressure_torr"] / result["standard_pressure_torr"]
        error = math.log(predicted / ref["K"])
        row.update(K_at_IR_standard=predicted, log_K_error=error,
                   absolute_delta_G_error_kJ_mol=abs(error)*R*result["temperature_K"]/1000)
        p1, p2 = [p[key]["pressure_torr"] for p in (first, last)]
        ratios = [p[key]["bands"]["C=O"]["area_ratio_D_over_M"] for p in (first, last)]
        row["inverse_closure_relative_errors"] = [
            infer_pair(p1, p2, scale*ratios[0], scale*ratios[1], standard=ref["standard_pressure_torr"])["K"]
            / predicted - 1 for scale in (1, 7)]
    return {"scope": protocol["study"], "model_sha256": digest,
            "sources_sha256": {f: sha256((ROOT / f).read_bytes()).hexdigest() for f in
                               ("observations.json", "protocol.json", "linearity-protocol.json", "monomer_oh.csv")},
            "targets": targets, "models": scores, "relative_response": response_linearity(),
            "measurement_design": result["design"]["recommended_pair"], "experimental_predictor_validated": False}


if __name__ == "__main__":
    print(json.dumps(score(), indent=2, allow_nan=False))
