"""Retrospective scoring on sealed reports only. Never imported by prediction."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from storca.association import R
from storca.gas_thermo import ensemble
from storca.ir_contracts import sha256_file

ROOT = Path(__file__).resolve().parent
PROTOCOL_SHA256 = "5ddacf301f0b34c3e449e7892c9f5f73be553902e5ccb664d6e2651e7d4a1cad"


def _check(path):
    base = path.resolve().parents[2]
    policy = ROOT / "native-protocol.json"
    if sha256_file(policy) != PROTOCOL_SHA256:
        raise ValueError("Protocol digest changed")
    protocol = json.loads(policy.read_text())
    report = json.loads(path.read_text())
    manifest = json.loads((base / "manifest.json").read_text())
    settings = protocol["conditions"]
    molecule = report["smiles"]
    if (
        report["kind"] != "automatic_gas_association"
        or molecule not in {r["smiles"] for r in protocol["systems"]}
        or sha256_file(base / "manifest.json") != report["manifest_sha256"]
        or sha256_file(base / "ledger.json") != report["spending"]["ledger_sha256"]
        or manifest["search"]["smiles"] != molecule
        or manifest["conditions"] != report["conditions"]
        or manifest["policy"]["method"] != ["r2SCAN-3c", "TightSCF", "NoAutoStart"]
        or manifest["policy"]["caps"] != protocol["caps"]["per_system"]
        or manifest["search"]["seed"] != protocol["search_per_system"]["seed"]
    ):
        raise ValueError("Study identity, settings or provenance mismatch")
    conditions = report["conditions"]
    if (
        conditions["temperatures"] != settings["temperature_K"]
        or conditions["pressures"] != settings["pressure_torr"]
        or conditions["path_mm"] != settings["path_mm"]
        or conditions["focus"] is not None
    ):
        raise ValueError("Not the frozen gas series")
    ledger = json.loads((base / "ledger.json").read_text())
    if (
        ledger["campaign_id"] != report["manifest_sha256"]
        or len(ledger["attempts"]) != report["spending"]["invocations"]
    ):
        raise ValueError("Spending and campaign mismatch")
    for task in ledger["attempts"]:
        if task["status"] != "process_completed":
            continue
        for target, digest in {
            **task["sidecar_hashes"],
            task["output"]: task["output_sha256"],
            **task["input_hashes"],
        }.items():
            if sha256_file(Path(target)) != digest:
                raise ValueError("Calculation evidence changed")
    if report["status"] == "conditional_estimate":
        for relative, digest in report["artifacts_sha256"].items():
            if sha256_file(path.parent / relative) != digest:
                raise ValueError("Study products changed")
        if [b["thermochemistry"]["temperature_K"] for b in report["series"]] != settings["temperature_K"]:
            raise ValueError("Missing temperature")
        for b in report["series"]:
            if [p["input"] for p in b["points"]] != conditions["pressures"]:
                raise ValueError("Missing pressure")
            if any(
                max(abs(p["relative_mass_error"]), abs(p["log_mass_action_error"])) > 1e-9
                for p in b["points"]
            ):
                raise ValueError("Numerical guard failed")
            th = b["thermochemistry"]
            if (
                th["standard_Pa"] != settings["standard_Pa"]
                or abs(ensemble(report["minima"], th["temperature_K"])["ln_K"] - th["ln_K"]) > 1.0e-9
            ):
                raise ValueError("Inconsistent thermochemistry")
    return report


def carbonyl(report, size):
    weights = report["series"][0]["thermochemistry"]["within_species"]
    lines = sorted(
        (
            (weights[m["id"]] * l["km_mol"], l["cm_1"])
            for m in report["minima"]
            if m["size"] == size
            for l in m["lines"]
            if l["character"] == "C=O stretch" and 1500 <= l["cm_1"] <= 2100
        ),
        reverse=True,
    )
    if not lines or lines[0][0] <= 0 or (len(lines) > 1 and lines[1][0] >= 0.9 * lines[0][0]):
        return None
    return lines[0][1]


def score(path):
    report = _check(path)
    result = {
        "input_sha256": sha256_file(path),
        "protocol_sha256": PROTOCOL_SHA256,
        "smiles": report["smiles"],
        "status": report["status"],
        "spending": report["spending"],
        "experimental_accuracy_established": False,
    }
    if report["status"] != "conditional_estimate":
        return dict(result, unresolved=report.get("reason", "Incomplete study"))
    result["verified_reciprocal_minima"] = [
        r["id"] for r in report["minima"] if r["motif"] == "reciprocal"
    ]
    result["population_series"] = [
        {
            "temperature_K": b["thermochemistry"]["temperature_K"],
            "fraction_units_paired": [p["fraction_of_units_paired"] for p in b["points"]],
            "focus": b["focus"],
            "dimer_area_fractions": [
                p["bands"].get(b["focus"], {}).get("dimer_area_fraction") for p in b["points"]
            ],
        }
        for b in report["series"]
    ]
    if report["smiles"] == "CC(=O)O":
        ref = json.loads((ROOT / "observations.json").read_text())
        static = ref["static_cell"]
        line = ref["assignments"]
        t = static["temperature_K"]
        th = report["series"][0]["thermochemistry"]
        if t != th["temperature_K"]:
            raise ValueError("Mismatched IR temperature")
        error = th["ln_K"] + math.log(static["standard_pressure_torr"] / 760.0) - math.log(static["K"])
        mon, dimer = carbonyl(report, 1), carbonyl(report, 2)
        if None not in (mon, dimer):
            m = mon - line["monomer_CO_cm_1"]
            d = dimer - line["dimer_CO_cm_1"]
            result["jet_assignment_errors_cm_1"] = {"monomer": m, "dimer": d, "splitting": m - d}
        else:
            result["jet_assignment_errors_cm_1"] = "assignment unresolved"
        result.update(target=ref)
    else:
        # Explicit supplementary reweighting. Never compare 298 K directly to 296 K.
        t = 296.0
        th = ensemble(report["minima"], t)
        error = th["ln_K"] - math.log(th["standard_Pa"] / 361.0)
        result.update(
            target={
                "source": "https://pubmed.ncbi.nlm.nih.gov/17411127/",
                "dissociation_Pa": 361,
                "reported_uncertainty_Pa": 45,
                "scope": "Separate 296 K offline reweighting of frozen minima",
            }
        )
    return dict(
        result,
        temperature_K=t,
        log_K_error=error,
        absolute_delta_G_error_kJ_mol=abs(error) * R * t / 1000,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    print(json.dumps(score(parser.parse_args().study), indent=2, allow_nan=False))
