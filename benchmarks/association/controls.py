"""Offline geometry, information and counterexample controls. Zero native jobs."""

import json
import math
from pathlib import Path

from storca.association import R, load_model, study
from storca.gas_decisions import reference_design, select
from storca.gas_search import identity, plan
from storca.gas_study import mirror_coverage
from storca.gas_thermo import EH


def allocation():
    # Equal simulated cost, independently assigned target strengths. No QM truth.
    rows = [
        dict(id=key, energy_Eh=-100 + gap / EH, motif=motif, contacts=[0] * count)
        for key, gap, motif, count in (
            ("A", 0, "other", 0),
            ("B", 1, "other", 0),
            ("C", 2, "directed", 1),
            ("D", 4, "reciprocal", 2),
        )
    ]
    ranking = select(rows, 298.0)
    out = {
        "policy": ranking,
        "scope": "Synthetic fixed-composition dimer ensemble. Two equal cost slots.",
    }
    for scenario, strengths in (
        ("bright_double_contact", [1, 1, 3, 50]),
        ("missed_bright_other", [1, 50, 1, 1]),
        ("bright_single_contact", [1, 1, 50, 1]),
    ):
        # Independent toy target free energies in kJ/mol relative to A.
        weights = [math.exp(-dg * 1000 / (R * 298)) for dg in (0, 1.5, 2.5, 6.0)]
        signals = {r["id"]: w * s for r, w, s in zip(rows, weights, strengths)}
        out[scenario] = {}
        for rule in ("selected", "energy_only", "diversity_only"):
            captured = sum(signals[k] for k in ranking[rule]) / sum(signals.values())
            out[scenario][rule] = {
                "fraction_of_target_area_represented": captured,
                "gain_over_A_per_extra_slot": captured - signals["A"] / sum(signals.values()),
            }
    return out


def controls():
    root = Path(__file__).resolve().parent
    protocol = json.loads((root / "native-protocol.json").read_text())
    structures = {}
    for sm in [x["smiles"] for x in protocol["systems"]] + protocol["offline_controls"]:
        try:
            s = plan(sm)
        except ValueError as error:
            structures[sm] = {"unsupported": str(error)}
            continue
        structures[sm] = {
            "rdkit": s["rdkit"],
            "trials": s["trials"],
            "status": s["status"],
            "monomer_seed_mirrors": mirror_coverage(
                identity(sm)[1], [r for r in s["candidates"] if r["size"] == 1]
            ),
            "seeds": {r["id"]: r["motif"] for r in s["candidates"]},
        }
    model, _ = load_model("CC(=O)O")
    fixed = study(model, temperature=298.0, path_mm=130.0)
    ideal = reference_design(fixed, "C=O", None, None)
    measured = reference_design(fixed, "C=O", 0.001, 12.0)
    return {
        "scope": "Seed generation, synthetic allocation and literature measurement scenarios only",
        "native_invocations": 0,
        "structures": structures,
        "allocation": allocation(),
        "equal_fractional_precision": ideal["recommended_pair"],
        "absolute_sd_0.001_max_area_12": measured["recommended_pair"],
        "ideal_D": ideal["alternatives"]["D"]["recommended_pair"],
        "area_limited_D": measured["alternatives"]["D"]["recommended_pair"],
    }


if __name__ == "__main__":
    print(json.dumps(controls(), indent=2, allow_nan=False))
