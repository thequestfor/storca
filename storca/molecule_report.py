"""Offline-first molecule dossier with optional, identity-bound source lookup."""

from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path

from .describe import _parse_smiles, canonical_identity_smiles, describe_smiles
from .enrich import PubChemLookupError, enrich_pubchem


ESTERIFICATION_REFERENCE = {
    "title": "Kinetic of Esterification of Ethyl Alcohol by Acetic Acid on a Catalytic Resin",
    "author": "Erol İnce",
    "year": 2002,
    "url": "https://dergipark.org.tr/en/pub/pajes/article/218733",
}
ESTERIFICATION_EXAMPLE = {
    "reactants": [
        {"name": "ethanol", "smiles": "CCO", "role": "primary_aliphatic_alcohol"},
        {"name": "acetic acid", "smiles": "CC(=O)O", "role": "monocarboxylic_acid"},
    ],
    "products": [
        {"name": "ethyl acetate", "smiles": "CCOC(C)=O"},
        {"name": "water", "smiles": "O"},
    ],
    "reported_setup": "Liquid-phase batch study with an acidic polymer resin catalyst",
    "source": ESTERIFICATION_REFERENCE,
}


# NIST Chemistry WebBook species pages with an inspected IR spectrum section.
_NIST_IR_RECORDS = {
    "CC=O": "C75070",
    "CCO": "C64175",
    "CNC": "C124403",
}


def _curated_spectral_links(canonical_smiles):
    record_id = _NIST_IR_RECORDS.get(canonical_smiles)
    if record_id is None:
        return []
    return [{
        "kind": "source_link",
        "technique": "IR",
        "url": f"https://webbook.nist.gov/cgi/cbook.cgi?ID={record_id}&Mask=80#IR-Spec",
        "source": {"name": "NIST Chemistry WebBook", "identifier": record_id},
        "trace_imported": False,
    }]


def _esterification_site(smiles):
    """Restrict analogue matching to simple acyclic neutral substrates."""
    from rdkit import Chem

    molecule = _parse_smiles(smiles)
    if (len(Chem.GetMolFrags(molecule)) != 1 or molecule.GetRingInfo().NumRings()
            or any(atom.GetAtomicNum() not in {1, 6, 8} or atom.GetFormalCharge()
                   or atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms())):
        return None
    oxygens = sum(atom.GetAtomicNum() == 8 for atom in molecule.GetAtoms())
    multiple_bonds = sum(bond.GetBondType() != Chem.BondType.SINGLE for bond in molecule.GetBonds())
    if oxygens == 1 and multiple_bonds == 0:
        alcohol = Chem.MolFromSmarts("[O;X2;H1;+0]-[C;X4;H2]-[C]")
        sites = molecule.GetSubstructMatches(alcohol)
        if len(sites) == 1:
            return {"role": "primary_aliphatic_alcohol", "oxygen_atom": sites[0][0]+1}
    if oxygens == 2 and multiple_bonds == 1:
        acid = Chem.MolFromSmarts("[C;X3;+0](=[O;X1;+0])-[O;X2;H1;+0]")
        sites = molecule.GetSubstructMatches(acid)
        if len(sites) == 1:
            return {"role": "monocarboxylic_acid", "carbonyl_carbon_atom": sites[0][0]+1}
    return None


def common_reactions(canonical_smiles, partner_smiles=None):
    """Show reviewed examples and analogies without unrestricted generation."""
    site = _esterification_site(canonical_smiles)
    partner_site = _esterification_site(partner_smiles) if partner_smiles else None
    if not site or (partner_smiles and (not partner_site or partner_site["role"] == site["role"])):
        return {"status": "no_curated_match", "cards": [],
                "interpretation": "No example in the current catalog for the supplied role or pair."}

    example_by_role = {item["role"]: item["smiles"] for item in ESTERIFICATION_EXAMPLE["reactants"]}
    partner_role = next(role for role in example_by_role if role != site["role"])
    is_exact = canonical_smiles == example_by_role[site["role"]] and (
        partner_smiles is None or partner_smiles == example_by_role[partner_role]
    )
    status = "documented_exact_precedent" if is_exact else "family_analogy"
    return {
        "status": status,
        "interpretation": "Reported example only. Feasibility, rate and conversion for the user's conditions are unresolved.",
        "cards": [{
            "rule_id": "acid_catalyzed_esterification_primary_aliphatic_v1",
            "title": "Acid-catalyzed esterification",
            "status": status,
            "target_site": site,
            "partner_role": partner_role,
            "partner_site": partner_site,
            "site_index_basis": "One-based RDKit atom order from the reported canonical SMILES",
            "net_change": "In the conventional net transformation, the alcohol oxygen bonds to the acid carbonyl carbon.",
            "precedent": ESTERIFICATION_EXAMPLE,
        }],
    }


def build_molecule_report(smiles, output_dir, *, lookup=False, partner=None):
    """Write a shareable molecule.json and any available local structure files."""
    from src.molecule_tools import smiles_to_png, smiles_to_xyz

    description = describe_smiles(smiles)
    canonical = description["canonical_smiles"]
    partner_smiles = canonical_identity_smiles(partner) if partner is not None else None
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    if any((output_dir / name).exists() or (output_dir / name).is_symlink()
           for name in ("molecule.json", "structure.png", "initial.xyz")):
        raise ValueError(f"An output already exists in {output_dir}. Choose a fresh output directory.")
    report = {
        "schema_version": 1,
        "kind": "storca_molecule_report",
        "status": "completed",
        "description": description,
        "artifacts": {},
        "artifact_evidence": {},
        "lookup": {"status": "not_requested", "network_accessed": False},
        "partner_smiles": partner_smiles,
        "common_reactions": common_reactions(canonical, partner_smiles),
        "curated_spectral_links": _curated_spectral_links(canonical),
    }

    def artifact(key, filename, producer, provenance):
        try:
            path = Path(producer(canonical, output_dir / filename))
            checksum = sha256(path.read_bytes()).hexdigest()
        except (OSError, RuntimeError, ValueError) as error:
            report["status"] = "partial"
            report["artifact_evidence"][key] = {"status": "unavailable", "reason": str(error)}
            return
        report["artifacts"][key] = filename
        report["artifact_evidence"][key] = {"status": "generated", "sha256": checksum, **provenance}

    artifact("structure_png", "structure.png", smiles_to_png, {"source": "RDKit 2D depiction"})
    if description["component_count"] == 1 and description["atom_count_with_implicit_hydrogens"] <= 128:
        is_atom = description["atom_count_with_implicit_hydrogens"] == 1
        artifact("initial_xyz", "initial.xyz", smiles_to_xyz, {
            "source": "Single-atom coordinate convention" if is_atom else "RDKit conformer embedding and UFF selection",
            "intended_use": "Calculation seed only",
            "random_seed": None if is_atom else 42,
        })
    else:
        report["status"] = "partial"
        report["artifact_evidence"]["initial_xyz"] = {
            "status": "outside_scope",
            "reason": "Automatic 3D seeds are limited to one connected component with at most 128 nuclei.",
        }

    if lookup:
        try:
            source = enrich_pubchem(canonical, include_descriptions=True, include_spectral_links=True)
            report["lookup"] = {"status": "matched", "network_accessed": True, "record": source}
        except PubChemLookupError as error:
            report["status"] = "partial"
            report["lookup"] = {"status": error.status, "network_accessed": bool(error.requests),
                                "reason": str(error), "requests": error.requests}
    (output_dir / "molecule.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report
