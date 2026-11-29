"""Test local dossier artifacts and lookup behavior with isolated transport."""

from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from urllib.error import HTTPError

from storca.describe import canonical_identity_smiles, describe_smiles
from storca.enrich import PubChemLookupError, enrich_pubchem
from storca.molecule_report import build_molecule_report


def response(payload):
    return BytesIO(json.dumps(payload).encode())


def annotations(cid, *sections):
    return {
        "Record": {
            "RecordNumber": cid,
            "Section": list(sections),
            "Reference": [{"ReferenceNumber": 1, "SourceName": "Example reference laboratory",
                           "SourceID": "E17", "URL": "https://example.invalid/reference/E17",
                           "LicenseURL": "https://example.invalid/license"}],
        }
    }


class MoleculeReportTests(unittest.TestCase):
    def test_offline_dossier_writes_portable_artifacts_and_exact_precedent(self):
        with tempfile.TemporaryDirectory() as temporary, patch("storca.enrich.urlopen") as transport:
            output = Path(temporary)
            report = build_molecule_report("OCC", output)
            transport.assert_not_called()
            self.assertEqual(report, json.loads((output / "molecule.json").read_text()))
            self.assertEqual(report["status"], "completed")
            self.assertEqual(report["lookup"], {"status": "not_requested", "network_accessed": False})
            self.assertEqual(report["description"]["canonical_smiles"], "CCO")
            self.assertEqual(report["description"]["formula"], "C2H6O")
            self.assertEqual(report["description"]["functional_groups"], ["alcohol"])
            ir_link, = report["curated_spectral_links"]
            self.assertEqual(ir_link["source"]["identifier"], "C64175")
            self.assertFalse(ir_link["trace_imported"])
            self.assertEqual(set(report["artifacts"]), {"structure_png", "initial_xyz"})
            for key, filename in report["artifacts"].items():
                self.assertEqual(filename, Path(filename).name)
                checksum = sha256((output / filename).read_bytes()).hexdigest()
                self.assertEqual(report["artifact_evidence"][key]["sha256"], checksum)
            self.assertEqual((output / "initial.xyz").read_text().splitlines()[0], "9")
            card, = report["common_reactions"]["cards"]
            self.assertEqual(card["status"], "documented_exact_precedent")
            self.assertEqual(card["target_site"]["oxygen_atom"], 3)
            self.assertEqual([row["name"] for row in card["precedent"]["products"]], ["ethyl acetate", "water"])
            self.assertIn("unresolved", report["common_reactions"]["interpretation"])

    def test_dossier_retains_2d_and_identity_when_3d_seed_fails(self):
        with tempfile.TemporaryDirectory() as temporary, patch(
            "src.molecule_tools.smiles_to_xyz", side_effect=RuntimeError("no seed in fixture")
        ):
            output = Path(temporary)
            report = build_molecule_report("CCO", output)
            self.assertEqual(report["status"], "partial")
            self.assertEqual(report["description"]["canonical_smiles"], "CCO")
            self.assertTrue((output / report["artifacts"]["structure_png"]).is_file())
            self.assertNotIn("initial_xyz", report["artifacts"])
            self.assertEqual(report["artifact_evidence"]["initial_xyz"]["status"], "unavailable")

    def test_identity_and_reaction_role_counterexamples(self):
        acid = describe_smiles("CC(=O)O")
        self.assertIn("carboxylic_acid", acid["functional_groups"])
        self.assertNotIn("alcohol", acid["functional_groups"])
        amide = describe_smiles("CC(N)=O")
        self.assertIn("amide", amide["functional_groups"])
        self.assertNotIn("primary_or_secondary_amine", amide["functional_groups"])
        self.assertIn("primary_or_secondary_amine", describe_smiles("CCN")["functional_groups"])
        self.assertNotIn("ether", describe_smiles("CC(=O)OC")["functional_groups"])
        self.assertIn("phenol", describe_smiles("Oc1ccccc1")["functional_groups"])
        self.assertEqual(describe_smiles("CC(=O)[O-].[Na+]")["compound_class"], "multicomponent")
        self.assertEqual(describe_smiles("[13CH3]CO")["isotope_atom_count"], 1)
        self.assertGreater(describe_smiles("CC(O)C(=O)O")["unspecified_stereochemistry_count"], 0)
        self.assertNotEqual(canonical_identity_smiles("C[C@H](O)C(=O)O"),
                            canonical_identity_smiles("C[C@@H](O)C(=O)O"))
        self.assertEqual(canonical_identity_smiles("[CH3:1][CH2:2][OH:3]"), "CCO")
        with self.assertRaisesRegex(ValueError, "SMILES"):
            describe_smiles("")

        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            exact = build_molecule_report("CC(=O)O", base / "exact", partner="OCC")["common_reactions"]
            self.assertEqual(exact["status"], "documented_exact_precedent")
            self.assertEqual(exact["cards"][0]["target_site"]["role"], "monocarboxylic_acid")
            analogue = build_molecule_report("CCCO", base / "analogue", partner="CC(=O)O")["common_reactions"]
            self.assertEqual(analogue["status"], "family_analogy")
            self.assertEqual(analogue["cards"][0]["precedent"], exact["cards"][0]["precedent"])
            for number, partner in enumerate(("CC(N)=O", "CC(=O)[O-].[Na+]", "Oc1ccccc1")):
                pair = build_molecule_report("CCO", base / str(number), partner=partner)
                self.assertEqual(pair["common_reactions"]["status"], "no_curated_match")
            salt = build_molecule_report("CC(=O)[O-].[Na+]", base / "salt")
            self.assertEqual(salt["common_reactions"]["status"], "no_curated_match")
            self.assertEqual(salt["artifact_evidence"]["initial_xyz"]["status"], "outside_scope")

    def test_verified_pubchem_record_and_provider_attribution(self):
        properties = {"PropertyTable": {"Properties": [
            {"CID": 887, "SMILES": "CC(C)O", "Title": "Wrong candidate"},
            {"CID": 702, "SMILES": "OCC", "Title": "Ethanol", "MolecularFormula": "C2H6O"},
        ]}}
        synonyms = {"InformationList": {"Information": [{"CID": 702, "Synonym": ["Ethanol"]}]}}
        descriptions = annotations(702, {"TOCHeading": "Record Description", "Information": [
            {"ReferenceNumber": 1, "Value": {"StringWithMarkup": [{"String": "Reference ethanol annotation."}]}},
            {"ReferenceNumber": 9, "Value": {"StringWithMarkup": [{"String": "Unattributed text."}]}},
        ]})
        spectral = annotations(702, {"TOCHeading": "Spectral Information", "Section": [
            {"TOCHeading": "FTIR Spectra", "Information": [
                {"ReferenceNumber": 1, "Value": {"StringWithMarkup": [{"String": "Reported entry", "Markup": [
                    {"URL": "https://example.invalid/spectrum/E17"},
                    {"URL": "javascript:alert(1)"},
                ]}]}},
            ]},
            {"TOCHeading": "Common spectra", "Information": [
                {"ReferenceNumber": 1, "Value": {"StringWithMarkup": [{"String": "Generic", "Markup": [
                    {"URL": "https://example.invalid/search"},
                ]}]}},
            ]},
        ]})
        with tempfile.TemporaryDirectory() as temporary, patch(
            "storca.enrich.urlopen", side_effect=[response(x) for x in (properties, synonyms, descriptions, spectral)]
        ) as transport:
            report = build_molecule_report("CCO", temporary, lookup=True)
        self.assertEqual(report["lookup"]["status"], "matched")
        matched = report["lookup"]["record"]["pubchem"]
        self.assertEqual(matched["cid"], 702)
        self.assertEqual(matched["synonyms"], ["Ethanol"])
        annotation, = matched["descriptions"]
        self.assertEqual(annotation["text"], "Reference ethanol annotation.")
        self.assertEqual(annotation["source"]["identifier"], "E17")
        reference, = matched["spectral_links"]
        self.assertEqual(reference["technique"], "IR")
        self.assertEqual(reference["url"], "https://example.invalid/spectrum/E17")
        self.assertFalse(reference["trace_imported"])
        self.assertEqual(transport.call_count, 4)
        self.assertIn("SMILES", transport.call_args_list[0].args[0].full_url)
        self.assertTrue(all(item["retrieved_at_utc"] for item in report["lookup"]["record"]["provenance"]["requests"]))

    def test_wrong_or_ambiguous_structure_never_reaches_annotation_lookup(self):
        cases = [
            ("C[C@H](O)C(=O)O", [{"CID": 1, "SMILES": "C[C@@H](O)C(=O)O"}], "identity_unverified"),
            ("[13CH3]CO", [{"CID": 702, "SMILES": "CCO"}], "identity_unverified"),
            ("CCO", [{"CID": 702, "ConnectivitySMILES": "CCO"}], "identity_unverified"),
            ("CCO", [{"CID": 1, "SMILES": "CCO"}, {"CID": 2, "SMILES": "OCC"}], "ambiguous_match"),
        ]
        for smiles, rows, expected in cases:
            with self.subTest(smiles=smiles), patch(
                "storca.enrich.urlopen", return_value=response({"PropertyTable": {"Properties": rows}})
            ) as transport:
                with self.assertRaises(PubChemLookupError) as error:
                    enrich_pubchem(smiles, include_descriptions=True, include_spectral_links=True)
                self.assertEqual(error.exception.status, expected)
                transport.assert_called_once()

    def test_http_failure_retains_local_dossier_and_optional_failure_retains_cid(self):
        def not_found():
            return HTTPError("https://pubchem.ncbi.nlm.nih.gov", 404, "Not found", {}, None)

        with tempfile.TemporaryDirectory() as temporary, patch("storca.enrich.urlopen", side_effect=not_found()):
            report = build_molecule_report("CCO", temporary, lookup=True)
            self.assertEqual(report["lookup"]["status"], "not_found")
            self.assertEqual(report["status"], "partial")
            self.assertEqual(report["description"]["formula"], "C2H6O")
            self.assertTrue((Path(temporary) / "molecule.json").is_file())

        properties = response({"PropertyTable": {"Properties": [{"CID": 702, "SMILES": "CCO"}]}})
        wrong_cid = response(annotations(15))
        with patch("storca.enrich.urlopen", side_effect=[properties, not_found(), wrong_cid]):
            record = enrich_pubchem("CCO", include_descriptions=True)
        self.assertEqual(record["pubchem"]["cid"], 702)
        self.assertEqual(record["pubchem"]["synonym_status"], "not_found")
        self.assertEqual(record["pubchem"]["description_status"], "identity_unverified")
        self.assertEqual(record["pubchem"]["descriptions"], [])
