"""Explicit, source-labelled external molecule enrichment."""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from http.client import HTTPException
from pathlib import Path
import re
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlsplit
from urllib.request import Request, urlopen


PUBCHEM_PROPERTIES = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/{smiles}/property/SMILES,InChIKey,Title,IUPACName,MolecularFormula,MolecularWeight,XLogP,TPSA/JSON"
PUBCHEM_SYNONYMS = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/synonyms/JSON"
PUBCHEM_DESCRIPTIONS = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON?heading=Record%20Description"
PUBCHEM_SPECTRAL_INFORMATION = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON?heading=Spectral%20Information"
MAX_RESPONSE_BYTES = 2 * 1024 * 1024


class PubChemLookupError(RuntimeError):
    def __init__(self, status: str, message: str, *, requests=()):
        self.status = status
        self.requests = list(requests)
        super().__init__(message)


def _get_json(url: str, *, timeout_seconds: float) -> dict:
    request = Request(url, headers={"Accept": "application/json", "User-Agent": "STORCA/0.1 (+local chemistry workflow)"})
    try:
        with urlopen(request, timeout=timeout_seconds) as response:
            body = response.read(MAX_RESPONSE_BYTES + 1)
        if len(body) > MAX_RESPONSE_BYTES:
            raise PubChemLookupError("invalid_response", "PubChem response exceeded the size limit")
        payload = json.loads(body)
        if not isinstance(payload, dict):
            raise PubChemLookupError("invalid_response", "PubChem response must be a JSON object")
        return payload
    except HTTPError as error:
        status = "not_found" if error.code == 404 else "unavailable"
        raise PubChemLookupError(status, f"PubChem request failed with HTTP {error.code}") from error
    except (OSError, HTTPException) as error:
        reason = error.reason if isinstance(error, URLError) else error
        raise PubChemLookupError("unavailable", f"PubChem request failed: {reason}") from error
    except (UnicodeError, json.JSONDecodeError) as error:
        raise PubChemLookupError("invalid_response", "PubChem returned invalid JSON") from error


def _pug_view_annotations(payload, cid):
    """Read provider-attributed PUG View entries and their heading paths."""
    record = payload.get("Record")
    if not isinstance(record, dict) or record.get("RecordNumber") != cid:
        raise PubChemLookupError("identity_unverified", "PUG View CID differs from the verified compound")
    references = {
        row["ReferenceNumber"]: row
        for row in record.get("Reference", ())
        if isinstance(row, dict) and isinstance(row.get("ReferenceNumber"), int)
    }
    sections = [(section, ()) for section in record.get("Section", ())]
    while sections:
        section, parents = sections.pop()
        if not isinstance(section, dict):
            continue
        heading = section.get("TOCHeading")
        path = parents + ((heading,) if isinstance(heading, str) and heading else ())
        sections.extend((child, path) for child in reversed(section.get("Section", ())))
        for item in section.get("Information", ()):
            reference = references.get(item.get("ReferenceNumber")) if isinstance(item, dict) else None
            if not reference or not reference.get("SourceName"):
                continue
            origin = {"name": reference["SourceName"], "reference_number": reference["ReferenceNumber"]}
            origin.update({
                target: reference[key]
                for key, target in (
                    ("SourceID", "identifier"), ("URL", "url"), ("LicenseURL", "license_url"),
                    ("LicenseNote", "license_note"), ("Description", "description"),
                )
                if reference.get(key)
            })
            yield path, item, origin


def _sources(payload, cid):
    """Take only Record Description text bound to its original annotation source."""
    return [
        {"kind": "source_annotation", "text": row["String"], "source": origin}
        for path, item, origin in _pug_view_annotations(payload, cid)
        if path and path[-1] == "Record Description"
        for row in item.get("Value", {}).get("StringWithMarkup", ())
        if isinstance(row, dict) and isinstance(row.get("String"), str) and row["String"].strip()
    ]


def _spectral_links(payload, cid):
    """Retain provider links from a technique-specific annotation without importing its data."""
    method_patterns = (
        ("NMR", r"\bnmr\b|\bnuclear magnetic resonance\b"),
        ("Raman", r"\braman\b"),
        ("IR", r"\b(ir|ft-?ir|infrared)\b"),
    )
    links = {}
    for path, item, origin in _pug_view_annotations(payload, cid):
        if "Spectral Information" not in path:
            continue
        annotation_name = item.get("Name")
        candidates = (*path, annotation_name) if isinstance(annotation_name, str) else path
        methods = {name for heading in candidates for name, pattern in method_patterns
                   if re.search(pattern, heading, flags=re.IGNORECASE)}
        if len(methods) != 1:
            continue
        method = next(iter(methods))
        for row in item.get("Value", {}).get("StringWithMarkup", ()):
            if not isinstance(row, dict):
                continue
            for marker in row.get("Markup", ()):
                url = marker.get("URL") if isinstance(marker, dict) else None
                if not isinstance(url, str):
                    continue
                parts = urlsplit(url)
                if parts.scheme not in {"https", "http"} or not parts.hostname or parts.username is not None:
                    continue
                links.setdefault((method, url, origin["reference_number"]), {
                    "kind": "source_link", "technique": method, "url": url, "source": origin,
                    "source_heading": path[-1], "trace_imported": False,
                })
                if len(links) == 20:
                    return list(links.values())
    return list(links.values())


def enrich_pubchem(
    smiles: str, *, timeout_seconds: float = 10.0, synonym_limit: int = 10, include_descriptions: bool = False,
    include_spectral_links: bool = False,
) -> dict:
    """Return only properties for a verified isomeric SMILES match in PubChem."""
    if not math.isfinite(timeout_seconds) or timeout_seconds <= 0 or synonym_limit < 0:
        raise ValueError("Timeout must be positive and synonym limit cannot be negative")
    from .describe import canonical_identity_smiles

    canonical_smiles = canonical_identity_smiles(smiles)
    if " |" in canonical_smiles:
        raise PubChemLookupError("identity_unverified", "Enhanced stereochemistry requires a different identity source")
    requests = []

    def request(url):
        entry = {"url": url, "retrieved_at_utc": datetime.now(timezone.utc).isoformat()}
        requests.append(entry)
        try:
            result = _get_json(url, timeout_seconds=timeout_seconds)
        except PubChemLookupError as error:
            entry.update(status=error.status, reason=str(error))
            raise PubChemLookupError(error.status, str(error), requests=requests) from error
        entry["status"] = "retrieved"
        return result

    property_url = PUBCHEM_PROPERTIES.format(smiles=quote(canonical_smiles, safe=""))
    payload = request(property_url)
    table = payload.get("PropertyTable")
    properties = table.get("Properties", []) if isinstance(table, dict) else []
    if not isinstance(properties, list):
        raise PubChemLookupError("invalid_response", "Invalid PubChem property table", requests=requests)
    if not properties:
        raise PubChemLookupError("not_found", "PubChem returned no entries for this structure", requests=requests)
    matches = []
    incomplete_identity = False
    for record in properties:
        pubchem_smiles = (record.get("SMILES") or record.get("IsomericSMILES")) if isinstance(record, dict) else None
        cid = record.get("CID") if isinstance(record, dict) else None
        if not pubchem_smiles or type(cid) is not int or cid <= 0:
            incomplete_identity = True
            continue
        try:
            matched = canonical_identity_smiles(pubchem_smiles) == canonical_smiles
        except ValueError:
            incomplete_identity = True
            continue
        if matched:
            matches.append((record, pubchem_smiles))
    if len(matches) != 1 or incomplete_identity:
        status = "ambiguous_match" if len(matches) > 1 else "identity_unverified"
        raise PubChemLookupError(status, "PubChem did not provide one verifiable isomeric structure match", requests=requests)
    record, verified_smiles = matches[0]
    cid = record["CID"]
    synonyms: list[str] = []
    synonym_url = None
    synonym_status = "not_requested"
    if synonym_limit:
        synonym_url = PUBCHEM_SYNONYMS.format(cid=cid)
        try:
            rows = request(synonym_url).get("InformationList", {}).get("Information", ())
            row = next((row for row in rows if row.get("CID") == cid), None)
            if row is None:
                raise PubChemLookupError("identity_unverified", "Synonym response did not match the verified CID")
            synonyms = [name for name in row.get("Synonym", ()) if isinstance(name, str)][:synonym_limit]
            synonym_status = "retrieved" if synonyms else "not_found"
        except PubChemLookupError as error:
            synonym_status = error.status
        except (AttributeError, TypeError):
            synonym_status = "invalid_response"
    descriptions = []
    description_url = None
    description_status = "not_requested"
    if include_descriptions:
        description_url = PUBCHEM_DESCRIPTIONS.format(cid=cid)
        try:
            descriptions = _sources(request(description_url), cid)
            description_status = "retrieved" if descriptions else "not_found"
        except PubChemLookupError as error:
            description_status = error.status
        except (AttributeError, TypeError):
            description_status = "invalid_response"
    spectral_links = []
    spectral_url = None
    spectral_status = "not_requested"
    if include_spectral_links:
        spectral_url = PUBCHEM_SPECTRAL_INFORMATION.format(cid=cid)
        try:
            spectral_links = _spectral_links(request(spectral_url), cid)
            spectral_status = "linked" if spectral_links else "not_found"
        except PubChemLookupError as error:
            spectral_status = error.status
        except (AttributeError, TypeError, ValueError):
            spectral_status = "invalid_response"
    return {
        "schema_version": 1,
        "kind": "external_compound_enrichment",
        "input_smiles": smiles,
        "canonical_smiles": canonical_smiles,
        "pubchem": {
            "cid": cid,
            "record_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}",
            "identity": {"status": "matched", "comparison": "RDKit isomeric structure equality",
                         "source_smiles": verified_smiles, "source_inchi_key": record.get("InChIKey")},
            "title": record.get("Title"),
            "iupac_name": record.get("IUPACName"),
            "molecular_formula": record.get("MolecularFormula"),
            "molecular_weight_g_mol": record.get("MolecularWeight"),
            "xlogp": record.get("XLogP"),
            "tpsa_a2": record.get("TPSA"),
            "synonyms": synonyms,
            "synonym_status": synonym_status,
            "descriptions": descriptions,
            "description_status": description_status,
            "spectral_links": spectral_links,
            "spectral_status": spectral_status,
        },
        "provenance": {
            "source": "PubChem PUG REST",
            "description_source": "PubChem PUG View third-party annotations" if include_descriptions else None,
            "network_accessed": True,
            "retrieved_at_utc": requests[0]["retrieved_at_utc"],
            "property_url": property_url,
            "synonym_url": synonym_url,
            "description_url": description_url,
            "spectral_url": spectral_url,
            "requests": requests,
        },
        "limitations": [
            "PUG REST values are source-reported compound properties or descriptors and may change.",
            "PUG View text is attributed to its listed provider. Retrieval does not independently verify the annotation.",
            "The structure check identifies the database entry. This result provides no specimen identification or safety assessment.",
        ],
    }


def write_enrichment(path: Path, result: dict) -> Path:
    path = Path(path)
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return path
