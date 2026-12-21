"""Direct projected-local-DFT O--H ensemble assembly.

This module is intentionally independent of :mod:`frequency_transfer`.  Local
frequencies and intensities enter only from retained ORCA finite differences;
the remainder of the spectrum comes from retained harmonic ORCA output.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import csv
import hashlib
import json
import math
from pathlib import Path
import tempfile
from typing import Iterable

import numpy as np

# NumPy 1.24+ is supported; trapezoid was introduced in 2.0.
_trapezoid = getattr(np, "trapezoid", None) or np.trapz

from .experimental_ir import apply_measurement_response, resolve_experimental_profile
from .local_mode_fd import calculate_orca_local_modes, replay_retained_local_modes
from .ir_contracts import condition_compatibility
from .spectrum import format_spectrum, write_spectrum_csv


DIRECT_LOCAL_DFT_SCHEMA_VERSION = 1


@dataclass(frozen=True)
class DirectLocalDFTConfig:
    schema_version: int = DIRECT_LOCAL_DFT_SCHEMA_VERSION
    oh_region_min_cm_1: float = 2800.0
    oh_region_max_cm_1: float = 3900.0
    grid_min_cm_1: float = 400.0
    grid_max_cm_1: float = 4000.0
    grid_step_cm_1: float = 0.5
    residual_fwhm_cm_1: float = 6.0
    expected_valid_local_modes: int | None = None
    harmonic_scale_factor: float = 0.97
    minimum_valid_environments_per_class: int = 3
    material_fingerprint_degradation: float = 0.02


def plan_six_representative_direct_local_dft(
    conformers: list[dict], *, maximum_additional_orca_invocations: int = 24,
) -> dict:
    """Plan representatives 4--6 without silently exceeding the stated budget."""
    jobs = []
    for position in range(4, min(6, len(conformers)) + 1):
        conformer = conformers[position - 1]
        bonds = [
            dict(item) for item in (conformer.get("local_stretch_bonds") or [])
            if str(item.get("bond_class", "")).upper().replace("–", "-").startswith("O-H")
        ]
        frequency_output = str(conformer.get("frequency_output") or "")
        retained_path = (
            Path(frequency_output).parent / "local-mode-finite-differences" / "local-modes.json"
            if frequency_output else Path("")
        )
        retained = json.loads(retained_path.read_text()) if frequency_output and retained_path.is_file() else {}
        retained_modes = retained.get("modes") or []
        cached = len(retained_modes) == len(bonds) and all(
            item.get("status") == "validated" for item in retained_modes
        )
        jobs.append({
            "representative_position": position,
            "xyz": str(conformer.get("optimized_xyz") or ""),
            "frequency_output": frequency_output,
            "bonds": bonds,
            "cached_valid_modes": len(retained_modes) if cached else 0,
            "orca_invocations": 0 if cached else 4 * len(bonds),
        })
    required = sum(item["orca_invocations"] for item in jobs)
    existing = collect_direct_local_modes(conformers[:3])
    existing_valid = sum(item["validation_status"] == "validated" for item in existing)
    requested_total_modes = len(existing) + sum(len(item["bonds"]) for item in jobs)
    return {
        "schema_version": DIRECT_LOCAL_DFT_SCHEMA_VERSION,
        "kind": "six_representative_direct_local_dft_plan",
        "ncores_per_orca_invocation": 8,
        "maximum_additional_orca_invocations": maximum_additional_orca_invocations,
        "required_additional_orca_invocations": required,
        "existing_valid_modes_representatives_1_to_3": existing_valid,
        "requested_total_modes_representatives_1_to_6": requested_total_modes,
        "acceptance_expected_total_modes": requested_total_modes,
        "acceptance_mode_count_basis": "derived_from_frozen_six_representative_manifest",
        "jobs": jobs,
        "status": "planned" if required <= maximum_additional_orca_invocations and len(jobs) == 3 else "failed_closed_budget_or_coverage",
        "budget_consistency": (
            "consistent" if required <= maximum_additional_orca_invocations else
            "specified_bonds_require_more_than_24_gradient_invocations"
        ),
        "mode_count_consistency": "manifest_derived",
    }


def run_six_representative_direct_local_dft(
    run_dir: Path, *, maximum_additional_orca_invocations: int = 24,
    ncores: int = 8, method_keywords: list[str] | None = None,
    nist_reference_csv: Path | None = None, baseline_spectrum_csv: Path | None = None,
    reference_condition: dict | None = None, baseline_condition: dict | None = None,
    progress=None,
    campaign_runtime=None,
) -> dict:
    """Acquire representatives 4--6, then assemble all six; fail before ORCA on over-budget plans."""
    run_dir = Path(run_dir)
    conformers_path = run_dir / "clusters" / "conformers.json"
    if not conformers_path.is_file():
        return {"status": "failed_closed_missing_conformers"}
    conformers = json.loads(conformers_path.read_text())
    plan = plan_six_representative_direct_local_dft(
        conformers, maximum_additional_orca_invocations=maximum_additional_orca_invocations,
    )
    plan_path = run_dir / "direct-local-dft-plan.json"
    plan_path.write_text(json.dumps(plan, indent=2, sort_keys=True) + "\n")
    if plan["status"] != "planned":
        return {**plan, "artifact": str(plan_path)}
    required = plan["required_additional_orca_invocations"]
    if required:
        if campaign_runtime is None:
            return {**plan, "status": "failed_closed_missing_campaign_runtime", "artifact": str(plan_path)}
        campaign_runtime.require_capacity(required)
    ledger_path = run_dir / "direct-local-dft-orca-invocations.json"
    results = []
    failed_closed = False
    for job in plan["jobs"]:
        position = int(job["representative_position"])
        xyz = Path(job["xyz"])
        frequency_output = Path(job["frequency_output"])
        if not xyz.is_file() or not frequency_output.parent.is_dir():
            results.append({**job, "status": "missing_representative_artifact"})
            break
        if progress:
            progress(f"Direct local DFT representative {position}/6 on {ncores} cores")
        try:
            root = frequency_output.parent / "local-mode-finite-differences"
            combined_path = root / "local-modes.json"
            if job["orca_invocations"] == 0 and job["bonds"]:
                cached = json.loads(combined_path.read_text())
                _verify_direct_local_modes(combined_path, cached, xyz, job["bonds"])
                conformers[position - 1]["local_mode_output"] = str(combined_path)
                results.append({**job, "status": "reused_verified_artifact"})
                continue
            completed_modes = []
            bond_results = []
            for bond_index, bond in enumerate(job["bonds"]):
                result = calculate_orca_local_modes(
                    xyz, [bond], root / f"direct-bond-{bond_index:03d}",
                    hard_orca_invocation_cap=maximum_additional_orca_invocations,
                    ncores=ncores, method_keywords=method_keywords,
                    orca_ledger_path=ledger_path,
                    ledger_namespace=f"direct-representative-{position:03d}-bond-{bond_index:03d}",
                    campaign_runtime=campaign_runtime,
                )
                bond_results.append({
                    "bond_index": bond_index, "status": result["status"],
                    "artifact": str((root / f"direct-bond-{bond_index:03d}" / "local-modes.json").resolve()),
                })
                completed_modes.extend(result.get("modes") or [])
                if result["status"] != "completed":
                    failed_closed = True
                    break
            combined = {
                "schema_version": DIRECT_LOCAL_DFT_SCHEMA_VERSION,
                "kind": "orca_projected_local_modes_direct_ensemble_input",
                "status": "completed" if len(completed_modes) == len(job["bonds"]) and all(item.get("status") == "validated" for item in completed_modes) else "failed_validation",
                "modes": completed_modes, "bond_results": bond_results,
                "orca_invocation_ledger": str(ledger_path),
            }
            root.mkdir(parents=True, exist_ok=True)
            combined_path.write_text(json.dumps(combined, indent=2, sort_keys=True) + "\n")
            conformers[position - 1]["local_mode_output"] = str(combined_path)
            results.append({**job, "status": combined["status"], "bond_results": bond_results})
            if failed_closed:
                break
        except Exception as error:
            results.append({**job, "status": "failed", "error": str(error)})
            failed_closed = True
            break
    conformers_path.write_text(json.dumps(conformers, indent=2, sort_keys=True) + "\n")
    report = write_direct_local_dft_artifacts(
        run_dir, conformers[:6],
        config=DirectLocalDFTConfig(expected_valid_local_modes=plan["acceptance_expected_total_modes"]),
        nist_reference_csv=nist_reference_csv,
        baseline_spectrum_csv=baseline_spectrum_csv,
        reference_condition=reference_condition,
        baseline_condition=baseline_condition,
    )
    report["acquisition"] = {
        "plan": str(plan_path), "orca_invocation_ledger": str(ledger_path), "results": results,
    }
    Path(report["artifact"]).write_text(json.dumps(
        {key: value for key, value in report.items() if key != "artifact"},
        indent=2, sort_keys=True,
    ) + "\n")
    return report


def _finite(value, default: float = 0.0) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return default
    return result if math.isfinite(result) else default


def coordination_class(bond: dict) -> str:
    return ":".join((
        str(bond.get("bond_class", "O-H")),
        str(bond.get("spectral_band_class", "oh_stretch")),
        str(bond.get("coordination_class", "unclassified")),
    ))


def _geometry_provenance(path: Path) -> dict:
    path = Path(path)
    return {
        "path": str(path),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None,
        "status": "retained" if path.is_file() else "missing",
    }


def _direct_mode_receipts(local: Path, payload: dict) -> list[Path]:
    """Use the exact native leaves of a single calculation or per-bond assembly."""
    if payload.get("kind") != "orca_projected_local_modes_direct_ensemble_input":
        return [local]
    bond_results = payload.get("bond_results") or []
    if not bond_results or len(bond_results) != len(payload.get("modes") or []):
        raise ValueError("Incomplete combined direct local-mode receipt")
    receipts = []
    for index, bond_result in enumerate(bond_results):
        expected = (local.parent / f"direct-bond-{index:03d}" / "local-modes.json").resolve()
        recorded = Path(bond_result["artifact"]).resolve()
        if bond_result["bond_index"] != index or recorded != expected:
            raise ValueError("Unexpected per-bond direct local-mode receipt")
        receipts.append(expected)
    return receipts


def _verify_direct_local_modes(local: Path, payload: dict, geometry: Path, bonds: list[dict]) -> dict:
    """Replay native values and bind them to the requested geometry and bonds."""
    local = local.resolve()
    source_digest = hashlib.sha256(geometry.read_bytes()).hexdigest()
    mode_rows = []
    source_hashes = {}
    for path in _direct_mode_receipts(local, payload):
        source_hashes[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
        native = replay_retained_local_modes(path)
        if native["artifact_hashes"].get(str(path.parent / "input.xyz")) != source_digest:
            raise ValueError("Local-mode reference geometry differs from representative")
        native_rows = json.loads(path.read_text())["modes"]
        if path != local and len(native_rows) != 1:
            raise ValueError("Direct per-bond receipt must contain one mode")
        mode_rows.extend(native_rows)
        source_hashes.update(native["artifact_hashes"])
    if (mode_rows != payload.get("modes") or [row.get("bond") for row in mode_rows] != bonds
            or any(row.get("status") != "validated" for row in mode_rows)):
        raise ValueError("Local-mode rows differ from verified requested bonds")
    return source_hashes


def collect_direct_local_modes(conformers: Iterable[dict]) -> list[dict]:
    """Collect an auditable mode row for every requested local oscillator."""
    rows: list[dict] = []
    for position, conformer in enumerate(conformers, start=1):
        geometry = Path(str(conformer.get("optimized_xyz") or ""))
        local_path_value = conformer.get("local_mode_output")
        if not local_path_value and conformer.get("frequency_output"):
            local_path_value = str(
                Path(conformer["frequency_output"]).parent
                / "local-mode-finite-differences" / "local-modes.json"
            )
        local_path = Path(str(local_path_value or ""))
        payload = json.loads(local_path.read_text()) if local_path.is_file() else {}
        modes = payload.get("modes") or []
        expected_bonds = conformer.get("local_stretch_bonds") or []
        count = max(len(expected_bonds), len(modes))
        raw_weight = _finite(
            conformer.get("population_weight", conformer.get("weight", 0.0)), 0.0,
        )
        molecule_count = max(1, int(conformer.get("cluster_size") or 1))
        for bond_index in range(count):
            mode = modes[bond_index] if bond_index < len(modes) else {}
            bond = dict(
                mode.get("bond")
                or (expected_bonds[bond_index] if bond_index < len(expected_bonds) else {})
            )
            status = str(mode.get("status") or "missing")
            source = "orca_projected_local_mode_finite_difference" if mode else "missing"
            rows.append({
                "representative_position": position,
                "independent_environment_id": str(
                    conformer.get("independent_environment_id") or f"representative-{position}"
                ),
                "geometry": _geometry_provenance(geometry),
                "local_mode_artifact": str(local_path),
                "bond": bond,
                "coordination_class": coordination_class(bond),
                "trajectory_occupancy_weight": raw_weight,
                "molecule_normalization_divisor": molecule_count,
                "frequency_cm-1": mode.get("frequency_cm-1"),
                "intensity_km_mol": mode.get("intensity_km_mol"),
                "frequency_step_disagreement_cm-1": mode.get(
                    "frequency_step_disagreement_cm-1"
                ),
                "validation_status": status,
                "frequency_source": source,
                "intensity_source": source,
            })
    return rows


def coordination_class_coverage(mode_rows: Iterable[dict]) -> dict[str, dict]:
    grouped: dict[str, list[dict]] = {}
    for row in mode_rows:
        if "coordination_class" not in row:
            continue
        grouped.setdefault(str(row["coordination_class"]), []).append(row)
    report = {}
    for key, members in sorted(grouped.items()):
        valid = [item for item in members if item["validation_status"] == "validated"]
        environment_weights: dict[str, float] = {}
        all_environment_weights: dict[str, float] = {}
        for item in members:
            env = str(item["independent_environment_id"])
            weight = max(0.0, _finite(item["trajectory_occupancy_weight"]))
            all_environment_weights[env] = max(all_environment_weights.get(env, 0.0), weight)
        for item in valid:
            env = str(item["independent_environment_id"])
            weight = max(0.0, _finite(item["trajectory_occupancy_weight"]))
            environment_weights[env] = max(environment_weights.get(env, 0.0), weight)
        total = sum(all_environment_weights.values())
        covered = sum(environment_weights.values())
        normalized = [value / covered for value in environment_weights.values()] if covered else []
        ess = 1.0 / sum(value * value for value in normalized) if normalized else 0.0
        report[key] = {
            "requested_modes": len(members),
            "valid_modes": len(valid),
            "valid_independent_environments": len(environment_weights),
            "trajectory_occupancy_total": total,
            "trajectory_occupancy_covered": covered,
            "occupancy_coverage_fraction": covered / total if total else 0.0,
            "effective_sample_size": ess,
        }
    return report


def _gaussian(grid: np.ndarray, center: float, fwhm: float) -> np.ndarray:
    sigma = fwhm / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    return np.exp(-0.5 * np.square((grid - center) / sigma)) / (
        sigma * math.sqrt(2.0 * math.pi)
    )


def assemble_direct_local_dft(
    conformers: list[dict], *, config: DirectLocalDFTConfig | None = None,
) -> tuple[np.ndarray, np.ndarray, list[dict], dict]:
    """Replace verified, unmixed O--H coordinates; preserve all other modes.

    Frequency alone never identifies a replaceable mode. Missing Hessians,
    stale geometries, ambiguous coordinates and coupled modes retain the
    harmonic spectrum and refuse the corresponding local-mode replacement.
    """
    resolved = config or DirectLocalDFTConfig()
    grid = np.arange(
        resolved.grid_min_cm_1,
        resolved.grid_max_cm_1 + resolved.grid_step_cm_1 / 2,
        resolved.grid_step_cm_1,
    )
    signal = np.zeros_like(grid)
    rows = collect_direct_local_modes(conformers)
    raw_weights = [item.get("population_weight", item.get("weight")) for item in conformers]
    if any(isinstance(w, bool) or not isinstance(w, (int, float))
           or not math.isfinite(w) or not 0 <= w <= 1 for w in raw_weights):
        raise ValueError("Direct spectra require explicit finite population fractions for every environment")
    weights = np.asarray(raw_weights, dtype=float)
    represented_mass = float(weights.sum())
    if represented_mass > 1 + 1e-8:
        raise ValueError("Environment population fractions exceed unity")
    # Preserve missing population mass. A partial acquisition must not acquire
    # full ensemble intensity merely because failed/absent members are omitted.

    harmonic_rows = []
    replacement_reports = []
    for position, conformer in enumerate(conformers, start=1):
        divisor = max(1, int(conformer.get("cluster_size") or 1))
        harmonic_modes = conformer.get("ir_modes") or []
        if not harmonic_modes and conformer.get("frequency_output"):
            try:
                from src.parser import parse_orca_ir
                harmonic_modes = parse_orca_ir(Path(conformer["frequency_output"]))
            except (OSError, ValueError):
                harmonic_modes = []
        local_rows = [row for row in rows if row["representative_position"] == position]
        replacement_modes: set[int] = set()
        replacement = {
            "representative_position": position,
            "status": "not_requested" if not local_rows else "failed_closed",
            "matching_basis": "same_geometry_internal_coordinate_participation",
            # These are conservative assembly eligibility thresholds, not an
            # experimental accuracy or coupled-subspace validation claim.
            "minimum_target_coordinate_participation": 0.95,
            "maximum_unassigned_target_participation": 0.05,
            "replaced_harmonic_modes": [],
            "failures": [],
        }
        if local_rows:
            try:
                from .ir_modes import parse_orca_normal_modes
                from .mode_character import BOHR_PER_ANGSTROM, mode_character_fingerprints

                if any(row["validation_status"] != "validated" for row in local_rows):
                    raise ValueError("incomplete_validated_local_modes")
                if any(not math.isfinite(float(row["frequency_cm-1"]))
                       or float(row["frequency_cm-1"]) <= 0
                       or not math.isfinite(float(row["intensity_km_mol"]))
                       or float(row["intensity_km_mol"]) < 0 for row in local_rows):
                    raise ValueError("invalid_local_frequency_or_intensity")
                output_value = conformer.get("frequency_output")
                if not output_value:
                    raise ValueError("missing_harmonic_hessian")
                hessian = Path(output_value).with_suffix(".hess")
                mode_set = parse_orca_normal_modes(hessian)
                geometry = Path(str(conformer.get("optimized_xyz") or ""))
                geometry_lines = geometry.read_text().splitlines()
                atom_count = int(geometry_lines[0])
                atoms = [line.split() for line in geometry_lines[2:2 + atom_count]]
                coordinates = np.asarray([[float(value) for value in atom[1:4]] for atom in atoms])
                if (tuple(atom[0] for atom in atoms) != mode_set.atom_labels
                        or coordinates.shape != mode_set.coordinates_bohr.shape
                        or not np.allclose(coordinates, mode_set.coordinates_bohr / BOHR_PER_ANGSTROM,
                                           rtol=0.0, atol=1e-4)):
                    raise ValueError("harmonic_hessian_geometry_mismatch")
                targets = {}
                for row in local_rows:
                    heavy = int(row["bond"]["heavy_atom"])
                    hydrogen = int(row["bond"]["hydrogen_atom"])
                    if (min(heavy, hydrogen) < 0
                            or max(heavy, hydrogen) >= len(mode_set.atom_labels)
                            or mode_set.atom_labels[heavy] != "O"
                            or mode_set.atom_labels[hydrogen] != "H"):
                        raise ValueError("unsupported_local_coordinate")
                    key = "stretch:" + "-".join(map(str, sorted((heavy, hydrogen))))
                    if key in targets:
                        raise ValueError("duplicate_local_coordinate")
                    targets[key] = row
                fingerprints = {
                    int(item["mode"]): item for item in mode_character_fingerprints(mode_set)
                }
                table_modes = {}
                for mode in harmonic_modes:
                    mode_index = int(mode["mode"])
                    if mode_index in table_modes:
                        raise ValueError("duplicate_harmonic_mode_index")
                    if (not 0 <= mode_index < len(mode_set.frequencies_cm_1)
                            or not math.isclose(float(mode["freq"]), float(mode_set.frequencies_cm_1[mode_index]),
                                                rel_tol=1e-4, abs_tol=1.0)):
                        raise ValueError("harmonic_mode_table_hessian_mismatch")
                    table_modes[mode_index] = mode
                matches = {key: [] for key in targets}
                for mode_index, mode in table_modes.items():
                    if float(mode["freq"]) <= 0:
                        continue
                    components = fingerprints[mode_index]["components"]
                    participation = {
                        component["key"]: float(component["participation"])
                        for component in components if component["key"] in targets
                    }
                    target_share = sum(participation.values())
                    if target_share <= replacement["maximum_unassigned_target_participation"]:
                        continue
                    dominant = max(participation, key=participation.get)
                    if participation[dominant] < replacement["minimum_target_coordinate_participation"]:
                        raise ValueError("unsupported_mixed_or_coupled_target_mode")
                    matches[dominant].append(mode_index)
                if any(len(modes) != 1 for modes in matches.values()):
                    raise ValueError("missing_or_ambiguous_target_mode_identity")
                for key, modes in matches.items():
                    targets[key]["replaced_harmonic_mode"] = modes[0]
                    targets[key]["replacement_status"] = "verified_unmixed_coordinate"
                    replacement_modes.add(modes[0])
                replacement.update({
                    "status": "accepted",
                    "hessian": _geometry_provenance(hessian),
                    "replaced_harmonic_modes": sorted(replacement_modes),
                })
            except (OSError, ValueError, KeyError, TypeError, IndexError, np.linalg.LinAlgError) as error:
                replacement["failures"].append(str(error))
                for row in local_rows:
                    row["finite_difference_validation_status"] = row["validation_status"]
                    row["replacement_status"] = "failed_closed"
                    if row["validation_status"] == "validated":
                        row["validation_status"] = "unverified_mode_replacement"
        replacement_reports.append(replacement)
        for mode in harmonic_modes:
            raw_frequency = _finite(mode.get("freq"), -1.0)
            intensity = max(0.0, _finite(mode.get("intensity")))
            if raw_frequency <= 0 or (replacement_modes and int(mode["mode"]) in replacement_modes):
                continue
            frequency = raw_frequency * resolved.harmonic_scale_factor
            strength = (weights[position - 1] if len(weights) else 0.0) * intensity / divisor
            signal += strength * _gaussian(grid, frequency, resolved.residual_fwhm_cm_1)
            harmonic_rows.append({
                "representative_position": position,
                "geometry": _geometry_provenance(Path(str(conformer.get("optimized_xyz") or ""))),
                "mode": mode.get("mode"),
                "raw_frequency_cm-1": raw_frequency,
                "frequency_cm-1": frequency,
                "intensity_km_mol": intensity,
                "ensemble_weight": float(weights[position - 1]) if len(weights) else 0.0,
                "molecule_normalization_divisor": divisor,
                "frequency_source": "orca_harmonic",
                "intensity_source": "orca_harmonic",
                "validation_status": "preserved_unreplaced_harmonic_mode",
                "region": "unreplaced_harmonic",
            })

    valid_rows = [item for item in rows if item["validation_status"] == "validated"]
    position_weights = {
        position: float(weights[position - 1])
        for position in range(1, len(weights) + 1)
    }
    for row in valid_rows:
        # Occupancy belongs to an environment, not to each oscillator.  Each
        # oscillator receives that environment weight and is then normalized
        # per methanol molecule below.
        ensemble_weight = position_weights.get(int(row["representative_position"]), 0.0)
        row["ensemble_weight"] = ensemble_weight
        strength = (
            ensemble_weight * max(0.0, _finite(row["intensity_km_mol"]))
            / int(row["molecule_normalization_divisor"])
        )
        row["raw_frequency_cm-1"] = _finite(row["frequency_cm-1"])
        row["frequency_cm-1"] = row["raw_frequency_cm-1"] * resolved.harmonic_scale_factor
        signal += strength * _gaussian(
            grid, _finite(row["frequency_cm-1"]), resolved.residual_fwhm_cm_1,
        )
    oh_source = (
        "orca_harmonic_unreplaced" if not valid_rows else
        "orca_projected_local_mode_finite_difference_with_harmonic_fallback"
        if any(item["status"] == "failed_closed" for item in replacement_reports) else
        "orca_projected_local_mode_finite_difference"
    )
    provenance = {
        "oh_frequency_source": oh_source,
        "oh_intensity_source": oh_source,
        "non_oh_source": "orca_harmonic",
        "replacement_basis": "verified_unmixed_internal_coordinate_identity",
        "mode_replacement": {
            "status": "accepted" if rows and all(
                item["status"] in {"accepted", "not_requested"} for item in replacement_reports
            ) else "failed_closed",
            "representatives": replacement_reports,
        },
        "trajectory_weighting": "recorded_population_fractions_without_renormalization",
        "population_accounting": {
            "represented_fraction": represented_mass,
            "unrepresented_fraction": max(0.0, 1.0 - represented_mass),
            "complete_recorded_coverage": bool(conformers) and math.isclose(represented_mass, 1.0, abs_tol=1e-8),
            "normalization_applied": False,
            "equilibrium_population_validated": False,
        },
        "cluster_normalization": "each_contribution_divided_by_methanol_molecule_count",
        "harmonic_scale_factor": resolved.harmonic_scale_factor,
        "scale_factor_scope": "same_method_level_factor_applied_to_orca_harmonic_and_projected_local_modes",
        "xtb_frequency_correction_used_in_oh_region": False,
        "harmonic_modes_preserved": len(harmonic_rows),
    }
    return grid, signal, rows + harmonic_rows, provenance


def spectrum_band_metrics(grid: np.ndarray, signal: np.ndarray, low: float, high: float) -> dict:
    mask = (grid >= low) & (grid <= high)
    x, y = grid[mask], signal[mask]
    area = float(_trapezoid(y, x)) if len(x) else 0.0
    center = float(_trapezoid(x * y, x) / area) if area > 0 else None
    if not len(y) or float(y.max()) <= 0:
        return {"center_cm-1": center, "fwhm_cm-1": None, "integrated_intensity": area}
    above = x[y >= 0.5 * float(y.max())]
    width = float(above[-1] - above[0]) if len(above) else None
    return {"center_cm-1": center, "fwhm_cm-1": width, "integrated_intensity": area}


def _read_spectrum(path: Path) -> tuple[np.ndarray, np.ndarray]:
    with Path(path).open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows or "wavenumber_cm-1" not in rows[0]:
        raise ValueError(f"Invalid spectrum CSV: {path}")
    value_key = next(key for key in rows[0] if key != "wavenumber_cm-1")
    grid = np.asarray([float(row["wavenumber_cm-1"]) for row in rows])
    values = np.asarray([float(row[value_key]) for row in rows])
    order = np.argsort(grid)
    return grid[order], values[order]


def _normalized_correlation(
    grid: np.ndarray, signal: np.ndarray, reference_path: Path, low: float, high: float,
) -> float | None:
    ref_x, ref_y = _read_spectrum(reference_path)
    mask = (grid >= low) & (grid <= high)
    if mask.sum() < 2:
        return None
    interpolated = np.interp(grid[mask], ref_x, ref_y)
    left, right = signal[mask], interpolated
    if np.std(left) <= 0 or np.std(right) <= 0:
        return None
    return float(np.corrcoef(left, right)[0, 1])


def _absorbance_from_transmittance_percent(values: np.ndarray) -> np.ndarray:
    transmission = np.asarray(values, dtype=float) / 100.0
    if np.any(~np.isfinite(transmission)) or np.any(transmission <= 0):
        raise ValueError("Transmittance-to-absorbance conversion requires positive finite percentages")
    return -np.log10(transmission)


def _regional_shape_metrics(
    grid: np.ndarray, predicted: np.ndarray, reference: np.ndarray, low: float, high: float,
) -> dict:
    mask = (grid >= low) & (grid <= high)
    left, right = predicted[mask], reference[mask]
    if len(left) < 2:
        return {"correlation": None, "normalized_rmse": None}
    left_scale, right_scale = max(float(left.max()), 1.0e-300), max(float(right.max()), 1.0e-300)
    left, right = left / left_scale, right / right_scale
    correlation = float(np.corrcoef(left, right)[0, 1]) if np.std(left) > 0 and np.std(right) > 0 else None
    return {"correlation": correlation, "normalized_rmse": float(np.sqrt(np.mean(np.square(left - right))))}


def write_direct_local_dft_artifacts(
    run_dir: Path, conformers: list[dict], *,
    config: DirectLocalDFTConfig | None = None,
    nist_reference_csv: Path | None = None,
    baseline_spectrum_csv: Path | None = None,
    reference_condition: dict | None = None,
    baseline_condition: dict | None = None,
    _replay: bool = False,
) -> dict:
    """Assemble spectra, metrics, and a fail-closed promotion decision."""
    resolved = config or DirectLocalDFTConfig()
    run_dir = Path(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    grid, intrinsic, ledger, provenance = assemble_direct_local_dft(
        conformers, config=resolved,
    )
    intrinsic_path = write_spectrum_csv(
        run_dir / "spectrum_direct_local_dft_intrinsic.csv", grid, intrinsic,
        "absorption_strength",
    )
    metadata_path = run_dir / "metadata.json"
    metadata = json.loads(metadata_path.read_text()) if metadata_path.is_file() else {}
    condition_path = run_dir / "experimental-condition.json"
    predicted_condition = json.loads(condition_path.read_text()) if condition_path.is_file() else {}
    measurement = predicted_condition.get("measurement") or {}
    if not isinstance(measurement, dict):
        measurement = {"geometry": measurement}
    geometry = measurement.get("geometry") or metadata.get("measurement") or "auto"
    profile = resolve_experimental_profile(
        phase=str(predicted_condition.get("phase") or metadata.get("phase", "liquid")),
        measurement=str(geometry),
        instrument_resolution_cm_1=_finite(measurement.get("resolution_cm_1", metadata.get("instrument_resolution_cm_1")), 4.0),
        apodization=str(measurement.get("apodization") or metadata.get("apodization", "happ-genzel")),
        residual_fwhm_cm_1=_finite(metadata.get("residual_fwhm_cm_1"), 6.0),
    )
    measured = apply_measurement_response(grid, intrinsic, profile=profile)
    transmission, column = format_spectrum(
        measured, style="transmittance", max_absorbance=_finite(metadata.get("max_absorbance"), 1.0),
    )
    transmission_path = write_spectrum_csv(
        run_dir / "spectrum_direct_local_dft_transmission.csv", grid, transmission, column,
    )
    coverage = coordination_class_coverage(
        item for item in ledger if item.get("frequency_source") != "orca_harmonic"
    )
    valid = [
        item for item in ledger
        if item.get("frequency_source") != "orca_harmonic"
        and item.get("validation_status") == "validated"
    ]
    expected_modes = (
        int(resolved.expected_valid_local_modes)
        if resolved.expected_valid_local_modes is not None else
        sum(len(item.get("local_stretch_bonds") or []) for item in conformers)
    )
    gates = {
        "recorded_population_coverage_complete": {
            "passed": provenance["population_accounting"]["complete_recorded_coverage"],
            "represented_fraction": provenance["population_accounting"]["represented_fraction"],
        },
        "mode_replacement_verified": {
            "passed": (provenance.get("mode_replacement") or {}).get("status") == "accepted",
        },
        "native_local_modes_source_bound": {"passed": False},
        "experimental_conditions_compatible": {
            "passed": False,
            "prediction_vs_reference": condition_compatibility(predicted_condition, reference_condition or {}),
            "baseline_vs_reference": condition_compatibility(baseline_condition or {}, reference_condition or {}),
        },
        "all_expected_local_modes_step_validated": {
            "passed": len(valid) == expected_modes,
            "valid": len(valid), "expected": expected_modes,
        },
        "no_xtb_frequency_correction_in_oh_region": {
            "passed": not any("xtb" in str(item.get("frequency_source", "")).lower() for item in valid),
        },
        "minimum_three_valid_environments_per_coordination_class": {
            "passed": bool(coverage) and all(
                item["valid_independent_environments"] >= resolved.minimum_valid_environments_per_class
                for item in coverage.values()
            ),
            "minimum": resolved.minimum_valid_environments_per_class,
        },
    }
    source_gate = gates["native_local_modes_source_bound"]
    for conformer in conformers:
        try:
            output = Path(conformer["frequency_output"])
            local = Path(conformer.get("local_mode_output") or output.parent / "local-mode-finite-differences" / "local-modes.json")
            _verify_direct_local_modes(local, json.loads(local.read_text()), Path(conformer["optimized_xyz"]),
                                       conformer.get("local_stretch_bonds") or [])
        except (OSError, KeyError, TypeError, ValueError, IndexError, RuntimeError) as error:
            source_gate["failure"] = str(error)
            break
    else:
        source_gate["passed"] = bool(conformers)
    condition_gate = gates["experimental_conditions_compatible"]
    condition_gate["passed"] = all(
        condition_gate[key]["quantitative_comparison_allowed"]
        for key in ("prediction_vs_reference", "baseline_vs_reference")
    )
    metrics = {
        "direct_local_dft": {
            "oh_region": spectrum_band_metrics(
                grid, intrinsic, resolved.oh_region_min_cm_1, resolved.oh_region_max_cm_1,
            ),
            "fingerprint_region": spectrum_band_metrics(grid, intrinsic, 400.0, 1800.0),
        }
    }
    comparison_rows = {
        "wavenumber_cm-1": grid, "direct_local_dft_intrinsic": intrinsic,
        "direct_local_dft_transmittance_percent": transmission,
    }
    if baseline_spectrum_csv and Path(baseline_spectrum_csv).is_file():
        base_x, base_y = _read_spectrum(Path(baseline_spectrum_csv))
        baseline = np.interp(grid, base_x, base_y)
        comparison_rows["baseline_input"] = baseline
        metrics["baseline"] = {
            "oh_region": spectrum_band_metrics(grid, baseline, resolved.oh_region_min_cm_1, resolved.oh_region_max_cm_1),
            "fingerprint_region": spectrum_band_metrics(grid, baseline, 400.0, 1800.0),
        }
    if nist_reference_csv and Path(nist_reference_csv).is_file():
        ref_x, ref_transmission = _read_spectrum(Path(nist_reference_csv))
        reference_transmission = np.interp(grid, ref_x, ref_transmission)
        reference_absorbance = _absorbance_from_transmittance_percent(reference_transmission)
        direct_absorbance = _absorbance_from_transmittance_percent(transmission)
        comparison_rows["nist_transmittance_percent"] = reference_transmission
        comparison_rows["nist_absorbance"] = reference_absorbance
        comparison_rows["direct_local_dft_absorbance"] = direct_absorbance
        nist_oh = spectrum_band_metrics(grid, reference_absorbance, resolved.oh_region_min_cm_1, resolved.oh_region_max_cm_1)
        direct_oh = spectrum_band_metrics(grid, direct_absorbance, resolved.oh_region_min_cm_1, resolved.oh_region_max_cm_1)
        direct_center = direct_oh["center_cm-1"]
        direct_error = abs(direct_center - nist_oh["center_cm-1"]) if direct_center and nist_oh["center_cm-1"] else None
        baseline_error = None
        baseline_shape = None
        if "baseline" in metrics:
            baseline_absorbance = _absorbance_from_transmittance_percent(baseline)
            comparison_rows["baseline_absorbance"] = baseline_absorbance
            baseline_center = spectrum_band_metrics(grid, baseline_absorbance, resolved.oh_region_min_cm_1, resolved.oh_region_max_cm_1)["center_cm-1"]
            baseline_error = abs(baseline_center - nist_oh["center_cm-1"]) if baseline_center and nist_oh["center_cm-1"] else None
            baseline_shape = _regional_shape_metrics(grid, baseline_absorbance, reference_absorbance, 400.0, 1800.0)
        direct_shape = _regional_shape_metrics(grid, direct_absorbance, reference_absorbance, 400.0, 1800.0)
        metrics["nist_comparison"] = {
            "reference_oh": nist_oh,
            "direct_oh": direct_oh,
            "direct_oh_center_error_cm-1": direct_error,
            "baseline_oh_center_error_cm-1": baseline_error,
            "direct_fingerprint": direct_shape,
            "baseline_fingerprint": baseline_shape,
            "comparison_basis": "relative_display_shape_only",
            "absolute_intensity_validated": False,
            "conditions": condition_gate,
        }
        center_evaluated = condition_gate["passed"] and direct_error is not None and baseline_error is not None
        gates["nist_oh_center_improves"] = {
            "passed": center_evaluated and direct_error < baseline_error,
            "status": "evaluated" if center_evaluated else "not_evaluated_incomparable_envelope",
        }
        gates["fingerprint_not_materially_degraded"] = {
            "passed": direct_shape["correlation"] is not None and baseline_shape is not None
            and baseline_shape["correlation"] is not None
            and direct_shape["correlation"] >= baseline_shape["correlation"] - resolved.material_fingerprint_degradation
            and direct_shape["normalized_rmse"] <= baseline_shape["normalized_rmse"] * 1.05,
            "maximum_allowed_correlation_loss": resolved.material_fingerprint_degradation,
            "maximum_allowed_normalized_rmse_increase_fraction": 0.05,
        }
    else:
        gates["nist_oh_center_improves"] = {"passed": False, "status": "not_evaluated_missing_reference"}
        gates["fingerprint_not_materially_degraded"] = {"passed": False, "status": "not_evaluated_missing_reference"}

    comparison_path = run_dir / "spectrum_direct_local_dft_comparison.csv"
    with comparison_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        keys = list(comparison_rows)
        writer.writerow(keys)
        writer.writerows(zip(*(comparison_rows[key] for key in keys)))
    metrics_path = run_dir / "direct-local-dft-nist-regional-metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n")
    passed = bool(gates) and all(item["passed"] for item in gates.values())
    report = {
        "schema_version": DIRECT_LOCAL_DFT_SCHEMA_VERSION,
        "kind": "direct_local_dft_ensemble",
        "status": "accepted" if passed else "failed_closed",
        "promotion_to_adaptive_acquisition": passed,
        "configuration": asdict(resolved),
        "provenance": provenance,
        "coordination_classes": coverage,
        "modes": ledger,
        "acceptance_gates": gates,
        "artifacts": {
            "intrinsic_spectrum": str(intrinsic_path),
            "transmission_spectrum": str(transmission_path),
            "comparison_spectrum": str(comparison_path),
            "nist_regional_metrics": str(metrics_path),
        },
    }
    if not _replay:
        sources = {}
        def bind(path):
            path = Path(path).resolve()
            if path.is_file():
                sources[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
        for path in (metadata_path, condition_path, nist_reference_csv, baseline_spectrum_csv):
            if path is not None:
                bind(path)
        for conformer in conformers:
            for key in ("optimized_xyz", "frequency_output", "local_mode_output"):
                if conformer.get(key):
                    bind(conformer[key])
            if conformer.get("frequency_output"):
                output = Path(conformer["frequency_output"])
                bind(output.with_suffix(".hess"))
                local = Path(conformer.get("local_mode_output") or output.parent / "local-mode-finite-differences" / "local-modes.json")
                bind(local)
                if local.is_file():
                    try:
                        for receipt in _direct_mode_receipts(local.resolve(), json.loads(local.read_text())):
                            bind(receipt)
                            for path in json.loads(receipt.read_text()).get("artifact_hashes") or {}:
                                bind(path)
                    except (OSError, TypeError, ValueError, KeyError):
                        # Retain the diagnostic report. Independent replay will
                        # refuse any incomplete or invalid native source chain.
                        pass
        bundle = {"schema_version": 1, "conformers": conformers, "configuration": asdict(resolved),
                  "reference_csv": str(Path(nist_reference_csv).resolve()) if nist_reference_csv else None,
                  "baseline_csv": str(Path(baseline_spectrum_csv).resolve()) if baseline_spectrum_csv else None,
                  "reference_condition": reference_condition, "baseline_condition": baseline_condition,
                  "metadata": metadata, "prediction_condition": predicted_condition, "sources": sources}
        encoded = json.dumps(bundle, sort_keys=True, allow_nan=False, default=str).encode()
        digest = hashlib.sha256(encoded).hexdigest()
        evidence_path = run_dir / f"direct-inputs-{digest}.json"
        evidence_path.write_bytes(encoded)
        report["evidence"] = {"path": str(evidence_path.resolve()), "sha256": digest}
    artifact = run_dir / "direct-local-dft-ensemble.json"
    artifact.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    report["artifact"] = str(artifact)
    return report


def replay_direct_local_dft_report(report: dict) -> dict:
    """Recompute acceptance from frozen sources without running chemistry."""
    try:
        descriptor = report["evidence"]
        path = Path(descriptor["path"])
        if hashlib.sha256(path.read_bytes()).hexdigest() != descriptor["sha256"]:
            raise ValueError("Direct input bundle hash changed")
        bundle = json.loads(path.read_text())
        if bundle["schema_version"] != 1 or not bundle["sources"]:
            raise ValueError("Missing source-bound direct evidence")
        for source, digest in bundle["sources"].items():
            if hashlib.sha256(Path(source).read_bytes()).hexdigest() != digest:
                raise ValueError(f"Direct source hash changed: {source}")
        for conformer in bundle["conformers"]:
            output = Path(conformer["frequency_output"])
            local = Path(conformer.get("local_mode_output") or output.parent / "local-mode-finite-differences" / "local-modes.json").resolve()
            if str(local) not in bundle["sources"]:
                raise ValueError("Unbound local-mode artifact")
            hashes = _verify_direct_local_modes(
                local, json.loads(local.read_text()), Path(conformer["optimized_xyz"]),
                conformer.get("local_stretch_bonds") or [],
            )
            if any(bundle["sources"].get(p) != digest for p, digest in hashes.items()):
                raise ValueError("Native FD sources missing from direct bundle")
        with tempfile.TemporaryDirectory(prefix="storca-direct-replay-") as temporary:
            folder = Path(temporary)
            (folder / "metadata.json").write_text(json.dumps(bundle["metadata"]))
            (folder / "experimental-condition.json").write_text(json.dumps(bundle["prediction_condition"]))
            replay = write_direct_local_dft_artifacts(
                folder, bundle["conformers"], config=DirectLocalDFTConfig(**bundle["configuration"]),
                nist_reference_csv=Path(bundle["reference_csv"]) if bundle["reference_csv"] else None,
                baseline_spectrum_csv=Path(bundle["baseline_csv"]) if bundle["baseline_csv"] else None,
                reference_condition=bundle["reference_condition"], baseline_condition=bundle["baseline_condition"],
                _replay=True)
        return {"verification_status": "verified", "status": replay["status"],
                "acceptance_gates": replay["acceptance_gates"], "claim_scope": "relative_display_shape_only"}
    except (OSError, ValueError, KeyError, TypeError, IndexError, RuntimeError) as error:
        return {"verification_status": "failed_closed", "status": "failed_closed",
                "acceptance_gates": {}, "failure": str(error)}
