"""Promotion controller for direct, adaptive, and bulk-liquid spectroscopy."""

from __future__ import annotations

import json
from pathlib import Path


def evaluate_spectroscopy_gate_sequence(run_dir: Path) -> dict:
    """Read retained artifacts and authorize at most the next expensive stage."""
    run_dir = Path(run_dir)
    direct_path = run_dir / "direct-local-dft-ensemble.json"
    adaptive_path = run_dir / "local-mode-acquisition.json"
    bulk_path = run_dir / "bulk-embedding-acceptance.json"
    direct = json.loads(direct_path.read_text()) if direct_path.is_file() else None
    adaptive = json.loads(adaptive_path.read_text()) if adaptive_path.is_file() else None
    bulk = json.loads(bulk_path.read_text()) if bulk_path.is_file() else None
    if direct is not None:
        from .direct_local_dft import replay_direct_local_dft_report
        direct = replay_direct_local_dft_report(direct)

    if direct is None:
        state, authorized, reason = "direct_local_dft_required", "direct_local_dft", "no_direct_local_dft_artifact"
    elif direct.get("status") != "accepted":
        # A failed accuracy gate justifies a small bulk prototype, while a
        # missing validation/coverage gate authorizes no extra expense.
        gates = direct.get("acceptance_gates") or {}
        accuracy = gates.get("nist_oh_center_improves", {})
        prerequisites = (
            "native_local_modes_source_bound", "recorded_population_coverage_complete",
            "mode_replacement_verified", "experimental_conditions_compatible",
            "all_expected_local_modes_step_validated", "no_xtb_frequency_correction_in_oh_region",
            "minimum_three_valid_environments_per_coordination_class",
        )
        poor_accuracy = accuracy.get("status") == "evaluated" and accuracy.get("passed") is False
        if poor_accuracy and all(gates.get(key, {}).get("passed") is True for key in prerequisites):
            state, authorized, reason = "direct_accuracy_not_improved", "bulk_prototype", "direct_cluster_model_did_not_improve_oh_accuracy"
        else:
            state, authorized, reason = "direct_gate_failed_closed", None, "direct_validation_or_coverage_incomplete"
    elif adaptive is None:
        state, authorized, reason = "adaptive_expansion_justified", "adaptive_local_mode_acquisition", "direct_oh_accuracy_improved"
    else:
        # The callback-based adaptive receipt stores spectra and conclusions
        # without a native source chain. It can inform research review, but
        # cannot establish either convergence or eligibility for more compute.
        state, authorized, reason = "adaptive_evidence_unverified", None, "adaptive_native_evidence_not_replayable"
    if bulk is not None:
        from .bulk_embedding import BulkEmbeddingConfig, evaluate_bulk_embedding_acceptance
        # The stored status is not a certificate. Replay its bound evidence;
        # legacy summaries lacking evidence remain diagnostic-only.
        replay = evaluate_bulk_embedding_acceptance([
            {"seed": row.get("seed"), "evidence": row.get("evidence_manifest", {})}
            for row in (bulk.get("seed_reports") or [])
        ], config=BulkEmbeddingConfig(**(bulk.get("configuration") or {})))
        if replay.get("status") == "accepted":
            state, authorized, reason = "bulk_embedding_accepted", None, "independent_seed_and_heldout_gates_passed"
        else:
            state, authorized, reason = "bulk_embedding_failed_closed", None, "bulk_validation_or_heldout_gain_incomplete"
    report = {
        "schema_version": 1, "kind": "gated_spectroscopy_implementation_sequence",
        "state": state, "authorized_next_expensive_stage": authorized,
        "reason": reason,
        "artifacts": {"direct": str(direct_path), "adaptive": str(adaptive_path), "bulk": str(bulk_path)},
    }
    path = run_dir / "spectroscopy-gate-sequence.json"
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    report["artifact"] = str(path)
    return report
