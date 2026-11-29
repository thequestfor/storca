import json

from storca.spectroscopy_gates import evaluate_spectroscopy_gate_sequence


def test_sequence_starts_at_direct_stage(tmp_path):
    report = evaluate_spectroscopy_gate_sequence(tmp_path)
    assert report["authorized_next_expensive_stage"] == "direct_local_dft"


def test_accepted_direct_label_without_sources_cannot_authorize_adaptive(tmp_path):
    (tmp_path / "direct-local-dft-ensemble.json").write_text(json.dumps({
        "status": "accepted", "acceptance_gates": {},
    }))
    report = evaluate_spectroscopy_gate_sequence(tmp_path)
    assert report["authorized_next_expensive_stage"] is None


def test_unconverged_claim_without_verified_direct_evidence_cannot_authorize_bulk(tmp_path):
    (tmp_path / "direct-local-dft-ensemble.json").write_text(json.dumps({"status": "accepted"}))
    (tmp_path / "local-mode-acquisition.json").write_text(json.dumps({
        "convergence": {"summary": {"converged": False, "promotion_to_bulk_embedding": True}},
    }))
    report = evaluate_spectroscopy_gate_sequence(tmp_path)
    assert report["authorized_next_expensive_stage"] is None


def test_failed_bulk_attempt_does_not_reauthorize_itself(tmp_path):
    (tmp_path / "direct-local-dft-ensemble.json").write_text(json.dumps({"status": "accepted"}))
    (tmp_path / "bulk-embedding-acceptance.json").write_text(json.dumps({"status": "failed_closed"}))
    report = evaluate_spectroscopy_gate_sequence(tmp_path)
    assert report["state"] == "bulk_embedding_failed_closed"
    assert report["authorized_next_expensive_stage"] is None


def test_bulk_accepted_status_without_replayable_sources_cannot_promote(tmp_path):
    (tmp_path / "bulk-embedding-acceptance.json").write_text(json.dumps({
        "status": "accepted", "acceptance_gates": {"heldout_gain": True},
    }))
    report = evaluate_spectroscopy_gate_sequence(tmp_path)
    assert report["state"] == "bulk_embedding_failed_closed"


def test_adaptive_summary_alone_cannot_promote_even_after_verified_direct(tmp_path, monkeypatch):
    monkeypatch.setattr("storca.direct_local_dft.replay_direct_local_dft_report",
                        lambda _: {"verification_status": "verified", "status": "accepted"})
    (tmp_path / "direct-local-dft-ensemble.json").write_text("{}")
    (tmp_path / "local-mode-acquisition.json").write_text(json.dumps({
        "convergence": {"summary": {"converged": False, "promotion_to_bulk_embedding": True}},
    }))
    report = evaluate_spectroscopy_gate_sequence(tmp_path)
    assert report["state"] == "adaptive_evidence_unverified"
    assert report["authorized_next_expensive_stage"] is None
