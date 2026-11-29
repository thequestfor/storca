import json
from pathlib import Path

from typer.testing import CliRunner

from storca.cli import app


def test_portable_cli_workflow(tmp_path, monkeypatch):
    example = Path(__file__).resolve().parents[1] / "examples" / "ir-check" / "manifest.json"
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("STORCA_ORCA_BIN", str(tmp_path / "missing-orca"))
    monkeypatch.setenv("STORCA_XTB_BIN", str(tmp_path / "missing-xtb"))
    runner = CliRunner()

    doctor = runner.invoke(app, ["doctor"])
    assert doctor.exit_code == 0, doctor.output
    assert "Optional ORCA" in doctor.output and "Optional xTB" in doctor.output

    molecule = runner.invoke(app, ["molecule", "CCO", "--output", "ethanol"])
    assert molecule.exit_code == 0, molecule.output
    report = json.loads(Path("ethanol/molecule.json").read_text())
    assert report["description"]["formula"] == "C2H6O"
    assert report["lookup"]["status"] == "not_requested"

    comparison = runner.invoke(app, ["ir-check", str(example), "--output", "comparison.json"])
    assert comparison.exit_code == 0, comparison.output
    envelopes = json.loads(Path("comparison.json").read_text())["envelopes"]
    assert [row["comparison"]["status"] for row in envelopes] == [
        "conflicts", "supports", "unassessable",
    ]

    plan = runner.invoke(app, ["spectrum", "--smiles", "CCO", "--dry-run"])
    assert plan.exit_code == 0, plan.output
    assert len(list(Path("runs").glob("*/spectrum-plan.json"))) == 1
