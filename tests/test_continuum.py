"""Inspect native inputs and reuse boundaries without launching ORCA."""

import json
from typer.testing import CliRunner

from src.inputgen import create_orca_input
from storca.cli import app
from storca.spectrum import _calculation_contract


def test_continuum_reaches_both_molecular_jobs_and_changes_reuse(tmp_path):
    runner = CliRunner()
    args = ["spectrum", "--smiles", "CCO", "--cpcm", "water",
            "--dry-run", "--output-dir", str(tmp_path)]
    result = runner.invoke(app, args)
    assert result.exit_code == 0, result.output
    plan = json.loads(next(tmp_path.rglob("spectrum-plan.json")).read_text())
    assert plan["phase"] == "solution" and plan["maximum_cluster_jobs"] == 0
    assert plan["experimental_condition_details"]["solvent"] == "water"
    keywords = plan["harmonic_method_profile"]["orca_keywords"]
    xyz = tmp_path / "test.xyz"
    xyz.write_text("2\n\nH 0 0 0\nH 0 0 .74\n")
    for job in ("Opt", "Freq"):
        path = create_orca_input(xyz, 0, 1, label=job, method_keywords=keywords, **{job.lower(): True})
        header = path.read_text().splitlines()[0].split()
        assert job in header and "CPCM(WATER)" in header
    def contract(method):
        return _calculation_contract(xyz.read_text(), charge=0, multiplicity=1, method_keywords=method)
    assert contract(keywords) != contract([k for k in keywords if not k.startswith("CPCM")])
    for flag, value in (("--phase", "gas"), ("--solvent", "ethanol")):
        assert runner.invoke(app, [*args, flag, value]).exit_code != 0
