"""Analytic and geometric controls. These tests never invoke a chemistry executable."""

from __future__ import annotations

import json
import math

import numpy as np
import pytest
from typer.testing import CliRunner

from storca.association import TORR_PA, R, molecular_ratio
from storca.cli import app
from storca.gas_decisions import select
from storca.gas_search import (
    _maps,
    _motions,
    duplicate,
    identity,
    plan,
    symmetry,
    validate,
)
from storca.gas_study import mirror_coverage, series
from storca.gas_thermo import EH, P0, ensemble, population, rrho


def test_automatic_discovery_is_independent_of_reference_files(tmp_path, monkeypatch):
    from storca import association

    monkeypatch.setattr(association, "DEFAULT_MODEL", tmp_path / "absent")
    for smiles in ("OC(C)=O", "O=CO"):
        target = tmp_path / smiles
        result = CliRunner().invoke(app, ["predict", smiles, "--plan", "--output", str(target)])
        assert result.exit_code == 0, result.output
        search = json.loads((target / "manifest.json").read_text())["search"]
        assert search["trials"] <= 512 and not (target / "ledger.json").exists()
        dimers = [c for c in search["candidates"] if c["size"] == 2]
        assert len(dimers) <= 8 and dimers[0]["motif"] == "reciprocal"
        assert len(dimers[0]["contacts"]) == 2
        assert len({tuple(d["parents"]) for d in dimers}) >= 2
        assert (target / "seeds" / "D1.xyz").is_file()
        assert CliRunner().invoke(app, ["predict", "CO", "--resume", str(target)]).exit_code
        assert CliRunner().invoke(app, ["predict", smiles, "--resume", str(target)]).exit_code
    assert any(r["motif"] == "directed" for r in plan("CO")["candidates"])
    assert {r["size"] for r in plan("CCO")["candidates"]} == {1, 2}
    assert {r["motif"] for r in plan("CC")["candidates"]} == {"monomer", "other contact"}


def test_unsupported_chemistry_does_not_trigger_fallback(tmp_path):
    for sm in ("[OH]", "C[NH3+]", "CO.CO", "CC(O)Cl", "O=C=O", "[2H]O"):
        with pytest.raises(ValueError):
            plan(sm)
    for flags in [
        ["--phase", "liquid"],
        ["--pressure-torr", "1", "--loading-mM", "1"],
        ["--model", "literature.json"],
        ["--temperature", "nan"],
    ]:
        result = CliRunner().invoke(
            app, ["predict", "CC(=O)O", "--plan", "--output", str(tmp_path), *flags]
        )
        assert result.exit_code and not (tmp_path / "manifest.json").exists()


def test_identical_fragments_proper_rotations_and_stereochemistry():
    _, mol = identity("O")
    water = np.array([[0, 0, 0], [0.76, 0.59, 0], [-0.76, 0.59, 0]])
    assert symmetry(mol, water) == 2
    x = np.vstack((water, water * np.array([-1, -1, 1]) + [2.9, 0, 0]))
    # A C2 operation swaps the two fragments. Count neither a second copy nor an extra 2!.
    assert symmetry(mol, x) == 2
    reordered = x[[3, 5, 4, 0, 1, 2]] @ np.diag([-1, 1, -1]) + [2, 3, 4]
    assert duplicate(reordered, [{"xyz": x, "id": "D"}], _motions(_maps(mol), 2)) == "D"
    for changed in (np.vstack((water, water + 10)), np.vstack((water, water)), x.copy()):
        if np.array_equal(changed, x):
            changed[1] = changed[3] + [0.98, 0, 0]
        with pytest.raises(ValueError):
            validate(mol, changed, 2)
    sm = "C[C@H](O)Cl"
    _, mol = identity(sm)
    coords = np.array(plan(sm)["candidates"][0]["xyz"])
    validate(mol, coords, 1)
    with pytest.raises(ValueError, match="Stereochemistry"):
        validate(mol, -coords, 1)


def _minima():
    # Synthetic nonlinear rotors. D has two copies of the internal vibrations
    # and six deliberately soft external vibrations. Only one bright mode each.
    xyz = np.array([[0.0, 0.0, 0.0], [0.76, 0.59, 0.0], [-0.76, 0.59, 0.0]])
    m = [16.0, 1.0, 1.0]
    vib = [1500.0, 3200.0, 3500.0]
    rows = []
    for key, size, energy in (("M1", 1, -76.0), ("D1", 2, -152.012)):
        freqs = vib if size == 1 else [15.0, 23.0, 34.0, 65.0, 82.0, 155.0] + vib * 2
        lines = [
            {
                "cm_1": nu,
                "km_mol": (1.0 if size == 1 else 50.0) if i == len(freqs) - 1 else 0.0,
                "index": i + 6,
                "character": "O-H stretch",
            }
            for i, nu in enumerate(freqs)
        ]
        rows.append(
            dict(
                id=key,
                size=size,
                energy_Eh=energy,
                masses_u=m * size,
                symmetry=3 - size,
                xyz=(xyz if size == 1 else np.vstack((xyz, xyz + 3))).tolist(),
                lines=lines,
            )
        )
    return rows


def test_reflection_is_a_sensitivity_only_and_never_counts_exchange_twice():
    # Ethanol's two gauche wells reflect into one another. The trans well
    # maps to itself. No fixed convention for the sign of the sampled torsion.
    mol = identity("CCO")[1]
    rows = [r for r in plan("CCO")["candidates"] if r["size"] == 1]
    audit = mirror_coverage(mol, rows)
    assert len(audit["unmatched"]) == len(audit["matches"]) == 1
    (key,) = audit["unmatched"]
    gauche = next(r for r in rows if r["id"] == key)
    image = dict(gauche, id="reflected", xyz=-np.array(gauche["xyz"]))
    complete = mirror_coverage(mol, [*rows, image])
    assert not complete["unmatched"] and complete["matches"][key] == "reflected"
    assert not mirror_coverage(identity("C[C@H](O)Cl")[1], rows)["unmatched"]

    # The reflection of an achiral dimer can include exchanging monomers.
    water = np.array([[0, 0, 0], [0.76, 0.59, 0], [-0.76, 0.59, 0]])
    dimer = np.vstack((water + [0, 0, 1.5], -water - [0, 0, 1.5]))
    self_match = mirror_coverage(identity("O")[1], [dict(id="D", size=2, xyz=dimer)])
    assert self_match["matches"] == {"D": "D"} and not self_match["unmatched"]

    # Independent analytical check for one missing mirror well on the
    # monomer side only. The frozen baseline does not acquire a multiplier.
    m, d = _minima()
    original = series([m, d], [298.0], [0.1])[0]
    stress = series([m, d], [298.0], [0.1], mirrors={"unmatched": ["M1"]})[0]
    assert stress["thermochemistry"] == original["thermochemistry"]
    scenario = stress["scenarios"]["distinct_mirror_wells"]
    assert scenario["delta_ln_K"] == pytest.approx(-math.log(4.0))
    assert scenario["points"][0]["paired"] < original["points"][0]["fraction_of_units_paired"]


def test_ensemble_symmetry_degeneracy_and_pressure_standard():
    m, d = _minima()
    t = 298.0
    single = ensemble([m, d], t)
    double = ensemble([m, dict(m, id="M2"), d], t)
    assert double["K"] == pytest.approx(single["K"] / 4)
    for extra in (dict(d, id="D2"), dict(d, id="D2", energy_Eh=d["energy_Eh"] + R * t / 1000 / EH)):
        ratio = math.exp(-(extra["energy_Eh"] - d["energy_Eh"]) * EH * 1000 / (R * t))
        result = ensemble([m, d, extra], t)
        assert result["K"] == pytest.approx(single["K"] * (1 + ratio))
        assert result["within_species"]["D2"] == pytest.approx(ratio / (1 + ratio))
    assert ensemble([m, dict(d, symmetry=2)], t)["K"] == pytest.approx(single["K"] / 2)
    assert ensemble([m, dict(d, degeneracy=2)], t)["K"] == pytest.approx(single["K"] * 2)
    alt = ensemble([m, d], t, standard_pa=1e5)
    assert alt["K"] / single["K"] == pytest.approx(1e5 / P0)
    assert population(alt, 0.2)["fraction_of_units_paired"] == pytest.approx(
        population(single, 0.2)["fraction_of_units_paired"]
    )
    # -dG/dT is the full entropy at fixed pressure.
    delta = (rrho(m, t - 0.01)["G_kJ_mol"] - rrho(m, t + 0.01)["G_kJ_mol"]) * 50000
    assert delta == pytest.approx(sum(rrho(m, t)["entropy_J_mol_K"].values()), rel=1e-6)
    for invalid in ([m], [m, d, d], [m, dict(d, lines=d["lines"][:-1])]):
        with pytest.raises(ValueError):
            ensemble(invalid, t)
    with pytest.raises(ValueError):
        ensemble([m, d], t, refinement={"M1": -76.0})


def test_log_solver_limits_loading_and_analytic_closure():
    for ln_k in (-2000.0, -250.0, 0.0, 2.0, 50.0, 2000.0):
        th = {"temperature_K": 300.0, "standard_Pa": P0, "ln_K": ln_k}
        point = population(th, 3.0)
        pm, pd = point["partial_pressures_torr"]
        assert pm + pd == pytest.approx(3.0)
        assert point["monomer_equivalents_mmol_L"] == pytest.approx((pm + 2 * pd) * TORR_PA / (300 * R))
        assert population(th, point["monomer_equivalents_mmol_L"], by_loading=True)[
            "pressure_torr"
        ] == pytest.approx(3.0)
        if abs(ln_k) < 300:
            assert pd / pm == pytest.approx(
                molecular_ratio(math.exp(ln_k), 3.0, 760.0), abs=0.0, rel=1e-12
            )
        else:
            assert point["fraction_of_units_paired"] == float(ln_k > 0)
            assert point["numerical_trace_underflow"]


def test_whole_dimer_strength_and_stress_scenarios():
    m, d = _minima()
    blocks = series(
        [m, d, dict(d, id="D2", energy_Eh=d["energy_Eh"] + 0.0004)], [298.0, 340.0], [0.01, 0.1, 1.0]
    )
    assert blocks[0]["thermochemistry"]["K"] != blocks[1]["thermochemistry"]["K"]
    for block in blocks:
        for p in block["points"]:
            cm, cd = p["concentrations_mol_L"]
            assert p["bands"]["O-H stretch"]["integrated_alpha_cm_2"] == pytest.approx(
                [cm * 100, cd * 5000]
            )
            assert p["bands"]["O-H stretch"]["dimer_area_fraction"] > p["fraction_of_units_paired"]
        assert "omit_D1" in block["scenarios"]
        assert (
            block["scenarios"]["soft_entropy_100_cm_1"]["points"][0]["paired"]
            < block["points"][0]["fraction_of_units_paired"]
        )
        assert (
            block["scenarios"]["dimer_intensities_x2"]["points"][0]["paired"]
            == block["points"][0]["fraction_of_units_paired"]
        )


def test_allocation_and_two_model_area_feasibility(tmp_path):
    rows = [
        dict(id=key, energy_Eh=-100 + gap / EH, motif=motif, contacts=[0] * n)
        for key, gap, motif, n in (
            ("A", 0, "other", 0),
            ("B", 1, "other", 0),
            ("C", 2, "directed", 1),
            ("D", 4, "reciprocal", 2),
        )
    ]
    selection = select(rows, 298)
    assert selection["selected"] == ["A", "D"]
    assert selection["energy_only"] == ["A", "B"] and selection["diversity_only"] == ["A", "C"]
    result = CliRunner().invoke(
        app, ["predict", "CC(=O)O", "--area-sd", ".001", "--max-area", "12", "--output", str(tmp_path)]
    )
    assert result.exit_code == 0, result.output
    report = json.loads((tmp_path / "study.json").read_text())
    assert report["design"]["recommended_pair"]["pressures_torr"] == pytest.approx([0.004, 1.5])
    assert report["measurement_design"]["recommended_pair"]["pressures_torr"] == pytest.approx([0.1, 0.3])
