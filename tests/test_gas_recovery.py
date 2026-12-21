"""Exercise the real runner and readers with an explicitly synthetic force field.

A Python process writes fixture files. No external chemistry program is used.
"""

from __future__ import annotations

import sys
from dataclasses import replace

import numpy as np
import pytest

from storca import gas_native, gas_workflow
from storca.gas_search import identity, plan
from storca.gas_thermo import EH, rrho
from storca.isotope import _solve
from storca.local_mode_fd import ANGSTROM_PER_BOHR
from storca.spectroscopy_runtime import SpectroscopyRuntime


def test_native_frame_and_input_footer_do_not_mask_geometry_or_deck_changes():
    deck = ["! r2SCAN-3c TightSCF NoAutoStart Freq", "* xyz 0 1", "O 0 0 0", "*"]
    first = "\n".join(f"| {i + 1}> {line}" for i, line in enumerate(deck[:-1]))
    for last in (
        "|  4> **                         ****END OF INPUT****",
        "|  4> *\n|  5>  \n|  6>    ****END OF INPUT****",
    ):
        echo = first + "\n" + last
        gas_native._check_input_echo(deck, echo)
        for altered in (
            echo.replace("O 0 0 0", "O 1 0 0"),
            echo.replace("TightSCF", "NormalSCF"),
            echo + "\n|  7> %freq end",
        ):
            with pytest.raises(ValueError, match="echo"):
                gas_native._check_input_echo(deck, altered)

    xyz = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0]])
    moved = xyz[:, [2, 0, 1]] + [0.33, -0.64, 0.12]
    assert gas_native._geometry_error(moved, xyz) < 1.0e-12
    for broken in (-moved, moved[[0, 2, 1, 3]], moved + np.diag([0.0002, 0.0, 0.0, 0.0])[:, :3]):
        with pytest.raises(ValueError, match="geometry"):
            gas_native._geometry_error(broken, xyz)


def _frequency(row, symbols, energy):
    def fields(values):
        return " ".join(map(str, values))

    def matrix(a):
        return [fields(range(len(a))), *(f"{i} " + fields(r) for i, r in enumerate(a))]

    n = 3 * len(symbols)
    # The Hessian can use a different origin than the optimization XYZ.
    x = (np.array(row["xyz"]) - [0.32846444, 0.03599383, -0.24784785]) / ANGSTROM_PER_BOHR
    masses = np.array([16.0 if a == "O" else 1.0 for a in symbols])
    # Positive, nondegenerate toy spring constants, no experimental inputs.
    h = np.diag(np.linspace(0.005, 0.08, n))
    dip = np.arange(n * 3).reshape(n, 3) * 0.0001
    modes, intensities = _solve(symbols, x, masses, h, dip)
    nu = [0.0] * 6 + list(modes.frequencies_cm_1)
    vec = np.zeros((n, n))
    vec[:, 6:] = modes.vectors.reshape(n - 6, n).T
    data = [
        "$atoms",
        str(len(x)),
        *(f"{a} {m} " + fields(r) for a, m, r in zip(symbols, masses, x)),
        "$frequency_scale_factor",
        "1",
        "$hessian",
        str(n),
        *matrix(h),
        "$dipole_derivatives",
        str(n),
        *map(fields, dip),
        "$ir_spectrum",
        str(n),
        *(f"{v} 0 {s}" for v, s in zip(nu, [0.0] * 6 + list(intensities))),
        "$vibrational_frequencies",
        str(n),
        *(f"{i} {v}" for i, v in enumerate(nu)),
        "$normal_modes",
        f"{n} {n}",
        *matrix(vec),
        "$end",
    ]
    thermo = rrho(
        dict(row, masses_u=masses, energy_Eh=energy, symmetry=1, lines=[{"cm_1": v} for v in nu[6:]]),
        298.0,
    )
    lines = [
        "VIBRATIONAL FREQUENCIES",
        *(f"{i}: {v:.6f}" for i, v in enumerate(nu)),
        "NORMAL MODES",
        "Temperature ... 298.00 K",
        "Pressure ... 1.00 atm",
        "Quasi RRHO ... False",
        *(f"freq. {v:.2f}  E(vib)   ...    0.01" for v in nu[6:]),
        "Symmetry Number: 1",
        f"Total Enthalpy ... {thermo['H_kJ_mol'] / EH} Eh",
        "GIBBS FREE ENERGY",
        f"Total enthalpy ... {thermo['H_kJ_mol'] / EH} Eh",
        f"Final Gibbs free energy ... {thermo['G_kJ_mol'] / EH} Eh",
        f"Zero point energy ... {thermo['H_corrections_kJ_mol']['zpe'] / EH} Eh",
    ]
    return "\n".join(lines), "\n".join(data)


def test_native_rrho_excludes_only_projected_zeros():
    text = "|  8>   CutOffFreq 1.0\nQuasi RRHO ... False\nfreq. 85.42 E(vib) ... 0.48"
    internal = np.array([85.421])
    gas_native._thermal_modes(text, internal)
    for bad in (
        text.replace("1.0", "0.0"),
        text + "\nCut-Off Frequency ... 35.00 cm^-1",
        text + "\nfreq. 0.00 E(vib) ... nan",
        text.replace("0.48", "nan"),
        text.replace("85.42", "33.33"),
        text.split("freq.")[0],
    ):
        with pytest.raises(ValueError):
            gas_native._thermal_modes(bad, internal)
    with pytest.raises(gas_native.Rejected, match="cutoff"):
        gas_native._thermal_modes(text, np.array([0.9, 85.421]))


def _simulate(monkeypatch, tmp_path, *, unbound=False, zero_exit=False, two_dimers=False):
    search = plan("O")
    count = 3 if two_dimers else 2
    search["candidates"] = search["candidates"][:count]
    monkeypatch.setattr(gas_workflow, "plan", lambda _: search)
    # CI may have less space and memory. These settings only apply to this toy process.
    budget = replace(gas_native.BUDGET, initial_free_bytes=1, minimum_free_bytes=1)
    for module in (gas_workflow, gas_native):
        monkeypatch.setattr(module, "BUDGET", budget)
        monkeypatch.setattr(module, "GUARDS", {})
    monkeypatch.setattr(gas_native, "find_xtb", lambda: sys.executable)
    monkeypatch.setattr(gas_native, "find_orca", lambda: sys.executable)
    real = SpectroscopyRuntime.run

    def simulate(self, command, **kwargs):
        folder = kwargs["cwd"]
        key = folder.parents[1].name
        row = next(r for r in search["candidates"] if r["id"] == key)
        native = kwargs["kind"]
        product = (folder / "seed.xyz").read_text()
        size = row["size"]
        energy = -76.0 * size + (0 if size == 1 else 0.01 if unbound else -0.02)
        status = 0
        if native == "xtb":
            text = (
                f"GEOMETRY OPTIMIZATION CONVERGED\nTOTAL ENERGY {energy} Eh\nnormal termination of xtb"
            )
        else:
            deck = (folder / "job.inp").read_text().splitlines()
            text = "\n".join(f"| {i + 1}> {line}" for i, line in enumerate(deck))
            text += f"\nTotal Charge Charge .... 0\nMultiplicity Mult .... 1\nSCF CONVERGED AFTER 8 CYCLES\nFINAL SINGLE POINT ENERGY {energy}\n"
            if native == "freq":
                lines, product = _frequency(row, search["symbols"] * size, energy)
                text += lines
            else:
                text += "THE OPTIMIZATION HAS CONVERGED"
            text += "\nORCA TERMINATED NORMALLY"
            if not (unbound or two_dimers) and (key, native, folder.name) == ("D1", "opt", "attempt-1"):
                if zero_exit:
                    text = text.replace(
                        "ORCA TERMINATED NORMALLY", "ORCA finished by error termination in PROPERTIES"
                    )
                else:
                    status = 3
        # The actual watchdog, sidecar hashing, ledger and job state are exercised.
        code = f"from pathlib import Path; Path({gas_native.PRODUCT[native]!r}).write_text({product!r}); print({text!r}); raise SystemExit({status})"
        return real(self, [sys.executable, "-c", code], **kwargs)

    monkeypatch.setattr(SpectroscopyRuntime, "run", simulate)
    return tmp_path / "gas"


def test_last_frequency_slot_is_used_before_optimizing_a_second_dimer(tmp_path, monkeypatch):
    root = _simulate(monkeypatch, tmp_path, two_dimers=True)
    monkeypatch.setitem(gas_native.KIND_CAPS, "freq", 2)
    report, _ = gas_workflow.run_study("O", root, compute=True)
    first, second = report["allocation"]["dimer"]["selected"]
    assert [r["id"] for r in report["minima"]] == ["M1", first]
    assert not (root / "jobs" / second / "opt").exists()
    assert report["rejections"][-1]["id"] == second
    assert "frequency budget" in report["rejections"][-1]["reason"]
    before = (root / "ledger.json").read_bytes()
    resumed, _ = gas_workflow.run_study("O", root, resume=True, compute=True)
    assert before == (root / "ledger.json").read_bytes()
    assert resumed["series"] == report["series"]
    assert len(resumed["spending"]["reused_attempts"]) == 7


@pytest.mark.parametrize("zero_exit", [False, True])
def test_recover_without_refunding_or_using_changed_evidence(tmp_path, monkeypatch, zero_exit):
    root = _simulate(monkeypatch, tmp_path, zero_exit=zero_exit)
    gas_workflow.run_study("O", root, pressures=[0.01, 0.1], width=5.0, temperatures=[298.0, 320.0])
    with pytest.raises(RuntimeError, match="exit code"):
        gas_workflow.run_study("O", root, resume=True, compute=True)
    with pytest.raises(RuntimeError, match="incomplete"):
        gas_workflow.run_study("O", root, resume=True)
    if zero_exit:
        failed = root / "jobs" / "D1" / "opt" / "attempt-1" / "run.out"
        saved = failed.read_bytes()
        failed.write_bytes(saved + b"changed")
        with pytest.raises(RuntimeError, match="no longer matches"):
            gas_workflow.run_study("O", root, resume=True, compute=True)
        failed.write_bytes(saved)
    report, path = gas_workflow.run_study("O", root, resume=True, compute=True)
    assert report["status"] == "conditional_estimate"
    assert report["spending"]["failed_attempts"] == [5]
    assert report["spending"]["orca_error_termination_with_zero_exit"] == ([5] if zero_exit else [])
    assert report["spending"]["invocations"] == 7 and report["spending"]["reused_attempts"] == [
        1,
        2,
        3,
        4,
    ]
    assert len(report["minima"]) == 2
    for line in report["minima"][1]["lines"]:
        assert len(line["fragments"]) == 2
        assert sum(f["internal_projection"] for f in line["fragments"]) <= 1.000001
    assert len(report["scenario"]["traces"]) == 4
    for artifact in (
        "association.png",
        "association.pdf",
        "sticks.csv",
        "populations.csv",
        "D1.xyz",
        "scenario-004.csv",
    ):
        assert (path / artifact).stat().st_size > 0
    before = (root / "ledger.json").read_bytes()
    after, _ = gas_workflow.run_study("O", root, resume=True, temperatures=[340.0], loadings=[0.01])
    assert after["series"][0]["thermochemistry"]["temperature_K"] == 340
    assert after["minima"][0]["audit"]["temperature_K"] == 298
    assert (root / "ledger.json").read_bytes() == before
    folder = root / "jobs" / "M1" / "freq" / "attempt-1"
    out, product = folder / "run.out", folder / "job.hess"
    original = out.read_text()
    args = (out, product, identity("O")[1], report["minima"][0], 298.0)
    for a, b, pattern in [
        ("298.00 K", "310.00 K", "conditions"),
        ("1.00 atm", "0.1 atm", "conditions"),
        ("TightSCF", "NormalSCF", "echo"),
        ("6: ", "6: -", "Nonpositive"),
        ("TERMINATED NORMALLY", "failed", "termination"),
    ]:
        out.write_text(original.replace(a, b))
        with pytest.raises(ValueError, match=pattern):
            gas_native.frequency_result(*args)
    out.write_text(original)
    product.write_text(product.read_text().split("$normal_modes")[0])
    with pytest.raises(ValueError, match="normal_modes"):
        gas_native.frequency_result(*args)
    with pytest.raises(RuntimeError, match="no longer matches"):
        gas_workflow.run_study("O", root, resume=True, compute=True)
    assert (root / "ledger.json").read_bytes() == before
    (root / "manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="changed"):
        gas_workflow.run_study("O", root, resume=True, compute=True)


def test_unbound_is_unresolved_and_saves_a_frequency(tmp_path, monkeypatch):
    root = _simulate(monkeypatch, tmp_path, unbound=True)
    report, path = gas_workflow.run_study("O", root, compute=True)
    assert report["status"] == "insufficient_evidence" and "series" not in report
    assert report["rejections"][-1]["stage"] == "binding"
    assert report["spending"]["invocations"] == 5
    assert not (path / "populations.csv").exists()
