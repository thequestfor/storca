"""Source-bound gas calculations. No external program is invoked by planning or import."""

from __future__ import annotations

import math
import re
import tempfile
from pathlib import Path

import numpy as np

from src.inputgen import create_orca_input, orca_frequency_temperature_input_evidence
from src.orca_runner import find_orca, find_xtb
from src.stability.freq_check import frequency_stability_check

from .gas_search import _maps, symmetry, validate
from .gas_thermo import EH, rrho
from .ir_contracts import sha256_file
from .ir_modes import _alignment_rotation, parse_orca_normal_modes
from .isotope import _parse, _solve
from .local_mode_fd import ANGSTROM_PER_BOHR
from .mode_character import mode_character_fingerprints
from .spectroscopy_runtime import SpectroscopyBudget, SpectroscopyRuntime
from .spectrum import _completed_optimization, _completed_orca_output
from .xtb_sampling import _parse_xtb_energy, _read_xyz, _xyz_text

KIND_CAPS = {"xtb": 10, "opt": 4, "freq": 4}
GIB = 1024**3
# Each system receives half of the paired benchmark allowance. No borrowing.
BUDGET = SpectroscopyBudget(
    maximum_invocations=18,
    maximum_cores=1,
    maximum_memory_bytes=4 * GIB,
    process_seconds=3600,
    total_seconds=7200,
    initial_free_bytes=12 * GIB,
    minimum_free_bytes=8 * GIB,
    allowed_kinds=tuple(KIND_CAPS),
)
GUARDS = dict(available_before=4 * GIB, available_during=3 * GIB // 2, max_swap_growth=GIB // 2)
METHOD = ["r2SCAN-3c", "TightSCF", "NoAutoStart"]
# At zero ORCA 6.1 can treat the six projected zeros as oscillators.
# Check the actual list of thermal modes before admitting any RRHO result.
RRHO_CUTOFF = 1.0
XTB = ["seed.xyz", "--gfn", "2", "--opt", "normal", "--chrg", "0", "--uhf", "0", "--norestart"]
PRODUCT = {"xtb": "xtbopt.xyz", "opt": "job.xyz", "freq": "job.hess"}


class Exhausted(RuntimeError):
    """Per-kind cap has been spent. A failed job cannot be refunded."""


class Rejected(ValueError):
    """A physically inadmissible result, distinct from failure to parse evidence."""


def input_files(symbols, xyz, kind, temperature):
    geometry = _xyz_text(symbols, np.asarray(xyz), "STORCA gas association")
    files = {"seed.xyz": geometry}
    if kind == "xtb":
        return files
    if kind not in ("opt", "freq"):
        raise ValueError("Unsupported gas calculation")
    with tempfile.TemporaryDirectory() as folder:
        seed = Path(folder) / "seed.xyz"
        seed.write_text(geometry)
        inp = create_orca_input(
            seed,
            0,
            1,
            ncores=1,
            opt=kind == "opt",
            freq=kind == "freq",
            method_keywords=METHOD + (["TightOpt"] if kind == "opt" else []),
            thermochemistry_temperature_K=temperature if kind == "freq" else None,
        )
        text = inp.read_text().replace("%pal", "%maxcore 1500\n%pal")
        if kind == "freq":
            text = text.replace("%freq\n", f"%freq\n  QuasiRRHO false\n  CutOffFreq {RRHO_CUTOFF}\n")
            inp.write_text(text)
            orca_frequency_temperature_input_evidence(inp, temperature)
        files["job.inp"] = text
    return files


def _once(text, pattern, label):
    matches = re.findall(pattern, text, flags=re.M | re.I)
    if len(matches) != 1 or not math.isfinite(float(matches[0])):
        raise ValueError(f"Missing or ambiguous native {label}")
    return float(matches[0])


def _field(text, label, unit="Eh"):
    return _once(text, rf"^\s*{label}\s+\.\.\.\s+([-+0-9.Ee]+)\s+{unit}\b", label)


def _check_input_echo(deck, text):
    """Require all input lines, allowing ORCA's two native end-marker layouts."""
    echo = [line.strip() for line in re.findall(r"^\|[ \t]*\d+>[ \t]*([^\n]*)", text, re.M)]
    if echo and echo[-1] == "****END OF INPUT****":
        echo.pop()
        while echo and not echo[-1]:
            echo.pop()
    elif echo and re.fullmatch(r"\*{1,2}\s+\*{4}END OF INPUT\*{4}", echo[-1]):
        # With no trailing newline ORCA can combine the geometry terminator
        # and the footer on the same numbered line, showing a doubled star.
        echo[-1] = "*"
    if echo != [line.strip() for line in deck]:
        raise ValueError("Native input echo mismatch")


def _geometry_error(xyz, original):
    """One frame for the entire complex. Preserve atom indices and handedness."""
    x = np.asarray(xyz, dtype=float)
    y = np.asarray(original, dtype=float)
    if x.shape != y.shape or x.ndim != 2 or x.shape[1] != 3 or not np.isfinite([x, y]).all():
        raise ValueError("Invalid Hessian geometry")
    rotation = _alignment_rotation(x, y)
    delta = (x - x.mean(axis=0)) @ rotation - (y - y.mean(axis=0))
    error = float(np.max(np.linalg.norm(delta, axis=1)))
    if error > 2e-5:
        raise ValueError("Hessian geometry differs from optimization after rigid alignment")
    return error


def _orca(output):
    text = output.read_text(errors="replace")
    if (
        not _completed_orca_output(output)
        or "SCF CONVERGED AFTER" not in text
        or "SCF NOT CONVERGED" in text
        or text.count("ORCA TERMINATED NORMALLY") != 1
    ):
        raise ValueError("Missing unique normal termination and converged SCF")
    # Bind the output to the ORCA deck, including the actual geometry.
    deck = output.with_name("job.inp").read_text().splitlines()
    if not deck or deck[0].split()[1:4] != METHOD:
        raise ValueError("Native electronic method mismatch")
    _check_input_echo(deck, text)
    for name, expected in (("Total Charge", 0), ("Multiplicity", 1)):
        values = re.findall(rf"^\s*{name}\s+\w+\s+\.+\s+([-+0-9]+)\s*$", text, re.M)
        if not values or any(int(v) != expected for v in values):
            raise ValueError(f"Unconfirmed electronic state ({name})")
    return text


def geometry_result(output, product, symbols, mol, size, kind):
    if kind == "opt":
        text = _orca(output)
        if not _completed_optimization(output):
            raise ValueError("ORCA optimization did not converge")
        values = re.findall(r"^\s*FINAL SINGLE POINT ENERGY\s+([-+0-9.Ee]+)\s*$", text, re.M)
        if not values or not math.isfinite(float(values[-1])):
            raise ValueError("Missing final optimization energy")
        energy = float(values[-1])
    else:
        text = output.read_text(errors="replace")
        if not re.search(r"GEOMETRY OPTIMIZATION CONVERGED", text, re.I) or not re.search(
            r"normal termination of xtb", text, re.I
        ):
            raise ValueError("No normal, converged GFN2 optimization")
        energy = _parse_xtb_energy(None, text)
    labels, x = _read_xyz(product)
    if [label.capitalize() for label in labels] != symbols:
        raise ValueError("Native geometry changed atom order")
    try:
        return {"energy_Eh": energy, "xyz": x.tolist(), **validate(mol, x, size)}
    except ValueError as error:
        raise Rejected(str(error)) from error


def _thermal_modes(text, frequencies):
    """ORCA can omit the cutoff summary with QuasiRRHO false. Verify the input and all oscillators."""
    cutoff = _once(text, r"^\|\s*\d+>\s*CutOffFreq\s+(\S+)\s*$", "RRHO cutoff")
    if cutoff != RRHO_CUTOFF or (
        "Cut-Off Frequency" in text and _field(text, "Cut-Off Frequency", "cm") != cutoff
    ):
        raise ValueError("Unverified RRHO cutoff")
    if np.any(frequencies <= cutoff):
        raise Rejected("Internal mode at or below the native thermal cutoff")
    rows = re.findall(r"^\s*freq\.\s+(\S+)\s+E\(vib\)\s+\.\.\.\s+(\S+)", text, re.M)
    values = np.asarray(rows, dtype=float)
    if (
        len(rows) != len(frequencies)
        or not np.isfinite(values).all()
        or not np.allclose(values[:, 0], frequencies, rtol=0, atol=0.02)
    ):
        raise ValueError("Thermal oscillators differ from internal modes")


def frequency_result(output, product, mol, opt, temperature):
    text = _orca(output)
    check = frequency_stability_check(output, imag_tol=0)
    if not check["IsMinimum"]:
        raise Rejected("Nonpositive internal frequency")
    if (
        abs(_field(text, "Temperature", "K") - temperature) > 0.0051
        or _field(text, "Pressure", "atm") != 1
        or not re.search(r"Quasi RRHO\s+\.\.\.\s+False", text, re.I)
    ):
        raise ValueError("Unverified RRHO conditions or standard state")
    energy = _once(text, r"^\s*FINAL SINGLE POINT ENERGY\s+([-+0-9.Ee]+)\s*$", "frequency energy")
    if abs(energy - opt["energy_Eh"]) > 1.0e-5:
        raise ValueError("Electronic energy mismatch at optimized structure")
    # Verify the normal modes, full Cartesian Hessian, intensities and original geometry.
    modes = parse_orca_normal_modes(product)
    try:
        labels, coords, masses, hessian, dipole, ir = _parse(product.read_text().splitlines())
    except (IndexError, StopIteration) as error:
        raise ValueError("Incomplete native Hessian") from error
    xyz = coords * ANGSTROM_PER_BOHR
    expected = tuple(a.GetSymbol() for a in mol.GetAtoms()) * opt["size"]
    if labels != expected:
        raise ValueError("Hessian atom order differs from optimization")
    alignment_error = _geometry_error(xyz, opt["xyz"])
    v = modes.frequencies_cm_1
    if len(v) != len(check["AllFrequencies"]) or len(v) != len(ir):
        raise ValueError("Incomplete normal mode evidence")
    if np.any(v[6:] <= 0):
        raise Rejected("Nonpositive internal frequency")
    _thermal_modes(text, v[6:])
    if (
        np.any(v[:6] != 0.0)
        or np.any(ir[:, 2] < 0)
        or not np.allclose(v, ir[:, 0], rtol=0, atol=0.02)
        or not np.allclose(v, check["AllFrequencies"], rtol=0, atol=0.02)
    ):
        raise ValueError("Inconsistent frequency, projection or intensity evidence")
    replay, strengths = _solve(labels, coords, masses, hessian, dipole)
    if not np.allclose(replay.frequencies_cm_1, v[6:], atol=0.2, rtol=0) or not np.allclose(
        strengths, ir[6:, 2], rtol=0.005, atol=0.1
    ):
        raise ValueError("Cartesian Hessian or dipole replay failed")
    # Confirm mode directions, allowing signs and arbitrary rotations within
    # a near-degenerate block. Frequency agreement alone cannot do this.
    vectors = modes.vectors[6:] * np.sqrt(masses)[None, :, None]
    norms = np.linalg.norm(vectors, axis=(1, 2))
    if np.any(norms < 1e-12):
        raise ValueError("Missing internal displacement vectors")
    q = (vectors / norms[:, None, None]).reshape(len(norms), -1)
    target = (replay.vectors * np.sqrt(masses)[None, :, None]).reshape(len(norms), -1)
    overlap = (q @ target.T) ** 2
    local = abs(v[6:, None] - replay.frequencies_cm_1[None, :]) <= 0.2
    if np.any(np.sum(overlap * local, axis=1) < 0.99) or not np.allclose(
        q @ q.T, np.eye(len(q)), atol=0.001
    ):
        raise ValueError("Normal mode vectors disagree with force constants")
    n = mol.GetNumAtoms()
    bonds = [
        (b.GetBeginAtomIdx() + k * n, b.GetEndAtomIdx() + k * n)
        for k in range(opt["size"])
        for b in mol.GetBonds()
    ]
    # Match by internal-coordinate character, not the nearest experimental peak.
    fp = mode_character_fingerprints(modes, bonds=bonds)
    lines = []
    for j in range(6, len(v)):
        components = fp[j]["components"]
        dominant = components[0] if components else None
        assignment = "mixed"
        if dominant and dominant["participation"] >= 0.2:
            fields = dominant["label"].split(":")
            assignment = fields[0] if dominant["kind"] == "stretch" else ":".join(fields[:2])
        if local[j - 6].sum() > 1:
            assignment = "near-degenerate"
        lines.append(
            {
                "index": j,
                "cm_1": float(v[j]),
                "km_mol": float(ir[j, 2]),
                "character": assignment,
                "components": components,
            }
        )
    try:
        sigma = symmetry(mol, xyz)
    except ValueError as error:
        raise Rejected(str(error)) from error
    row = dict(
        opt,
        xyz=xyz.tolist(),
        energy_Eh=energy,
        multiplicity=1,
        lines=lines,
        masses_u=masses.tolist(),
        symmetry=sigma,
        degeneracy=1,
        _q=q.reshape(len(q), -1, 3),
    )
    native_sigma = _once(text, r"Symmetry Number:\s+(\d+)", "symmetry number")
    native_g = _field(text, "Final Gibbs free energy")
    native_h = _field(text.split("GIBBS FREE ENERGY")[0], "Total Enthalpy")
    # Compare like with like before substituting the geometry-derived symmetry.
    replay = rrho(dict(row, symmetry=int(native_sigma)), temperature)
    errors = {
        "H": replay["H_kJ_mol"] - native_h * EH,
        "G": replay["G_kJ_mol"] - native_g * EH,
        "ZPE": replay["H_corrections_kJ_mol"]["zpe"] - _field(text, "Zero point energy") * EH,
    }
    if max(map(abs, errors.values())) > 0.05:
        raise ValueError(f"RRHO replay differs by over 0.05 kJ/mol ({errors})")
    row["audit"] = {
        "temperature_K": temperature,
        "pressure_atm": 1,
        "native_symmetry": native_sigma,
        "thermal_cutoff_cm_1": RRHO_CUTOFF,
        "internal_modes_counted": len(v) - 6,
        "maximum_aligned_displacement_A": alignment_error,
        "native_G_Eh": native_g,
        "native_H_Eh": native_h,
        "replay_error_kJ_mol": errors,
    }
    return row


def match_fragments(mol, minima):
    """Many-to-one comparison for coupled dimer modes, using both fragment projections."""
    mono = [r for r in minima if r["size"] == 1]
    n = mol.GetNumAtoms()
    maps = _maps(mol)
    for dimer in (r for r in minima if r["size"] == 2):
        for offset in (0, n):
            frag = np.asarray(dimer["xyz"])[offset : offset + n]
            matches = []
            for monomer in mono:
                x = np.array(monomer["xyz"])
                for perm in maps:
                    y = frag[perm]
                    rot = _alignment_rotation(y, x)
                    rms = np.sqrt(
                        np.mean(np.sum(((y - y.mean(0)) @ rot - (x - x.mean(0))) ** 2, axis=1))
                    )
                    matches.append((rms, monomer, perm, rot))
            rms, ref, perm, rot = min(matches, key=lambda s: s[0])
            part = dimer["_q"][:, offset + perm] @ rot
            projection = (part.reshape(len(part), -1) @ ref["_q"].reshape(len(ref["_q"]), -1).T) ** 2
            for line, weights in zip(dimer["lines"], projection):
                j = int(np.argmax(weights))
                reference = ref["lines"][j]
                # Retain low overlaps explicitly, never force a frequency shift.
                resolved = (
                    rms <= 0.3
                    and weights[j] >= 0.2
                    and line["character"] == reference["character"]
                    and line["character"] not in ("mixed", "near-degenerate")
                )
                line.setdefault("fragments", []).append(
                    {
                        "fragment": 1 + offset // n,
                        "reference": ref["id"],
                        "rms_A": float(rms),
                        "permutation": perm.tolist(),
                        "mode": reference["index"],
                        "overlap_squared": float(weights[j]),
                        "internal_projection": float(sum(weights)),
                        "shift_cm_1": line["cm_1"] - reference["cm_1"] if resolved else None,
                    }
                )
        for line in dimer["lines"]:
            if sum(f["internal_projection"] for f in line["fragments"]) < 0.2:
                line["character"] = "primarily intermolecular"


def _orca_aborted(entry):
    """Some ORCA drivers return zero after a module explicitly reports failure."""
    if entry["kind"] == "xtb" or entry["status"] != "process_completed":
        return False
    path = Path(entry["output"])
    text = path.read_text(errors="replace")
    if "ORCA finished by error termination" not in text or "ORCA TERMINATED NORMALLY" in text:
        return False
    # Never turn altered evidence into permission to spend a second invocation.
    hashes = {**entry["input_hashes"], **entry["sidecar_hashes"], str(path): entry["output_sha256"]}
    if any(sha256_file(Path(p)) != digest for p, digest in hashes.items()):
        raise RuntimeError("Native evidence no longer matches aborted attempt")
    return True


class Jobs:
    """Re-read immutable native outputs. Reserve only absent work under a run lock."""

    def __init__(self, root, manifest, progress=print, *, allow_launch=True):
        self.allow_launch = allow_launch
        self.root, self.manifest, self.progress = (root.resolve(), manifest.resolve(), progress)
        self.runtime = SpectroscopyRuntime(
            self.root / "ledger.json", campaign_id=sha256_file(self.manifest), budget=BUDGET
        )
        self.reused = []
        self.aborted = []
        receipts = self.runtime.snapshot()["attempts"]
        accounted = set()
        for number, entry in enumerate(receipts, 1):
            folder = Path(entry["cwd"])
            if (
                entry["number"] != number
                or folder in accounted
                or folder.parents[3] != self.root
                or entry["status"] not in ("failed", "process_completed", "running")
                or entry["kind"] != folder.parent.name
            ):
                raise ValueError("Ledger rows do not identify unique local attempts")
            accounted.add(folder)
            if _orca_aborted(entry):
                self.aborted.append(number)
        for path in (self.root / "jobs").glob("*/*/attempt-*/run.out"):
            if path.parent not in accounted:
                raise ValueError("Unaccounted native output. Inspect ledger before resuming.")

    def run(self, row, kind, symbols, temperature):
        state = self.runtime.snapshot()
        task = self.root / "jobs" / row["id"] / kind
        files = input_files(symbols * row["size"], row["xyz"], kind, temperature)
        previous = [a for a in state["attempts"] if Path(a["cwd"]).parent == task]
        successful = [
            a for a in previous if a["status"] == "process_completed" and a["number"] not in self.aborted
        ]
        if successful:
            (entry,) = successful
            folder = Path(entry["cwd"])
            expected = {
                str(folder / PRODUCT[kind]): entry.get("sidecar_hashes", {}).get(
                    str(folder / PRODUCT[kind])
                )
            }
            expected.update({entry["output"]: entry["output_sha256"], **entry["input_hashes"]})
            if (
                entry["kind"] != kind
                or any(
                    not digest or not Path(path).is_file() or sha256_file(Path(path)) != digest
                    for path, digest in expected.items()
                )
                or any((folder / name).read_text() != data for name, data in files.items())
            ):
                raise RuntimeError(f"Native evidence no longer matches {task}")
            self.reused.append(entry["number"])
            self.progress(f"Reusing {row['id']} {kind} from attempt {entry['number']}")
        else:
            if sum(a["kind"] == kind for a in state["attempts"]) >= KIND_CAPS[kind]:
                raise Exhausted(f"{kind} budget exhausted")
            # Always verify a retained optimization above, even when every
            # frequency slot has since been spent. Gate only new work.
            if kind == "opt" and sum(a["kind"] == "freq" for a in state["attempts"]) >= KIND_CAPS["freq"]:
                raise Exhausted("No frequency budget remains to verify a new geometry")
            if not self.allow_launch:
                raise RuntimeError(
                    f"{row['id']} {kind} incomplete. Re-run with --compute --resume to spend remaining budget."
                )
            self.runtime.require_capacity(1)
            binary = find_xtb() if kind == "xtb" else find_orca()
            folder = task / f"attempt-{1 + len(previous)}"
            folder.mkdir(parents=True, exist_ok=True)
            for name, data in files.items():
                path = folder / name
                if path.exists() and path.read_text() != data:
                    raise RuntimeError("Unaccounted input differs")
                if not path.exists():
                    path.write_text(data)
            if {p.name for p in folder.iterdir()} != set(files):
                raise RuntimeError("Refusing to replace unaccounted native outputs")
            self.progress(
                f"{row['id']} {kind} · attempt {state['invocations_used'] + 1}/{BUDGET.maximum_invocations}"
            )
            entry = self.runtime.run(
                [binary, *(XTB if kind == "xtb" else ["job.inp"])],
                cwd=folder,
                output=folder / "run.out",
                kind=kind,
                ncores=1,
                input_files=[self.manifest, *(folder / name for name in files)],
                sidecars=(folder / PRODUCT[kind],),
                **GUARDS,
            )
            if _orca_aborted(entry):
                self.aborted.append(entry["number"])
                raise RuntimeError(
                    f"ORCA error termination despite exit code zero. Inspect {entry['output']}"
                )
        product = folder / PRODUCT[kind]
        if not product.is_file() or str(product) not in entry.get("sidecar_hashes", {}):
            raise ValueError(f"Process ended without the required {kind} product")
        return Path(entry["output"]), product
