"""Reproducible periodic-methanol and electrostatic-embedding prototypes."""

from __future__ import annotations

from dataclasses import asdict, dataclass
import csv
import hashlib
import json
import math
from pathlib import Path
import re
from typing import Iterable

import numpy as np

from .direct_local_dft import DirectLocalDFTConfig, assemble_direct_local_dft
from .local_mode_fd import LocalModeFiniteDifferenceConfig, calculate_orca_local_modes
from .spectrum import write_spectrum_csv
from src.orca_runner import run_orca


METHANOL_MOLAR_MASS_G_MOL = 32.04186
AVOGADRO_MOL_1 = 6.02214076e23
DEFAULT_METHANOL_CHARGES = {"C": 0.145, "O": -0.683, "HO": 0.418, "H": 0.040}


@dataclass(frozen=True)
class BulkEmbeddingConfig:
    schema_version: int = 1
    temperature_K: float = 298.15
    density_g_cm3: float = 0.7866
    molecule_count: int = 216
    shell_cutoff_angstrom: float = 3.5
    embedding_cutoff_angstrom: float = 10.0
    qm_shell_policy: str = "hydrogen_bond"
    minimum_independent_seeds: int = 2
    maximum_temperature_relative_error: float = 0.03
    maximum_density_relative_error: float = 0.03
    maximum_block_center_change_cm_1: float = 5.0
    maximum_block_width_change_cm_1: float = 10.0


def methanol_box_length_angstrom(molecule_count: int, density_g_cm3: float) -> float:
    if molecule_count < 1 or not math.isfinite(density_g_cm3) or density_g_cm3 <= 0:
        raise ValueError("Periodic box needs a positive molecule count and density")
    volume_cm3 = molecule_count * METHANOL_MOLAR_MASS_G_MOL / (AVOGADRO_MOL_1 * density_g_cm3)
    return float(np.cbrt(volume_cm3 * 1.0e24))


def _rotation(rng: np.random.Generator) -> np.ndarray:
    matrix = rng.normal(size=(3, 3))
    q, _ = np.linalg.qr(matrix)
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    return q


def build_periodic_methanol_box(
    output_dir: Path, *, config: BulkEmbeddingConfig | None = None, seed: int = 1,
) -> dict:
    """Write a deterministic initial periodic box at the experimental density."""
    resolved = config or BulkEmbeddingConfig()
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    length = methanol_box_length_angstrom(resolved.molecule_count, resolved.density_g_cm3)
    # C, O, hydroxyl H, then three methyl H.  Coordinates are a compact gas
    # geometry used only as the initial condition for force-field equilibration.
    symbols = ["C", "O", "H", "H", "H", "H"]
    template = np.asarray([
        [0.000, 0.000, 0.000], [1.430, 0.000, 0.000], [1.800, 0.900, 0.000],
        [-0.360, 1.030, 0.000], [-0.360, -0.515, 0.892], [-0.360, -0.515, -0.892],
    ])
    template -= template.mean(axis=0)
    side = int(math.ceil(resolved.molecule_count ** (1.0 / 3.0)))
    spacing = length / side
    rng = np.random.default_rng(seed)
    atoms = []
    for molecule in range(resolved.molecule_count):
        ix = molecule % side
        iy = (molecule // side) % side
        iz = molecule // (side * side)
        center = (np.asarray([ix, iy, iz], dtype=float) + 0.5) * spacing
        coordinates = template @ _rotation(rng).T + center
        atoms.extend((symbol, point, molecule) for symbol, point in zip(symbols, coordinates))
    xyz_path = output_dir / "periodic-methanol-box.xyz"
    rows = [str(len(atoms)), f"box={length:.10f},{length:.10f},{length:.10f} Angstrom seed={seed}"]
    rows.extend(f"{symbol} {point[0]:.10f} {point[1]:.10f} {point[2]:.10f}" for symbol, point, _ in atoms)
    xyz_path.write_text("\n".join(rows) + "\n")
    manifest = {
        "schema_version": 1, "kind": "periodic_methanol_box",
        "seed": seed, "temperature_K": resolved.temperature_K,
        "target_density_g_cm3": resolved.density_g_cm3,
        "molecule_count": resolved.molecule_count, "atoms_per_molecule": 6,
        "box_vectors_angstrom": [[length, 0, 0], [0, length, 0], [0, 0, length]],
        "initial_geometry": str(xyz_path),
        "required_next_stage": "nvt_equilibration_and_sampling",
    }
    path = output_dir / "periodic-box.json"
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    manifest["artifact"] = str(path)
    return manifest


def statistical_inefficiency(values: Iterable[float]) -> dict:
    data = np.asarray(list(values), dtype=float)
    if data.ndim != 1 or len(data) < 2 or not np.all(np.isfinite(data)):
        return {"integrated_autocorrelation_time_frames": None, "effective_sample_size": 0.0}
    centered = data - data.mean()
    variance = float(np.dot(centered, centered))
    if variance <= 0 or np.ptp(data) == 0:
        return {"integrated_autocorrelation_time_frames": 1.0, "effective_sample_size": float(len(data))}
    # FFT autocorrelation avoids the quadratic cost of long MD observables.
    fft_size = 1 << (2 * len(data) - 1).bit_length()
    transformed = np.fft.rfft(centered, n=fft_size)
    correlations = np.fft.irfft(transformed * transformed.conjugate(), n=fft_size)[:len(data)] / variance
    positive = []
    for value in correlations[1:]:
        if value <= 0:
            break
        positive.append(float(value))
    tau = 1.0 + 2.0 * sum(positive)
    return {
        "integrated_autocorrelation_time_frames": tau,
        "effective_sample_size": float(len(data) / tau),
    }


def validate_nvt_trajectory(
    records: list[dict], *, config: BulkEmbeddingConfig | None = None,
) -> dict:
    """Validate temperature, density, energy, H bonds, and their sampling ESS."""
    resolved = config or BulkEmbeddingConfig()
    keys = ("temperature_K", "density_g_cm3", "potential_energy", "h_bonds_per_molecule")
    series = {key: np.asarray([float(row[key]) for row in records], dtype=float) for key in keys} if records else {}
    statistics = {
        key: {
            "mean": float(values.mean()), "stddev": float(values.std()),
            **statistical_inefficiency(values),
        } for key, values in series.items()
    }
    temperature_ok = bool(records) and abs(statistics["temperature_K"]["mean"] - resolved.temperature_K) / resolved.temperature_K <= resolved.maximum_temperature_relative_error
    density_ok = bool(records) and abs(statistics["density_g_cm3"]["mean"] - resolved.density_g_cm3) / resolved.density_g_cm3 <= resolved.maximum_density_relative_error
    energy_ok = bool(records) and np.isfinite(series["potential_energy"]).all() and abs(np.polyfit(np.arange(len(records)), series["potential_energy"], 1)[0]) <= max(float(series["potential_energy"].std()), 1.0) / max(len(records), 1)
    hbonds_ok = bool(records) and statistics["h_bonds_per_molecule"]["mean"] > 0
    gates = {"temperature": temperature_ok, "density": density_ok, "energy_stationarity": energy_ok, "hydrogen_bond_statistics": hbonds_ok}
    return {"kind": "nvt_trajectory_validation", "status": "validated" if all(gates.values()) else "failed_closed", "frames": len(records), "statistics": statistics, "gates": gates}


def minimum_image(displacement: np.ndarray, box_length: float) -> np.ndarray:
    return displacement - box_length * np.round(displacement / box_length)


def extract_central_solvation_shell(
    symbols: list[str], coordinates: np.ndarray, *, central_molecule: int,
    box_length_angstrom: float, config: BulkEmbeddingConfig | None = None,
) -> dict:
    """Split a six-atom/molecule frame into central+first-shell QM and MM atoms."""
    resolved = config or BulkEmbeddingConfig()
    coordinates = np.asarray(coordinates, dtype=float)
    if len(symbols) != len(coordinates) or len(symbols) % 6:
        raise ValueError("Methanol shell extraction requires contiguous six-atom molecules")
    molecule_count = len(symbols) // 6
    if not 0 <= central_molecule < molecule_count:
        raise ValueError("Central molecule is outside the periodic frame")
    central_oxygen = coordinates[central_molecule * 6 + 1]
    central_hydroxyl_h = coordinates[central_molecule * 6 + 2]
    distances = []
    image_shifts = {}
    hydrogen_bonds = []

    def angle_at_hydrogen(donor_o: np.ndarray, hydrogen: np.ndarray, acceptor_o: np.ndarray) -> float:
        left = minimum_image(donor_o - hydrogen, box_length_angstrom)
        right = minimum_image(acceptor_o - hydrogen, box_length_angstrom)
        denominator = float(np.linalg.norm(left) * np.linalg.norm(right))
        if denominator <= 1.0e-12:
            return 180.0
        cosine = float(np.clip(np.dot(left, right) / denominator, -1.0, 1.0))
        return math.degrees(math.acos(cosine))

    for molecule in range(molecule_count):
        oxygen = coordinates[molecule * 6 + 1]
        displacement = minimum_image(oxygen - central_oxygen, box_length_angstrom)
        distance = float(np.linalg.norm(displacement))
        distances.append(distance)
        image_shifts[str(molecule)] = (central_oxygen + displacement - oxygen).tolist()
        if molecule == central_molecule or distance > resolved.shell_cutoff_angstrom:
            continue
        acceptor_o = oxygen
        neighbor_h = coordinates[molecule * 6 + 2]
        central_donor_distance = float(np.linalg.norm(minimum_image(acceptor_o - central_hydroxyl_h, box_length_angstrom)))
        neighbor_donor_distance = float(np.linalg.norm(minimum_image(central_oxygen - neighbor_h, box_length_angstrom)))
        central_angle = angle_at_hydrogen(central_oxygen, central_hydroxyl_h, acceptor_o)
        neighbor_angle = angle_at_hydrogen(acceptor_o, neighbor_h, central_oxygen)
        if central_donor_distance <= 2.6 and central_angle >= 140.0:
            hydrogen_bonds.append({"donor_molecule": central_molecule, "acceptor_molecule": molecule, "h_acceptor_distance_angstrom": central_donor_distance, "angle_degrees": central_angle})
        if neighbor_donor_distance <= 2.6 and neighbor_angle >= 140.0:
            hydrogen_bonds.append({"donor_molecule": molecule, "acceptor_molecule": central_molecule, "h_acceptor_distance_angstrom": neighbor_donor_distance, "angle_degrees": neighbor_angle})
    if resolved.qm_shell_policy == "hydrogen_bond":
        selected = {central_molecule}
        for bond in hydrogen_bonds:
            selected.update((bond["donor_molecule"], bond["acceptor_molecule"]))
        shell_definition = "central_methanol_plus_geometric_first_hydrogen_bond_shell"
    elif resolved.qm_shell_policy == "radial_first_shell":
        selected = {index for index, distance in enumerate(distances) if distance <= resolved.shell_cutoff_angstrom}
        shell_definition = "central_methanol_plus_all_oxygen_neighbors_within_radial_first_shell"
    else:
        raise ValueError(f"Unknown QM shell policy: {resolved.qm_shell_policy}")
    qm_molecules = [central_molecule] + sorted(selected - {central_molecule})
    embedding_molecules = [
        index for index, distance in enumerate(distances)
        if index not in qm_molecules and distance <= resolved.embedding_cutoff_angstrom
    ]
    return {
        "central_molecule": central_molecule, "qm_molecules": qm_molecules,
        "box_length_angstrom": float(box_length_angstrom),
        "embedding_molecules": embedding_molecules,
        "qm_atom_indices": [index for molecule in qm_molecules for index in range(molecule * 6, molecule * 6 + 6)],
        "embedding_atom_indices": [index for molecule in embedding_molecules for index in range(molecule * 6, molecule * 6 + 6)],
        "oxygen_distances_angstrom": distances,
        "hydrogen_bonds": hydrogen_bonds,
        "shell_definition": shell_definition,
        "molecule_image_shifts_angstrom": image_shifts,
    }


def write_electrostatic_embedding_input(
    output_dir: Path, symbols: list[str], coordinates: np.ndarray, shell: dict, *,
    method_keywords: Iterable[str] = ("B3LYP", "def2-SVP", "EnGrad", "NoAutoStart"),
    ncores: int = 8,
) -> dict:
    """Write reproducible QM geometry, point charges, and an ORCA EnGrad input."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    coordinates = np.asarray(coordinates, dtype=float)
    qm = list(shell["qm_atom_indices"])
    mm = list(shell["embedding_atom_indices"])
    box_length = float(shell["box_length_angstrom"])

    def imaged_point(atom: int) -> np.ndarray:
        molecule = atom // 6
        oxygen = coordinates[molecule * 6 + 1]
        # XTC frames can wrap individual atoms across a box face. Rebuild each
        # molecule around its oxygen before moving that oxygen into the image
        # nearest the central QM molecule.
        rebuilt = oxygen + minimum_image(coordinates[atom] - oxygen, box_length)
        return rebuilt + np.asarray(
            (shell.get("molecule_image_shifts_angstrom") or {}).get(str(molecule), [0.0, 0.0, 0.0])
        )
    point_charge_path = output_dir / "embedding.pc"
    charge_rows = [str(len(mm))]
    for atom in mm:
        local = atom % 6
        charge = DEFAULT_METHANOL_CHARGES["C" if local == 0 else "O" if local == 1 else "HO" if local == 2 else "H"]
        point = imaged_point(atom)
        charge_rows.append(f"{charge:.8f} {point[0]:.10f} {point[1]:.10f} {point[2]:.10f}")
    point_charge_path.write_text("\n".join(charge_rows) + "\n")
    xyz_path = output_dir / "qm-region.xyz"
    xyz_rows = [str(len(qm)), "central methanol plus first hydrogen-bond shell"]
    for index in qm:
        point = imaged_point(index)
        xyz_rows.append(f"{symbols[index]} {point[0]:.10f} {point[1]:.10f} {point[2]:.10f}")
    xyz_path.write_text("\n".join(xyz_rows) + "\n")
    input_path = output_dir / "embedded-gradient.inp"
    input_path.write_text(
        f"! {' '.join(method_keywords)}\n%pal nprocs {int(ncores)} end\n%pointcharges \"{point_charge_path.name}\"\n* xyzfile 0 1 {xyz_path.name}\n"
    )
    manifest = {
        "schema_version": 1, "kind": "electrostatically_embedded_orca_input",
        "qm_atoms": len(qm), "point_charges": len(mm), "ncores": int(ncores),
        "qm_geometry": str(xyz_path), "point_charge_file": str(point_charge_path),
        "orca_input": str(input_path), "charge_model": DEFAULT_METHANOL_CHARGES,
        "shell": shell,
    }
    path = output_dir / "embedding-input.json"
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    manifest["artifact"] = str(path)
    return manifest


def write_shell_extraction_artifact(
    output_dir: Path, frames: list[dict], *, config: BulkEmbeddingConfig | None = None,
) -> dict:
    """Extract central shells from decorrelated frames and retain their identities."""
    resolved = config or BulkEmbeddingConfig()
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    snapshots = []
    for position, frame in enumerate(frames, start=1):
        shell = extract_central_solvation_shell(
            list(frame["symbols"]), np.asarray(frame["coordinates"], dtype=float),
            central_molecule=int(frame.get("central_molecule", 0)),
            box_length_angstrom=float(frame["box_length_angstrom"]), config=resolved,
        )
        snapshot_dir = output_dir / f"snapshot-{position:04d}"
        embedding = write_electrostatic_embedding_input(
            snapshot_dir, list(frame["symbols"]), np.asarray(frame["coordinates"], dtype=float), shell,
            ncores=8,
        )
        snapshots.append({
            "snapshot_id": str(frame.get("snapshot_id") or f"snapshot-{position:04d}"),
            "trajectory_seed": frame.get("trajectory_seed"),
            "trajectory_block": frame.get("trajectory_block"),
            "trajectory_cluster_id": frame.get("trajectory_cluster_id"),
            "trajectory_occupancy_weight": float(frame.get("trajectory_occupancy_weight", 0.0)),
            "shell": shell, "embedding_input": embedding["artifact"],
        })
    report = {
        "schema_version": 1, "kind": "decorrelated_bulk_methanol_shell_extraction",
        "configuration": asdict(resolved), "snapshots": snapshots,
        "status": "completed" if snapshots and all(item["shell"]["hydrogen_bonds"] for item in snapshots) else "failed_closed_missing_first_hydrogen_bond_shell",
    }
    path = output_dir / "shell-extraction.json"
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    report["artifact"] = str(path)
    return report


def run_embedded_local_mode_snapshot(
    snapshot: dict, *, maximum_orca_invocations: int = 4,
    method_keywords: list[str] | None = None,
    finite_difference_config: LocalModeFiniteDifferenceConfig | None = None,
    job_label: str = "embedded-local-mode-finite-differences",
    campaign_runtime=None, ncores: int = 8,
) -> dict:
    """Run the central O--H projected mode with fixed retained point charges."""
    embedding = json.loads(Path(snapshot["embedding_input"]).read_text())
    xyz = Path(embedding["qm_geometry"])
    point_charge_value = embedding.get("point_charge_file")
    point_charges = Path(point_charge_value) if point_charge_value else None
    job_dir = xyz.parent / job_label
    result = calculate_orca_local_modes(
        xyz, [{
            "bond_class": "O-H", "spectral_band_class": "bulk_liquid_oh",
            "coordination_class": "embedded_first_shell", "heavy_atom": 1,
            "hydrogen_atom": 2, "molecule_index": 0,
        }], job_dir, hard_orca_invocation_cap=maximum_orca_invocations,
        ncores=ncores, method_keywords=method_keywords,
        config=finite_difference_config,
        point_charge_file=point_charges,
        campaign_runtime=campaign_runtime,
    )
    return {
        **snapshot, "status": result["status"],
        "local_mode_output": str(job_dir / "local-modes.json"),
    }


def optimize_embedded_qm_shell(
    snapshot: dict, *, ncores: int = 8,
    method_keywords: Iterable[str] = ("B3LYP", "def2-SVP", "Opt", "TightSCF", "NoAutoStart"),
    constrain_heavy_atoms: bool = True,
    job_label: str = "embedded-qm-relaxation",
    campaign_runtime=None,
) -> dict:
    """Relax the extracted QM first shell in its frozen electrostatic environment."""
    if campaign_runtime is None or "optimization" not in campaign_runtime.budget.allowed_kinds:
        raise RuntimeError("Embedded optimization requires a separately authorized shared campaign allocation")
    campaign_runtime.require_capacity(1)
    embedding = json.loads(Path(snapshot["embedding_input"]).read_text())
    source_xyz = Path(embedding["qm_geometry"])
    point_charge_value = embedding.get("point_charge_file")
    source_pc = Path(point_charge_value) if point_charge_value else None
    output_dir = source_xyz.parent / job_label
    output_dir.mkdir(parents=True, exist_ok=True)
    xyz = output_dir / "input.xyz"
    point_charges = output_dir / "embedding.pc"
    if not xyz.exists():
        xyz.write_bytes(source_xyz.read_bytes())
    if source_pc is not None and not point_charges.exists():
        point_charges.write_bytes(source_pc.read_bytes())
    inp = output_dir / "embedded-opt.inp"
    xyz_rows = source_xyz.read_text().splitlines()[2:]
    heavy_atoms = [index for index, row in enumerate(xyz_rows) if row.split()[0] not in {"H", "D"}]
    geometry_block = ""
    if constrain_heavy_atoms:
        constraints = "\n".join(f"  {{ C {index} C }}" for index in heavy_atoms)
        geometry_block = f"%geom\n Constraints\n{constraints}\n end\nend\n"
    point_charge_block = f"%pointcharges \"{point_charges.name}\"\n" if source_pc is not None else ""
    inp.write_text(
        f"! {' '.join(method_keywords)}\n%pal nprocs {int(ncores)} end\n"
        f"%maxcore {int(.75 * campaign_runtime.budget.maximum_memory_bytes / 1_000_000 / ncores)}\n"
        f"{point_charge_block}{geometry_block}* xyzfile 0 1 {xyz.name}\n"
    )
    from src.orca_runner import find_orca, validate_orca_output
    inputs = [inp, xyz] + ([point_charges] if source_pc is not None else [])
    campaign_runtime.run([str(Path(find_orca()).resolve()), inp.name], cwd=output_dir,
                         output=inp.with_suffix(".out"), kind="optimization",
                         ncores=ncores, input_files=inputs)
    if not validate_orca_output(inp.with_suffix(".out"))["normal_termination"]:
        raise RuntimeError("Embedded optimization lacks ORCA normal termination")
    optimized = inp.with_suffix(".xyz")
    if not optimized.is_file():
        raise RuntimeError("Embedded ORCA optimization produced no final XYZ geometry")
    relaxed_embedding = {**embedding, "qm_geometry": str(optimized), "optimization_input": str(inp), "heavy_atoms_constrained": constrain_heavy_atoms}
    manifest = output_dir / "relaxed-embedding-input.json"
    manifest.write_text(json.dumps(relaxed_embedding, indent=2, sort_keys=True) + "\n")
    return {**snapshot, "embedding_input": str(manifest), "relaxation_status": "completed"}


def write_embedded_local_dft_ensemble(
    run_dir: Path, snapshot_results: list[dict], *,
    isolated_cluster_baseline: Path | None = None,
) -> dict:
    """Assemble an occupancy-weighted embedded O--H spectrum and attribution baseline."""
    conformers = []
    for result in snapshot_results:
        embedding = json.loads(Path(result["embedding_input"]).read_text())
        conformers.append({
            "optimized_xyz": embedding["qm_geometry"],
            "frequency_output": str(Path(embedding["orca_input"]).with_suffix(".out")),
            "local_mode_output": result.get("local_mode_output"),
            "local_stretch_bonds": [{
                "bond_class": "O-H", "spectral_band_class": "bulk_liquid_oh",
                "coordination_class": "embedded_first_shell", "heavy_atom": 1,
                "hydrogen_atom": 2,
            }],
            "population_weight": result.get("trajectory_occupancy_weight", 0.0),
            "cluster_size": 1, "independent_environment_id": result["snapshot_id"],
        })
    grid, spectrum, modes, provenance = assemble_direct_local_dft(
        conformers, config=DirectLocalDFTConfig(expected_valid_local_modes=len(conformers)),
    )
    run_dir = Path(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    spectrum_path = write_spectrum_csv(
        run_dir / "spectrum_embedded_direct_local_dft_intrinsic.csv", grid, spectrum,
        "absorption_strength",
    )
    valid = [item for item in modes if item.get("validation_status") == "validated"]
    report = {
        "schema_version": 1, "kind": "embedded_bulk_liquid_direct_local_dft_ensemble",
        "status": "completed" if len(valid) == len(conformers) and conformers else "failed_closed",
        "population_model": "decorrelated_bulk_trajectory_cluster_occupancy",
        "provenance": provenance, "modes": modes,
        "isolated_cluster_baseline": str(isolated_cluster_baseline or ""),
        "artifacts": {"intrinsic_spectrum": str(spectrum_path)},
    }
    path = run_dir / "embedded-local-dft-ensemble.json"
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    report["artifact"] = str(path)
    return report


def evaluate_bulk_embedding_acceptance(
    seed_reports: list[dict], *, config: BulkEmbeddingConfig | None = None,
) -> dict:
    """Recompute a restricted bulk O--H comparison from hashed retained inputs.

    A seed report must contain ``seed`` and ``evidence={path, sha256}``. The
    schema-v2 evidence JSON inventories every dependency as ``artifacts``
    (path/sha256 records), and names ``protocol``, ``observations``,
    ``selection`` and ``snapshots``. Each snapshot names its ``snapshot_id``,
    ``embedded_local_modes`` and same-geometry ``isolated_local_modes``.

    The protocol names intrinsic prediction/reference condition JSON files and
    a Napierian coefficient CSV, plus a common frequency scale/residual FWHM.
    Observations retain seed, raw time/block/thermodynamic records, and paths
    to the native trajectory and velocity-generation MDP. Selection uses the
    existing acquisition/heldout snapshot schema. All paths, including the
    local-mode contracts, geometries, gradient inputs, outputs, engrad and point
    charges, must be inventoried. Relative paths are resolved against the file
    which contains them.

    Legacy booleans and supplied summary errors are never acceptance evidence.
    Hashes establish retained-input identity, not authenticity or a historical
    prediction-before-reference timestamp. Acceptance is a restricted numerical
    O--H block comparison, not whole-spectrum or molecular-transfer validation.
    """
    from .ir_contracts import intrinsic_condition_compatibility, sha256_file
    from .experimental_ir import apply_measurement_response, resolve_experimental_profile
    from .ir_quantities import strength_density_to_absorption_coefficient
    from .local_mode_fd import (
        _read_xyz, _richardson_result, local_stretch_displacement,
        parse_orca_dipole, projected_local_mode_from_differences,
    )
    from .environment_refinement import parse_orca_engrad
    from .direct_local_dft import spectrum_band_metrics
    from src.orca_runner import validate_orca_output

    resolved = config or BulkEmbeddingConfig()
    verified = []

    def positive(value, name):
        number = float(value)
        if not math.isfinite(number) or number <= 0:
            raise ValueError(f"nonpositive_or_nonfinite_{name}")
        return number

    for supplied in seed_reports:
        if not isinstance(supplied, dict):
            verified.append({"seed": None, "status": "failed_closed", "failures": ["seed_report_must_be_mapping"]})
            continue
        result = {"seed": supplied.get("seed"), "status": "failed_closed", "failures": []}
        try:
            seed = supplied["seed"]
            if type(seed) is not int or seed < 0:
                raise ValueError("invalid_seed_identity")
            descriptor = supplied["evidence"]
            evidence_path = Path(descriptor["path"]).resolve()
            if sha256_file(evidence_path) != descriptor["sha256"]:
                raise ValueError("evidence_manifest_hash_mismatch")
            evidence = json.loads(evidence_path.read_text())
            if (evidence.get("schema_version") != 2
                    or evidence.get("kind") != "bulk_embedding_acceptance_evidence"
                    or evidence.get("seed") != seed):
                raise ValueError("unsupported_or_mismatched_bulk_evidence_contract")
            inventory = {}
            for entry in evidence["artifacts"]:
                path = Path(entry["path"])
                path = (evidence_path.parent / path).resolve() if not path.is_absolute() else path.resolve()
                if path in inventory:
                    raise ValueError("duplicate_evidence_inventory_path")
                if sha256_file(path) != entry["sha256"]:
                    raise ValueError(f"artifact_hash_mismatch:{path}")
                inventory[path] = entry["sha256"]

            def bound(value, parent=evidence_path.parent):
                path = Path(value)
                path = (parent / path).resolve() if not path.is_absolute() else path.resolve()
                if path not in inventory:
                    raise ValueError(f"unbound_artifact:{path}")
                return path

            def load(value, parent=evidence_path.parent):
                path = bound(value, parent)
                return json.loads(path.read_text()), path

            protocol, protocol_path = load(evidence["protocol"])
            if protocol.get("kind") != "bulk_embedding_acceptance_protocol" or protocol.get("schema_version") != 1:
                raise ValueError("unsupported_bulk_acceptance_protocol")
            condition, _ = load(protocol["prediction_condition"], protocol_path.parent)
            reference_condition, _ = load(protocol["reference_condition"], protocol_path.parent)
            compatibility = intrinsic_condition_compatibility(condition, reference_condition)
            if (not compatibility["quantitative_comparison_allowed"]
                    or condition["observable"] != "napierian_absorption_coefficient_cm-1"
                    or condition["phase"] != "liquid"
                    or condition["composition"] != {"CO": 1.0}
                    or abs(float(condition["temperature_K"]) - resolved.temperature_K) > 2.0):
                raise ValueError("incompatible_methanol_intrinsic_reference")
            scale = positive(protocol["frequency_scale_factor"], "frequency_scale")
            width = positive(protocol["residual_fwhm_cm_1"], "residual_width")
            if not 0.8 <= scale <= 1.2:
                raise ValueError("frequency_scale_outside_restricted_protocol")
            reference_path = bound(protocol["reference_spectrum"], protocol_path.parent)
            with reference_path.open(newline="") as handle:
                data = list(csv.reader(handle))
            if data[0] != ["wavenumber_cm-1", "napierian_absorption_coefficient_cm-1"]:
                raise ValueError("reference_requires_explicit_napierian_coefficient_units")
            reference = np.asarray([[float(x), float(y)] for x, y in data[1:]], dtype=float)
            if (reference.ndim != 2 or reference.shape[0] < 3 or reference.shape[1] != 2
                    or not np.isfinite(reference).all() or np.any(reference[:, 1] < 0)
                    or np.any(np.diff(reference[:, 0]) <= 0)
                    or reference[0, 0] > 2800 or reference[-1, 0] < 3900):
                raise ValueError("invalid_or_incomplete_reference_coefficient_grid")
            grid = np.arange(2800.0, 3900.5, 0.5)
            reference_signal = np.interp(grid, reference[:, 0], reference[:, 1])
            if not np.any(reference_signal > 0):
                raise ValueError("zero_reference_band")
            reference_metrics = spectrum_band_metrics(grid, reference_signal, 2800.0, 3900.0)
            observations, observation_path = load(evidence["observations"])
            if observations.get("seed") != seed:
                raise ValueError("trajectory_observation_seed_mismatch")
            trajectory = bound(observations["native_trajectory"], observation_path.parent)
            mdp = bound(observations["velocity_generation_mdp"], observation_path.parent)
            if not re.search(rf"(?im)^\s*gen-seed\s*=\s*{seed}\s*(?:;.*)?$", mdp.read_text()):
                raise ValueError("native_velocity_seed_mismatch")
            records = observations["records"]
            if len(records) < 9:
                raise ValueError("insufficient_trajectory_observations")
            times = [float(row["time_ps"]) for row in records]
            values = np.asarray([[float(row[key]) for key in (
                "time_ps", "temperature_K", "density_g_cm3", "potential_energy", "h_bonds_per_molecule",
            )] for row in records])
            if not np.isfinite(values).all() or np.any(np.diff(times) <= 0):
                raise ValueError("invalid_trajectory_observation_values_or_order")
            trajectory_validation = validate_nvt_trajectory(records, config=resolved)
            if trajectory_validation["status"] != "validated":
                raise ValueError("recomputed_trajectory_validation_failed")
            if any(item["effective_sample_size"] < 2.5 for item in trajectory_validation["statistics"].values()):
                raise ValueError("insufficient_trajectory_effective_sample_size")
            selection, _ = load(evidence["selection"])
            if selection.get("kind") != "bulk_embedded_environment_selection":
                raise ValueError("unsupported_environment_selection_contract")
            selected = {}
            blocks_by_role = {"acquisition": set(), "heldout": set()}
            for role in blocks_by_role:
                for row in selection[role]:
                    if row["trajectory_seed"] != seed:
                        continue
                    identity = row["snapshot_id"]
                    if identity in selected:
                        raise ValueError("snapshot_reused_across_selection_roles")
                    block = int(row["trajectory_block"])
                    blocks_by_role[role].add(block)
                    selected[identity] = {**row, "role": role, "block": block}
            if (len(blocks_by_role["acquisition"]) < 2 or not blocks_by_role["heldout"]
                    or blocks_by_role["acquisition"] & blocks_by_role["heldout"]):
                raise ValueError("missing_or_overlapping_acquisition_heldout_blocks")
            supplied_snapshots = {row["snapshot_id"]: row for row in evidence["snapshots"]}
            if len(supplied_snapshots) != len(evidence["snapshots"]) or set(supplied_snapshots) != set(selected):
                raise ValueError("snapshot_evidence_does_not_cover_frozen_selection")

            def recompute_fd(value, embedded):
                payload, mode_path = load(value)
                contract, contract_path = load(payload["calculation_contract"], mode_path.parent)
                if contract.get("kind") != "orca_projected_local_mode_finite_differences":
                    raise ValueError("unsupported_local_mode_calculation_contract")
                source = bound(contract_path.parent / "input.xyz")
                if inventory[source] != contract["input_xyz_sha256"]:
                    raise ValueError("local_mode_source_geometry_hash_mismatch")
                symbols, coordinates, _ = _read_xyz(source)
                if (len(symbols) % 6 or any(symbols[index:index + 6] != ["C", "O", "H", "H", "H", "H"]
                                            for index in range(0, len(symbols), 6))):
                    raise ValueError("bulk_fd_geometry_requires_contiguous_methanol_molecules")
                bonds = contract["bonds"]
                if len(bonds) != 1 or len(payload["modes"]) != 1:
                    raise ValueError("bulk_gate_requires_one_central_oh_per_snapshot")
                bond = bonds[0]
                heavy, hydrogen = int(bond["heavy_atom"]), int(bond["hydrogen_atom"])
                if (heavy != 1 or hydrogen != 2):
                    raise ValueError("bulk_local_coordinate_is_not_oh")
                steps = sorted(float(x) for x in contract["configuration"]["displacement_steps_angstrom"])
                if (len(steps) != 2 or steps[0] <= 0 or not np.isfinite(steps).all()
                        or not math.isclose(steps[1], 2 * steps[0], rel_tol=1e-8)):
                    raise ValueError("unsupported_finite_difference_step_pair")
                embedding = contract.get("electrostatic_embedding")
                if bool(embedding) is not embedded:
                    raise ValueError("baseline_embedding_attribution_mismatch")
                per_step = []
                for step in reversed(steps):
                    calculations = {}
                    for sign in (-1, 1):
                        job = contract_path.parent / "bond-000" / f"step-{step:.6f}-{'plus' if sign > 0 else 'minus'}"
                        inp, out, engrad, displaced = [bound(job / name) for name in (
                            "gradient.inp", "gradient.out", "gradient.engrad", "geometry.xyz",
                        )]
                        expected, displacement = local_stretch_displacement(symbols, coordinates, heavy, hydrogen, sign * step)
                        displaced_symbols, actual, _ = _read_xyz(displaced)
                        if displaced_symbols != symbols or not np.allclose(expected, actual, rtol=0, atol=1e-9):
                            raise ValueError("finite_difference_displaced_geometry_mismatch")
                        text = inp.read_text()
                        if not re.search(rf"(?im)^\s*\*\s+xyzfile\s+{int(contract['charge'])}\s+{int(contract['multiplicity'])}\s+geometry\.xyz\s*$", text):
                            raise ValueError("finite_difference_input_geometry_or_state_mismatch")
                        method_lines = [line.lstrip()[1:].lower().split() for line in text.splitlines() if line.lstrip().startswith("!")]
                        method_tokens = {token for line in method_lines for token in line}
                        if ("engrad" not in method_tokens
                                or any(token.lower() not in method_tokens for keyword in contract["method_keywords"] for token in str(keyword).split())):
                            raise ValueError("finite_difference_input_method_mismatch")
                        if embedded:
                            charges = bound(job / "embedding.pc")
                            if (inventory[charges] != embedding["point_charge_sha256"]
                                    or '%pointcharges "embedding.pc"' not in text):
                                raise ValueError("finite_difference_embedding_mismatch")
                        elif "%pointcharges" in text.lower():
                            raise ValueError("isolated_baseline_contains_embedding")
                        if not validate_orca_output(out)["normal_termination"]:
                            raise ValueError("unterminated_native_gradient")
                        gradient = np.asarray(parse_orca_engrad(engrad)["gradient_hartree_per_bohr"])
                        if gradient.shape != coordinates.shape:
                            raise ValueError("native_gradient_atom_count_mismatch")
                        calculations[sign] = (gradient, parse_orca_dipole(out))
                    per_step.append(projected_local_mode_from_differences(
                        calculations[1][0], calculations[-1][0], calculations[1][1], calculations[-1][1],
                        unit_vector=np.asarray(displacement["unit_vector"]), heavy_atom=heavy, hydrogen_atom=hydrogen,
                        heavy_mass_u=displacement["heavy_mass_u"], hydrogen_mass_u=displacement["hydrogen_mass_u"], step_angstrom=step,
                    ))
                recomputed = _richardson_result(per_step[0], per_step[1], LocalModeFiniteDifferenceConfig().maximum_frequency_step_disagreement_cm_1)
                if (recomputed["curvature_hartree_per_bohr2"] <= 0
                        or recomputed["displacement_stability_status"] != "passed"
                        or not math.isfinite(recomputed["frequency_cm-1"])
                        or not math.isfinite(recomputed["intensity_km_mol"])):
                    raise ValueError("recomputed_finite_difference_validation_failed")
                for name in ("frequency_cm-1", "intensity_km_mol"):
                    if not math.isclose(float(payload["modes"][0][name]), recomputed[name], rel_tol=1e-7, abs_tol=1e-6):
                        raise ValueError("retained_local_mode_differs_from_native_recomputation")
                recomputed["source_geometry_content_sha256"] = hashlib.sha256(json.dumps(
                    {"symbols": symbols, "coordinates_angstrom": coordinates.round(12).tolist()}, sort_keys=True,
                ).encode()).hexdigest()
                return recomputed, contract

            groups = {}
            fd_summary = []
            used_geometries = set()
            for identity, snapshot in supplied_snapshots.items():
                row = selected[identity]
                time = float(row["time_ps"])
                matched = [record for record in records if math.isclose(float(record["time_ps"]), time, abs_tol=1e-8)
                           and int(record["trajectory_block"]) == row["block"]]
                if len(matched) != 1:
                    raise ValueError("snapshot_has_no_unique_trajectory_observation")
                embedded, embedded_contract = recompute_fd(snapshot["embedded_local_modes"], True)
                isolated, isolated_contract = recompute_fd(snapshot["isolated_local_modes"], False)
                for key in ("input_xyz_sha256", "bonds", "charge", "multiplicity", "method_keywords"):
                    if embedded_contract[key] != isolated_contract[key]:
                        raise ValueError("embedded_baseline_not_same_geometry_and_method")
                geometry_hash = embedded["source_geometry_content_sha256"]
                if geometry_hash in used_geometries:
                    raise ValueError("geometry_reused_as_independent_snapshot")
                used_geometries.add(geometry_hash)
                weight = positive(row["trajectory_occupancy_weight"], "snapshot_weight")
                groups.setdefault(row["block"], []).append({
                    "snapshot_id": identity, "time_ps": time, "role": row["role"], "weight": weight,
                    "embedded": embedded, "isolated": isolated,
                })
                fd_summary.append({"snapshot_id": identity, "embedded": embedded, "isolated": isolated})
            density = trajectory_validation["statistics"]["density_g_cm3"]["mean"]
            sigma = width / (2.0 * math.sqrt(2.0 * math.log(2.0)))
            block_reports = []
            for block, samples in sorted(groups.items()):
                if len(samples) < 3 or len({row["time_ps"] for row in samples}) != len(samples):
                    raise ValueError("insufficient_independent_block_snapshots")
                weights = np.asarray([row["weight"] for row in samples])
                weights /= weights.sum()
                if 1.0 / float(np.square(weights).sum()) < 2.5:
                    raise ValueError("insufficient_occupancy_effective_sample_size")
                metrics = {}
                for variant in ("embedded", "isolated"):
                    strength = sum(
                        weight * row[variant]["intensity_km_mol"]
                        * np.exp(-0.5 * ((grid - scale * row[variant]["frequency_cm-1"]) / sigma) ** 2)
                        / (sigma * math.sqrt(2.0 * math.pi)) for row, weight in zip(samples, weights)
                    )
                    alpha = strength_density_to_absorption_coefficient(
                        strength, density_g_cm3=density, molar_mass_g_mol=METHANOL_MOLAR_MASS_G_MOL,
                    )
                    profile = resolve_experimental_profile(
                        phase="liquid", measurement="transmission", instrument_resolution_cm_1=condition["resolution_cm_1"],
                        apodization=condition["apodization"], residual_fwhm_cm_1=width,
                    )
                    signal = apply_measurement_response(grid, alpha, profile=profile)
                    metrics[variant] = spectrum_band_metrics(grid, signal, 2800.0, 3900.0)
                    if metrics[variant]["center_cm-1"] is None:
                        raise ValueError("zero_recomputed_oh_band")
                    metrics[variant]["reference_center_error_cm-1"] = abs(metrics[variant]["center_cm-1"] - reference_metrics["center_cm-1"])
                    metrics[variant]["coefficient_rmse"] = float(np.sqrt(np.mean(np.square(signal - reference_signal))))
                gain = (metrics["embedded"]["reference_center_error_cm-1"] < metrics["isolated"]["reference_center_error_cm-1"]
                        and metrics["embedded"]["coefficient_rmse"] < metrics["isolated"]["coefficient_rmse"])
                block_reports.append({"block": block, "role": samples[0]["role"], "snapshots": len(samples), "metrics": metrics, "gain_recomputed": gain})
            centers = [row["metrics"]["embedded"]["center_cm-1"] for row in block_reports]
            widths = [row["metrics"]["embedded"]["fwhm_cm-1"] for row in block_reports]
            center_change, width_change = max(centers) - min(centers), max(widths) - min(widths)
            convergence = (center_change <= resolved.maximum_block_center_change_cm_1
                           and width_change <= resolved.maximum_block_width_change_cm_1)
            heldout_gain = all(row["gain_recomputed"] for row in block_reports if row["role"] == "heldout")
            if not convergence:
                result["failures"].append("recomputed_block_distribution_unconverged")
            if not heldout_gain:
                result["failures"].append("recomputed_heldout_gain_not_reproduced")
            result.update({
                "status": "verified" if convergence and heldout_gain else "failed_closed",
                "trajectory_validation_recomputed": trajectory_validation,
                "trajectory_sha256": inventory[trajectory],
                "protocol_sha256": inventory[protocol_path],
                "evidence_manifest": {"path": str(evidence_path), "sha256": descriptor["sha256"]},
                "source_artifact_count": len(inventory), "finite_difference_recomputed": fd_summary,
                "blocks_recomputed": block_reports, "block_convergence_recomputed": convergence,
                "maximum_block_center_change_cm-1": center_change, "maximum_block_width_change_cm-1": width_change,
                "heldout_gain_recomputed": heldout_gain,
                "seed_center_cm-1": float(np.mean(centers)), "seed_width_cm-1": float(np.mean(widths)),
            })
        except (OSError, ValueError, TypeError, KeyError, IndexError, AttributeError, RuntimeError, OverflowError) as error:
            result["failures"].append(str(error))
        verified.append(result)

    complete = bool(verified) and all(row["status"] == "verified" for row in verified)
    distinct_seeds = len({row.get("seed") for row in verified if type(row.get("seed")) is int}) == len(verified) >= max(2, resolved.minimum_independent_seeds)
    distinct_trajectories = len({row.get("trajectory_sha256") for row in verified}) == len(verified)
    agreement = complete and (
        max(row["seed_center_cm-1"] for row in verified) - min(row["seed_center_cm-1"] for row in verified) <= resolved.maximum_block_center_change_cm_1
        and max(row["seed_width_cm-1"] for row in verified) - min(row["seed_width_cm-1"] for row in verified) <= resolved.maximum_block_width_change_cm_1
    )
    gates = {
        "source_bound_evidence_complete": complete,
        "same_evaluation_protocol": complete and len({row["protocol_sha256"] for row in verified}) == 1,
        "stable_trajectories": complete and all(row["trajectory_validation_recomputed"]["status"] == "validated" for row in verified),
        "at_least_two_independent_seeds": distinct_seeds and distinct_trajectories,
        "independent_seed_center_and_width_agreement": agreement,
        "block_center_and_width_convergence": complete and all(row["block_convergence_recomputed"] for row in verified),
        "embedded_finite_difference_validation": complete and all(row["finite_difference_recomputed"] for row in verified),
        "gain_on_held_out_trajectory_blocks": complete and all(row["heldout_gain_recomputed"] for row in verified),
    }
    return {
        "schema_version": 2, "kind": "explicit_bulk_liquid_embedding_acceptance",
        "configuration": asdict(resolved), "seed_reports": verified,
        "acceptance_gates": gates,
        "status": "accepted" if all(gates.values()) else "failed_closed",
        "claim_scope": "source_bound_recomputed_methanol_oh_block_comparison",
        "limitations": [
            "Does not establish unbiased liquid populations, complete-spectrum accuracy, or prospective molecular transfer.",
            "Retained trajectory observation caches are hash-bound inputs; binary trajectory extraction is not independently replayed here.",
            "Hashes do not establish authenticity, preregistration timing, or independence from previously viewed experimental targets.",
        ],
    }


def write_bulk_embedding_acceptance(
    run_dir: Path, seed_reports: list[dict], *, config: BulkEmbeddingConfig | None = None,
) -> dict:
    report = evaluate_bulk_embedding_acceptance(seed_reports, config=config)
    path = Path(run_dir) / "bulk-embedding-acceptance.json"
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    report["artifact"] = str(path)
    return report
