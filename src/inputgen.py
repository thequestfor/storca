# src/inputgen.py
from pathlib import Path
import math
import subprocess
import re
import hashlib

from .orca_job_settings import NativeJobSettings, apply_native_job_settings


class XTBNotFoundError(RuntimeError):
    """Raised when xTB executable is required but not found."""
    pass


def normalize_thermochemistry_temperature(value: float) -> float:
    """One finite positive temperature; grids need a separate result contract."""
    if isinstance(value, bool):
        raise ValueError("Thermochemistry temperature must be one finite positive number")
    try:
        temperature = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError("Thermochemistry temperature must be one finite positive number") from error
    if not math.isfinite(temperature) or temperature <= 0.0:
        raise ValueError("Thermochemistry temperature must be one finite positive number")
    return temperature


def orca_frequency_temperature_input_evidence(input_path: Path, temperature_K: float) -> dict:
    """Prove one explicit %freq Temp request without executing ORCA.

    This narrow producer emits a single thermochemistry temperature. Multiple
    blocks/temperatures and implicit defaults cannot supply explicit evidence.
    """
    temperature = normalize_thermochemistry_temperature(temperature_K)
    input_path = Path(input_path)
    if not input_path.is_file():
        raise ValueError("Requested-temperature thermochemistry input evidence is missing")
    data = input_path.read_bytes()
    text = data.decode("utf-8", errors="replace")
    keyword_lines = " ".join(re.findall(r"(?m)^\s*!([^\n]*)", text))
    if not re.search(r"\b(?:Freq|AnFreq|NumFreq)\b", keyword_lines, flags=re.IGNORECASE):
        raise ValueError("Thermochemistry temperature evidence requires a frequency input")
    blocks = re.findall(r"%freq\b(.*?)\bend\b", text, flags=re.IGNORECASE | re.DOTALL)
    if len(blocks) != 1:
        raise ValueError("Thermochemistry requires exactly one explicit %freq temperature block")
    declarations = re.findall(r"\b(?:Temp|T)\s+([^\n#]+)", blocks[0], flags=re.IGNORECASE)
    if len(declarations) != 1 or not re.fullmatch(r"\s*[-+0-9.Ee]+\s*", declarations[0]):
        raise ValueError("Thermochemistry requires one temperature, not a grid or conflicting overrides")
    retained = normalize_thermochemistry_temperature(declarations[0].strip())
    if not math.isclose(retained, temperature, rel_tol=1e-14, abs_tol=1e-10):
        raise ValueError("Retained frequency input temperature differs from the requested temperature")
    return {
        "status": "matched", "source_input": str(input_path),
        "source_input_sha256": hashlib.sha256(data).hexdigest(),
        "requested_temperature_K": temperature, "input_temperature_K": retained,
        "orca_control": "%freq Temp", "temperature_count": 1,
    }


def create_orca_input(
    xyz_file: Path,
    charge: int,
    multiplicity: int,
    opt: bool = False,
    freq: bool = False,
    keepdens: bool = False,
    label: str = "job",
    ncores: int = 1,      # number of CPU cores
    use_goat: bool = False,  # if True, generate GOAT/xTB input
    b97: bool = False, # if true, use b973c
    method_keywords: list[str] | None = None,
    preserve_existing: bool = False,
    thermochemistry_temperature_K: float | None = None,
    native_settings: NativeJobSettings | None = None,
) -> Path:
    """
    Generate an ORCA input file.
    If use_goat=True, generates a GOAT input using xTB as the method.

    Args:
        xyz_file: Path to initial geometry file.
        charge: Molecular charge.
        multiplicity: Spin multiplicity.
        opt: Add optimization keyword.
        freq: Add frequency calculation keyword.
        keepdens: Add KeepDens keyword.
        label: Output file base name.
        ncores: Number of CPU cores.
        use_goat: If True, generate GOAT/xTB input.
        b97: If true, use b97-3c
        thermochemistry_temperature_K: Explicit single thermochemistry temperature
            for Freq only. None preserves the legacy ORCA default input bytes.

    Returns:
        Path to the generated ORCA input file.

    Raises:
        XTBNotFoundError: if use_goat=True but xTB executable is not found.
        FileNotFoundError: if xyz_file does not exist.
    """

    if not xyz_file.exists():
        raise FileNotFoundError(f"XYZ file not found: {xyz_file}")

    if ncores < 1:
        raise ValueError("ncores must be at least 1")
    temperature = None
    if thermochemistry_temperature_K is not None:
        if not freq or use_goat:
            raise ValueError("Explicit thermochemistry temperature requires a frequency job, not GOAT")
        temperature = normalize_thermochemistry_temperature(thermochemistry_temperature_K)

    # Keep all ORCA input and output files with the geometry that spawned them.
    inp_file = xyz_file.parent / f"{label}.inp"
    lines = []

    # Method and basis / keywords
    if use_goat:
        try:
            from src.orca_runner import find_xtb
            find_xtb()
        except RuntimeError as error:
            raise XTBNotFoundError(
                "GOAT requires xTB, but no executable was found in the active Python environment or PATH. "
                "Install xTB or set STORCA_XTB_BIN."
            ) from error
        keywords = ["GOAT", "xTB"]
    elif method_keywords:
        keywords = list(method_keywords)
        if opt:
            keywords.append("Opt")
        if freq:
            keywords.append("Freq")
        if keepdens:
            keywords.append("KeepDens")
    elif b97:
        keywords = ["B97-3c"]
        if opt:
            keywords.append("Opt")
        if freq:
            keywords.append("Freq")
        if keepdens:
            keywords.append("KeepDens")
    else:
        keywords = ["B3LYP", "def2-SVP", "NoAutoStart"]
        if opt:
            keywords.append("Opt")
        if freq:
            keywords.append("Freq")
        if keepdens:
            keywords.append("KeepDens")

    lines.append("! " + " ".join(keywords))

    # PAL block for parallel execution
    lines.append(f"%pal\n  nprocs {ncores}\nend")
    if temperature is not None:
        # ORCA 6.1 manual: Frequencies keyword list, %freq Temp.
        # One T avoids ambiguity in downstream scalar thermochemistry parsing.
        lines.append(f"%freq\n  Temp {temperature:.15g}\nend")

    # Coordinates
    lines.append(f"* xyz {charge} {multiplicity}")

    with xyz_file.open() as f:
        xyz_lines = f.readlines()
        # Skip first two lines ONLY if they are atom count + comment
        try:
            int(xyz_lines[0].strip())
            start_idx = 2
        except (ValueError, IndexError):
            start_idx = 0
        lines.extend([line.strip() for line in xyz_lines[start_idx:] if line.strip()])

    lines.append("*")

    input_text = apply_native_job_settings("\n".join(lines), native_settings)
    if preserve_existing and inp_file.exists():
        if inp_file.read_text() != input_text:
            raise RuntimeError(f"Retained ORCA input differs; refusing to overwrite it: {inp_file}")
    else:
        inp_file.write_text(input_text)

    return inp_file


def _orca_method_line(method_keywords: list[str] | None, *job_keywords: str) -> str:
    """Return one deterministic ORCA simple-keyword line."""
    method = list(method_keywords or ["B3LYP", "def2-SVP", "NoAutoStart"])
    return "! " + " ".join([*method, *job_keywords])


def _write_orca_xyzfile_job(
    xyz_file: Path,
    *,
    label: str,
    charge: int,
    multiplicity: int,
    ncores: int,
    keyword_line: str,
    blocks: list[str] | None = None,
    native_settings: NativeJobSettings | None = None,
) -> Path:
    xyz_file = Path(xyz_file)
    if not xyz_file.is_file():
        raise FileNotFoundError(f"XYZ file not found: {xyz_file}")
    if ncores < 1:
        raise ValueError("ncores must be at least 1")
    path = xyz_file.parent / f"{label}.inp"
    lines = [keyword_line, f"%pal\n  nprocs {ncores}\nend", *(blocks or []),
             f"* xyzfile {charge} {multiplicity} {xyz_file.name}"]
    text = apply_native_job_settings("\n".join(lines) + "\n", native_settings)
    if path.exists():
        if path.read_text() == text:
            return path
        raise RuntimeError(f"Conflicting retained ORCA input: {path}")
    with path.open("x") as stream:
        stream.write(text)
    return path



def create_orca_optimization_recovery_input(
    xyz_file: Path,
    *,
    charge: int,
    multiplicity: int,
    label: str = "opt",
    ncores: int = 1,
    max_iterations: int = 300,
    coordinate_system: str = "redundant",
    calculate_hessian: bool = True,
    recalculate_hessian_every: int | None = None,
    trust_radius: float | None = None,
    method_keywords: list[str] | None = None,
) -> Path:
    """Create one explicit, append-only minimum-optimization recovery job.

    The options are deliberately limited to documented ORCA optimizer
    controls.  They are scientific inputs and therefore belong in the caller's
    retained recovery contract and cache identity.
    """
    if max_iterations < 1:
        raise ValueError("max_iterations must be positive")
    normalized_coordinate_system = str(coordinate_system).strip().casefold()
    if normalized_coordinate_system not in {"redundant", "cartesian"}:
        raise ValueError("coordinate_system must be redundant or cartesian")
    if recalculate_hessian_every is not None and recalculate_hessian_every < 1:
        raise ValueError("recalculate_hessian_every must be positive when supplied")
    if trust_radius is not None and not 0.0 < float(trust_radius) <= 1.0:
        raise ValueError("trust_radius must be in (0, 1] when supplied")
    lines = [
        "%geom",
        f"  MaxIter {int(max_iterations)}",
        f"  CoordSys {normalized_coordinate_system}",
        "  CartFallback true",
    ]
    if calculate_hessian:
        lines.append("  Calc_Hess true")
    if recalculate_hessian_every is not None:
        lines.append(f"  Recalc_Hess {int(recalculate_hessian_every)}")
    if trust_radius is not None:
        lines.append(f"  Trust {float(trust_radius):.8f}")
    lines.append("end")
    return _write_orca_xyzfile_job(
        xyz_file,
        label=label,
        charge=charge,
        multiplicity=multiplicity,
        ncores=ncores,
        keyword_line=_orca_method_line(method_keywords, "TightSCF", "Opt"),
        blocks=["\n".join(lines)],
    )


def create_orca_environment_refinement_input(
    xyz_file: Path,
    *,
    interactions: list[dict],
    charge: int,
    multiplicity: int,
    label: str = "environment-refine",
    ncores: int = 1,
    max_iterations: int = 120,
    constrain_angles: bool = True,
    method_keywords: list[str] | None = None,
) -> Path:
    """Create a DFT optimization that preserves explicit H-bond coordinates.

    Constraints define the environment during optimization only.  Frequencies
    must be evaluated in a separate input without this ``%geom`` block.
    """
    if max_iterations < 1 or not interactions:
        raise ValueError("Environment refinement needs interactions and positive MaxIter")
    constraints = []
    for interaction in interactions:
        donor = int(interaction["donor_atom"])
        hydrogen = int(interaction["donor_hydrogen"])
        acceptor = int(interaction["acceptor_atom"])
        distance = float(interaction["h_bond_distance_angstrom"])
        angle = float(interaction["donor_h_acceptor_angle_degrees"])
        if min(donor, hydrogen, acceptor) < 0 or not 0.5 < distance < 5.0 or not 30.0 < angle <= 180.0:
            raise ValueError("Invalid environment-refinement interaction geometry")
        constraints.append(f"    {{ B {hydrogen} {acceptor} {distance:.8f} C }}")
        if constrain_angles:
            # ORCA's redundant-coordinate optimizer treats near-linear bends
            # specially and only permits freezing their current value.
            constraints.append(
                f"    {{ A {donor} {hydrogen} {acceptor} C }}"
                if angle >= 170.0 else
                f"    {{ A {donor} {hydrogen} {acceptor} {angle:.8f} C }}"
            )
    geom = "\n".join([
        "%geom", f"  MaxIter {max_iterations}", "  Constraints",
        *constraints, "  end", "end",
    ])
    return _write_orca_xyzfile_job(
        xyz_file, label=label, charge=charge, multiplicity=multiplicity, ncores=ncores,
        keyword_line=_orca_method_line(method_keywords, "TightSCF", "Opt"), blocks=[geom],
    )


def create_orca_gradient_input(
    xyz_file: Path, *, charge: int, multiplicity: int, label: str = "gradient",
    ncores: int = 1, method_keywords: list[str] | None = None,
    point_charge_file: Path | None = None,
    maxcore_mb_per_rank: int | None = None,
) -> Path:
    """Create an unrestrained analytic-gradient job for a retained geometry."""
    blocks = []
    if maxcore_mb_per_rank is not None:
        if type(maxcore_mb_per_rank) is not int or maxcore_mb_per_rank < 1:
            raise ValueError("Gradient maxcore must be a positive integer")
        blocks.append(f"%maxcore {maxcore_mb_per_rank}")
    if point_charge_file is not None:
        point_charge_file = Path(point_charge_file)
        if not point_charge_file.is_file():
            raise FileNotFoundError(f"Point-charge file not found: {point_charge_file}")
        if point_charge_file.parent.resolve() != Path(xyz_file).parent.resolve():
            raise ValueError("Gradient geometry and point-charge file must share one directory")
        blocks.append(f'%pointcharges "{point_charge_file.name}"')
    return _write_orca_xyzfile_job(
        xyz_file, label=label, charge=charge, multiplicity=multiplicity, ncores=ncores,
        keyword_line=_orca_method_line(method_keywords, "TightSCF", "EnGrad"),
        blocks=blocks,
    )
