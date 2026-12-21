"""SMILES to an auditable, bounded gas experiment. No reference model imports."""

from __future__ import annotations

import fcntl
import json
import math
from dataclasses import asdict
from pathlib import Path

from .gas_decisions import select
from .gas_native import (
    BUDGET,
    GUARDS,
    KIND_CAPS,
    METHOD,
    XTB,
    Exhausted,
    Jobs,
    Rejected,
    frequency_result,
    geometry_result,
    match_fragments,
)
from .gas_search import _maps, _motions, duplicate, identity, plan
from .gas_study import mirror_coverage, series
from .gas_thermo import EH
from .ir_contracts import sha256_file
from .ir_render import _write_artifacts
from .runs import create_run_directory
from .xtb_sampling import _xyz_text


def encode(data):
    return (json.dumps(data, indent=2, allow_nan=False, ensure_ascii=False) + "\n").encode()


def _policy():
    return dict(
        method=METHOD,
        xtb=XTB,
        caps=KIND_CAPS,
        guards=GUARDS,
        budget={**asdict(BUDGET), "allowed_kinds": list(BUDGET.allowed_kinds)},
        standard_Pa=101325,
        optimization="TightOpt",
        frequencies="analytic RRHO unscaled",
        domain="ideal gas, singlet M and D",
    )


def _conditions(initial, overrides):
    settings = dict(
        temperatures=[298.0],
        pressures=[0.01, 0.1, 1.0],
        loadings=None,
        path_mm=130.0,
        area_sd=None,
        max_area=None,
        width=None,
        resolution=None,
        focus=None,
    )
    if initial:
        settings.update(initial)
    if overrides.get("pressures") is not None or overrides.get("loadings") is not None:
        settings.update(pressures=None, loadings=None)
    settings.update({k: v for k, v in overrides.items() if v is not None})
    t, p, l = (settings[k] for k in ("temperatures", "pressures", "loadings"))
    if (p is None) == (l is None):
        raise ValueError("Choose species pressures or monomer-equivalent loadings")
    v = p if p is not None else l
    if (
        not t
        or not v
        or len(t) * len(v) > 100
        or len(t) > 12
        or any(len(set(x)) != len(x) for x in (t, v))
        or not all(1 <= a <= 5000 and round(a, 2) == a for a in t)
        or not all(1e-12 <= a <= 1e3 for a in v)
    ):
        raise ValueError(
            "Use unique positive controls up to 1000, 1–5000 K (0.01 K steps), "
            "at most 12 temperatures and 100 conditions"
        )
    for key in ("area_sd", "max_area", "path_mm"):
        if settings[key] is not None and not 0 < settings[key] < math.inf:
            raise ValueError(f"{key} must be positive and finite")
    if settings["width"] is not None:
        if settings["resolution"] is None:
            settings["resolution"] = 0.5
        w, r = settings["width"], settings["resolution"]
        if not (0.1 <= w <= 100 and 0.1 <= r <= 100 and r / min(w / 8, r / 5, 1) <= 200):
            raise ValueError("Width and resolution must be 0.1–100 cm⁻¹ with moderate contrast")
    elif settings["resolution"] is not None:
        raise ValueError("Instrument resolution requires --assume-width")
    return settings


def _prepare(root, smiles, resume, options):
    path = root / "manifest.json"
    if resume:
        if not path.is_file() or (root / "manifest.sha256").read_text().strip() != sha256_file(path):
            raise ValueError("Missing or changed original gas association plan")
        manifest = json.loads(path.read_text())
        if (
            manifest["schema_version"] != 1
            or manifest["policy"] != _policy()
            or manifest["search"]["smiles"] != identity(smiles)[0]
        ):
            raise ValueError("Plan, molecule or native policy mismatch")
        settings = _conditions(manifest["conditions"], options)
    else:
        if any(p.name != ".gas.lock" for p in root.iterdir()):
            raise ValueError("Choose an empty output directory or use --resume")
        settings = _conditions(None, options)
        search = plan(smiles)
        manifest = {
            "schema_version": 1,
            "policy": _policy(),
            "conditions": settings,
            "search": search,
            "search_source_sha256": sha256_file(Path(__file__).with_name("gas_search.py")),
        }
        _write_artifacts(root, {"manifest.json": encode(manifest)})
        _write_artifacts(root, {"manifest.sha256": (sha256_file(path) + "\n").encode()})
    s = manifest["search"]
    _write_artifacts(
        root / "seeds",
        {
            r["id"] + ".xyz": _xyz_text(
                s["symbols"] * r["size"], r["xyz"], "unverified " + r["motif"]
            ).encode()
            for r in s["candidates"]
        },
    )
    return manifest, settings


def _minima(jobs, search, native_t, report, focus):
    mol = identity(search["smiles"])[1]
    maps = _maps(mol)
    symbols = search["symbols"]
    rejected = report["rejections"]

    def reject(row, stage, reason):
        rejected.append({"id": row["id"], "stage": stage, "reason": str(reason)})
        jobs.progress(f"{row['id']} {stage} excluded · {reason}")

    def optimize(candidates, kind, size):
        motions = _motions(maps, size)
        distinct = []
        for row in candidates:
            try:
                out, product = jobs.run(row, kind, symbols, native_t)
            except Exhausted as error:
                reject(row, kind, error)
                continue
            try:
                updated = geometry_result(out, product, symbols * size, mol, size, kind)
            except Rejected as error:
                reject(row, kind, error)
                continue
            prior = duplicate(updated["xyz"], distinct, motions)
            item = dict(row, **updated)
            report["structures"][kind].append(item)
            if prior:
                reject(row, kind, "duplicate " + prior)
            else:
                distinct.append(item)
                yield item

    accepted = report["minima"]
    for size, label in ((1, "monomer"), (2, "dimer")):
        screened = list(optimize([r for r in search["candidates"] if r["size"] == size], "xtb", size))
        allocation = select(screened, native_t, focus=focus, symbols=symbols)
        report["allocation"][label] = allocation
        chosen = allocation["selected"]
        for row in screened:
            if row["id"] not in chosen:
                reject(row, "allocation", "outside refinement budget")
        options = [next(r for r in screened if r["id"] == key) for key in chosen]
        # Verify each distinct geometry before committing to another optimization.
        # A dissociated, duplicate or unbound candidate leaves its frequency slot free.
        for row in optimize(options, "opt", size):
            if size == 2:
                bound = (
                    row["energy_Eh"] - 2 * min(r["energy_Eh"] for r in accepted if r["size"] == 1)
                ) * EH
                if bound >= 0:
                    reject(row, "binding", f"Electronic binding {bound:g} kJ/mol is nonnegative")
                    continue
            try:
                out, product = jobs.run(row, "freq", symbols, native_t)
            except Exhausted as error:
                reject(row, "freq", error)
                continue
            try:
                verified = frequency_result(out, product, mol, row, native_t)
            except Rejected as error:
                reject(row, "freq", error)
                continue
            if size == 2:
                bound = (
                    verified["energy_Eh"] - 2 * min(r["energy_Eh"] for r in accepted if r["size"] == 1)
                ) * EH
                if bound >= 0:
                    reject(row, "binding", "Unbound after electronic energy replay")
                    continue
                verified["binding_kJ_mol"] = bound
            accepted.append(verified)
        if not any(row["size"] == size for row in accepted):
            report.update(
                status="insufficient_evidence",
                reason=f"No admissible {label} minimum. Association remains unresolved.",
            )
            return
    report["mirror_coverage"] = mirror_coverage(mol, accepted)
    match_fragments(mol, accepted)
    report["status"] = "minima_verified"


def _spending(jobs):
    state = jobs.runtime.snapshot()
    attempts = state["attempts"]
    by_id = {}
    for a in attempts:
        key = Path(a["cwd"]).parents[1].name
        stats = by_id.setdefault(key, {"calls": 0, "core_seconds": 0.0, "refinement_core_seconds": 0.0})
        stats["calls"] += 1
        seconds = a.get("allocated_core_seconds", a["timeout_seconds"])
        stats["core_seconds"] += seconds
        if a["kind"] != "xtb":
            stats["refinement_core_seconds"] += seconds
    return {
        "invocations": len(attempts),
        "by_candidate": by_id,
        "charged_seconds": state["charged_seconds"],
        "allocated_core_seconds": sum(
            a.get("allocated_core_seconds", a["timeout_seconds"]) for a in attempts
        ),
        "reused_attempts": jobs.reused,
        "failed_attempts": [
            a["number"] for a in attempts if a["status"] == "failed" or a["number"] in jobs.aborted
        ],
        "orca_error_termination_with_zero_exit": jobs.aborted,
        "unresolved_attempts": [a["number"] for a in attempts if a["status"] == "running"],
        "peak_sampled_rss": max((a.get("peak_sampled_rss", 0) for a in attempts), default=0),
        "ledger_sha256": sha256_file(jobs.runtime.path),
    }


def run_study(smiles, directory, *, compute=False, resume=False, progress=print, **options):
    """Resume with the original Hamiltonian and frequency temperature, reweight at user conditions."""
    root = Path(directory).resolve()
    if not resume:
        root.mkdir(exist_ok=True, parents=True)
    with (root / ".gas.lock").open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError("Another process owns this gas experiment") from error
        manifest, settings = _prepare(root, smiles, resume, options)
        search = manifest["search"]
        progress(
            f"{search['smiles']} · ideal gas · {len(search['candidates'])} candidate structures · {root}"
        )
        for row in search["candidates"]:
            progress(f"  {row['id']}  {row['motif']} seed")
        if not compute and not resume:
            progress(
                "No native work. Maximum 10 xTB, 4 ORCA optimizations, 4 frequencies, "
                "one core, 2 h native time. Inspect manifest.json and seeds/."
            )
            return search, root
        path = root / "manifest.json"
        if (root / "jobs").exists() and not (root / "ledger.json").is_file():
            raise ValueError("Lost calculation ledger. Cannot establish remaining budget.")
        if not compute and not (root / "ledger.json").is_file():
            raise ValueError("Planning only. --compute --resume is required to launch calculations.")
        folder = create_run_directory(root / "reports", "analysis")
        report = {
            "schema_version": 1,
            "kind": "automatic_gas_association",
            "smiles": search["smiles"],
            "symbols": search["symbols"],
            "conditions": settings,
            "original_conditions": manifest["conditions"],
            "species_order": ["monomer", "dimer"],
            "manifest_sha256": sha256_file(path),
            "status": "insufficient_evidence",
            "structures": {"xtb": [], "opt": []},
            "minima": [],
            "rejections": [],
            "allocation": {},
            "implementation_sha256": {
                p.name: sha256_file(p) for p in sorted(Path(__file__).parent.glob("gas_*.py"))
            },
            "limitations": [
                "Restricted singlet assumed. No independent ground-state or wavefunction stability test.",
                "Bounded force-field and xTB search. Other minima and higher aggregates can be missed.",
                "Ideal vapor equilibrium only. No phase, condensation or equilibration test.",
                "Method and basis errors, weak binding and dispersion can change the minimum order.",
                "Rigid rotors, geometry-derived proper symmetry, explicit minima only. Internal rotors unresolved.",
                "Harmonic dipole response. Neither anharmonic contours nor absolute accuracy established.",
                "Stress scenarios are not probability intervals. Unseen structures are outside these scenarios.",
            ],
        }
        jobs = None
        try:
            if search["status"] != "planned":
                report["reason"] = "No dimer poses. Equilibrium unresolved."
            else:
                jobs = Jobs(root, path, progress, allow_launch=compute)
                _minima(
                    jobs,
                    search,
                    manifest["conditions"]["temperatures"][0],
                    report,
                    manifest["conditions"]["focus"],
                )
            if report["status"] == "minima_verified":
                from .gas_products import products

                report["series"] = series(
                    report["minima"],
                    settings["temperatures"],
                    settings["pressures"] or settings["loadings"],
                    by_loading=settings["loadings"] is not None,
                    mirrors=report["mirror_coverage"],
                    **{k: settings[k] for k in ("path_mm", "area_sd", "max_area", "focus")},
                )
                products(report, folder)
                report["status"] = "conditional_estimate"
        except (Exception, KeyboardInterrupt) as error:
            report.update(
                status="interrupted" if isinstance(error, KeyboardInterrupt) else "evidence_failure",
                reason=f"{type(error).__name__} · {error}",
            )
            raise
        finally:
            for minimum in report["minima"]:
                minimum.pop("_q", None)
            if jobs is not None:
                report["spending"] = _spending(jobs)
                for block in report.get("series", []):
                    for key, costs in report["spending"]["by_candidate"].items():
                        omission = block["scenarios"].get("omit_" + key)
                        if omission and costs["refinement_core_seconds"] > 0:
                            change = omission["max_change_in_total_decadic_area_cm_1"]
                            if change is not None:
                                omission["absolute_area_change_per_refinement_core_hour"] = (
                                    3600 * change / costs["refinement_core_seconds"]
                                )
            _write_artifacts(folder, {"study.json": encode(report)})
            progress(f"{report['status']} · {folder / 'study.json'}")
        return report, folder
