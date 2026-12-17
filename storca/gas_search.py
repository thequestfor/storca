"""Bounded molecular and intermolecular poses for unrestrained vapor searches."""

from __future__ import annotations

import math
from itertools import combinations_with_replacement, product

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolTransforms

from .cluster_ir import _axis_rotation, _interaction_sites, _rotation_between

SEED = 417
# Study limits are per new molecule, independent of the observations and reference models.
MAX_EMBEDDINGS, MAX_TRIALS, MAX_MONOMERS, MAX_PAIRS = 24, 512, 2, 8


def _unit(v):
    norm = np.linalg.norm(v)
    if norm < 1e-8:
        raise ValueError("Degenerate direction")
    return v / norm


def identity(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if not mol or not mol.GetNumAtoms() or len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Supply one connected molecular SMILES")
    for a in mol.GetAtoms():
        if a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope():
            raise ValueError("Only neutral, closed-shell natural-isotope monomers without formal charges")
        if a.GetSymbol() not in {"H", "C", "N", "O", "F", "Cl", "S"}:
            raise ValueError("Element outside current organic vapor search")
        a.SetAtomMapNum(0)
    if any(str(s.specified) != "Specified" for s in Chem.FindPotentialStereo(mol)):
        raise ValueError("Specify all potential stereocenters and double-bond stereochemistry")
    canonical = Chem.MolToSmiles(mol, isomericSmiles=True)
    explicit = Chem.AddHs(Chem.MolFromSmiles(canonical))
    if not 3 <= explicit.GetNumAtoms() <= 24:
        raise ValueError("Current search requires 3–24 atoms including hydrogen")
    return canonical, explicit


def _maps(mol):
    # Explicit H maps include methyl permutations. Never silently truncate a symmetry orbit.
    matches = mol.GetSubstructMatches(mol, uniquify=False, useChirality=True, maxMatches=129)
    if not matches or len(matches) > 128:
        raise ValueError("Molecular permutation search exceeds current bound")
    return np.array(matches, dtype=int)


def _motions(maps, count):
    if count == 1:
        return maps
    n = maps.shape[1]
    pairs = np.hstack((np.repeat(maps, len(maps), axis=0), n + np.tile(maps, (len(maps), 1))))
    return np.vstack((pairs, (pairs + n) % (2 * n)))


def fit_errors(a, b, motions, tolerance):
    """RMS errors under proper rotations and the graph permutations that can pass."""
    x = np.asarray(a) - np.mean(a, axis=0)
    y = np.asarray(b) - np.mean(b, axis=0)
    # The triangle inequality bounds the RMS error from below via radial differences.
    dr = np.linalg.norm(x, axis=1)[motions] - np.linalg.norm(y, axis=1)
    keep = np.mean(dr**2, axis=1) <= tolerance**2
    if not keep.any():
        return np.array([])
    movable = x[motions[keep]]
    u, _, vt = np.linalg.svd(movable.transpose(0, 2, 1) @ y)
    u[:, :, -1] *= np.sign(np.linalg.det(u @ vt))[:, None]
    return np.sqrt(np.mean(np.sum((movable @ (u @ vt) - y) ** 2, axis=2), axis=1))


def duplicate(coords, prior, motions, tolerance=0.12):
    return next(
        (
            row["id"]
            for row in prior
            if np.any(fit_errors(coords, row["xyz"], motions, tolerance) <= tolerance)
        ),
        None,
    )


def symmetry(mol, coords):
    """Count spatial proper rotations once, including operations exchanging monomers."""
    motions = _motions(_maps(mol), len(coords) // mol.GetNumAtoms())
    errors = fit_errors(coords, coords, motions, 0.05)
    counts = [int(np.sum(errors < t)) for t in (0.01, 0.025, 0.05)]
    if counts[0] != counts[-1]:
        raise ValueError(f"Rotational symmetry ambiguous at 0.01–0.05 Å RMSD ({counts})")
    return counts[1]


def _contacts(mol, coords):
    n = mol.GetNumAtoms()
    donors, acceptors = _interaction_sites(mol)
    hits = []
    for i, j in ((0, n), (n, 0)):
        for (d, h), a in product(donors, acceptors):
            vec = coords[j + a] - coords[i + h]
            if np.linalg.norm(vec) < 2.5 and _unit(vec) @ _unit(coords[i + h] - coords[i + d]) > 0.7071:
                hits.append([i + d, i + h, j + a])
    return hits


def validate(mol, xyz, count):
    """Check the expected atom order, intact graph, chirality and intermolecular distances."""
    x = np.asarray(xyz, dtype=float)
    n = mol.GetNumAtoms()
    if x.shape != (n * count, 3) or count not in (1, 2) or not np.isfinite(x).all():
        raise ValueError("Invalid coordinates or fragment count")
    pt = Chem.GetPeriodicTable()
    atoms = [a.GetAtomicNum() for a in mol.GetAtoms()]
    cov = np.array([pt.GetRcovalent(z) for z in atoms] * count)
    distances = np.linalg.norm(x[:, None] - x, axis=2)
    relative = distances / (cov[:, None] + cov)
    graph = np.kron(np.eye(count), Chem.GetAdjacencyMatrix(mol)).astype(bool)
    if (relative[graph] < 0.70).any() or (relative[graph] > 1.26).any():
        raise ValueError("Broken or implausible covalent bond")
    if (relative[~(graph | np.eye(len(x), dtype=bool))] < 1.18).any():
        raise ValueError("New bond or steric collision")
    if Chem.FindPotentialStereo(mol):
        for offset in range(0, len(x), n):
            copy = Chem.Mol(mol)
            conf = Chem.Conformer(n)
            for i, point in enumerate(x[offset : offset + n]):
                conf.SetAtomPosition(i, point)
            copy.RemoveAllConformers()
            copy.AddConformer(conf)
            Chem.AssignStereochemistryFrom3D(copy, replaceExistingTags=True)
            if Chem.MolToSmiles(Chem.RemoveHs(copy)) != Chem.MolToSmiles(Chem.RemoveHs(mol)):
                raise ValueError("Stereochemistry changed or unresolved")
    if count == 1:
        return {"contacts": [], "motif": "monomer"}
    radii = np.array([pt.GetRvdw(z) for z in atoms])
    vdw = distances[:n, n:] / (radii[:, None] + radii)
    if vdw.min() > 1.18:
        raise ValueError("Fragments dissociated")
    if vdw.min() < 0.48:
        raise ValueError("Interfragment clash")
    hits = _contacts(mol, x)
    motif = (
        "reciprocal"
        if len({d // n for d, h, a in hits}) == 2
        else "directed"
        if hits
        else "other contact"
    )
    return {"motif": motif, "contacts": hits, "closest_vdw_ratio": float(vdw.min())}


def _monomers(mol, rejected):
    params = AllChem.ETKDGv3()
    params.randomSeed, params.numThreads = SEED, 1
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=MAX_EMBEDDINGS, params=params))
    if not ids:
        raise ValueError("No ETKDG monomer seed found")
    # Explore a competing X-H orientation about a rotatable donor bond, even
    # when distance geometry strongly favors one intramolecular arrangement.
    donors, _ = _interaction_sites(mol)
    for idx, (d, h) in enumerate(donors):
        for neighbor in mol.GetAtomWithIdx(d).GetNeighbors():
            b = neighbor.GetIdx()
            if neighbor.GetAtomicNum() <= 1 or mol.GetBondBetweenAtoms(b, d).IsInRing():
                continue
            a = next((t.GetIdx() for t in neighbor.GetNeighbors() if t.GetIdx() != d), None)
            if a is not None:
                c = mol.GetConformer(ids[-1 - idx % len(ids)])
                rdMolTransforms.SetDihedralDeg(
                    c, a, b, d, h, rdMolTransforms.GetDihedralDeg(c, a, b, d, h) + 180
                )
    mmff = AllChem.MMFFGetMoleculeProperties(mol)
    candidates, unique = [], []
    maps = _maps(mol)
    for idx in ids:
        try:
            ff = (
                AllChem.MMFFGetMoleculeForceField(mol, mmff, confId=idx)
                if mmff is not None
                else AllChem.UFFGetMoleculeForceField(mol, confId=idx)
            )
            if ff is None or ff.Minimize(maxIts=800):
                raise ValueError("Force field did not converge")
            x = mol.GetConformer(idx).GetPositions()
            if np.linalg.matrix_rank(x - x.mean(axis=0), tol=1e-4) < 2:
                raise ValueError("Linear monomers require separate rotational treatment")
            validate(mol, x, 1)
            candidates.append((ff.CalcEnergy(), idx, x))
        except (ValueError, RuntimeError) as error:
            rejected.append({"seed": idx, "reason": str(error)})
    for energy, idx, x in sorted(candidates):
        prior = duplicate(x, unique, maps)
        if prior or len(unique) >= MAX_MONOMERS:
            rejected.append(
                {
                    "seed": idx,
                    "xyz": x.tolist(),
                    "force_field_kcal_mol": energy,
                    "reason": "duplicate " + prior if prior else "monomer budget",
                }
            )
        else:
            unique.append(
                {
                    "id": f"M{len(unique) + 1}",
                    "size": 1,
                    "xyz": x.tolist(),
                    "seed": idx,
                    "motif": "monomer",
                    "contacts": [],
                    "force_field_kcal_mol": energy,
                }
            )
    if not unique:
        raise ValueError("No admitted nonlinear monomer seed")
    return unique, "MMFF94" if mmff else "UFF"


def _paired(mol, x, y):
    """Place two rigid conformers by meeting one or both directed H-bond targets."""
    donors, acceptors = _interaction_sites(mol)
    # For reciprocal contacts rotate the entire second acceptor-to-donor-target
    # vector onto the first target-to-acceptor vector. Twist is still free.
    for (d, h), b in product(donors, acceptors):
        aim = x[h] + 1.8 * _unit(x[h] - x[d])
        for (e, k), a in product(donors, acceptors):
            if a == d or b == e:
                continue
            v = y[k] + 1.8 * _unit(y[k] - y[e]) - y[b]
            axis = x[a] - aim
            if min(np.linalg.norm(v), np.linalg.norm(axis)) < 0.2:
                continue
            rotation = _rotation_between(v, axis)
            # Start with opposing donor arms in one plane irrespective of the
            # input coordinate frame, then sample out-of-plane twists.
            unit = _unit(axis)
            arm = rotation @ (y[e] - y[b])
            goal = aim - x[d]
            arm -= unit * (arm @ unit)
            goal -= unit * (goal @ unit)
            start = math.atan2(np.cross(arm, goal) @ unit, arm @ goal)
            for phi in start + np.arange(12) * math.pi / 6:
                yield "paired", (y - y[b]) @ (_axis_rotation(axis, phi) @ rotation).T + aim
    for (d, h), b in product(donors, acceptors):
        u = _unit(x[h] - x[d])
        neighbors = [t.GetIdx() for t in mol.GetAtomWithIdx(b).GetNeighbors()]
        toward = y[neighbors].mean(axis=0) - y[b]
        if np.linalg.norm(toward) < 1e-6:
            continue
        axis = np.cross(u, np.eye(3)[np.argmin(abs(u))])
        for angle, twist in product((0, 40, -40), range(6)):
            rot = _axis_rotation(u, twist * math.pi / 3) @ _axis_rotation(axis, math.radians(angle))
            yield "directed", (y - y[b]) @ (rot @ _rotation_between(toward, u)).T + x[h] + 1.86 * u


def _surface(mol, x, y, rng):
    """Orient molecular dipoles and sample other approach directions on vdW contact."""
    radii = np.array([Chem.GetPeriodicTable().GetRvdw(a.GetAtomicNum()) for a in mol.GetAtoms()])
    AllChem.ComputeGasteigerCharges(mol)
    q = np.array([a.GetDoubleProp("_GasteigerCharge") for a in mol.GetAtoms()])
    a, b = x - x.mean(axis=0), y - y.mean(axis=0)
    dx, dy = q @ a, q @ b
    for i in range(18):
        if i < 6 and np.isfinite([dx, dy]).all() and min(np.linalg.norm(dx), np.linalg.norm(dy)) > 0.01:
            u = _unit(dx)
            # Head to tail and antiparallel side by side.
            axis = u if i < 3 else _unit(np.cross(u, np.eye(3)[np.argmin(abs(u))]))
            rot = _axis_rotation(u, (i % 3) * 2 * math.pi / 3) @ _rotation_between(dy, u if i < 3 else -u)
            kind = "dipole"
        else:
            axis = _unit(rng.normal(size=3))
            rot = _axis_rotation(_unit(rng.normal(size=3)), rng.uniform(0, 2 * math.pi))
            kind = "surface"
        moved = b @ rot.T
        delta = a[:, None] - moved
        along = delta @ axis
        square = (radii[:, None] + radii) ** 2 - np.sum(delta**2, axis=2) + along**2
        if (square > 0).any():
            step = np.max((along + np.sqrt(np.maximum(0, square)))[square > 0])
            yield kind, moved + axis * step + x.mean(axis=0)


def plan(smiles):
    canonical, mol = identity(smiles)
    rejected = []
    singles, field = _monomers(mol, rejected)
    rng = np.random.default_rng(SEED)
    pool, pairs = [], []
    generators = []
    for a, b in combinations_with_replacement(singles, 2):
        x, y = np.array(a["xyz"]), np.array(b["xyz"])
        for gen in (_paired(mol, x, y), _surface(mol, x, y, rng)):
            generators.append((a, b, x, gen))
    trials = 0
    while generators and trials < MAX_TRIALS:
        pending = []
        for a, b, x, gen in generators:
            if trials >= MAX_TRIALS:
                break
            pose = next(gen, None)
            if pose is None:
                continue
            pending.append((a, b, x, gen))
            trials += 1
            label, y = pose
            coords = np.vstack((x, y))
            try:
                check = validate(mol, coords, 2)
            except ValueError as error:
                rejected.append(
                    {
                        "trial": trials,
                        "parents": [a["id"], b["id"]],
                        "strategy": label,
                        "xyz": coords.tolist(),
                        "reason": str(error),
                    }
                )
                continue
            # A compact pose with directional contacts is a seed, never an energy.
            score = sum(
                max(0.0, 1.0 - abs(np.linalg.norm(coords[h] - coords[c]) - 1.8))
                for _, h, c in check["contacts"]
            )
            pool.append(
                {
                    "trial": trials,
                    "size": 2,
                    "parents": [a["id"], b["id"]],
                    "strategy": label,
                    "xyz": coords.tolist(),
                    **check,
                    "seed_score": round(float(score), 8),
                }
            )
        generators = pending
    # Round robin over motif and conformer pairs before repeating any class.
    motions = _motions(_maps(mol), 2)
    covered = {}
    while pool:

        def rank(p):
            key = (p["motif"], *p["parents"])
            return (covered.get(key, 0), -p["seed_score"], p["trial"])

        p = min(pool, key=rank)
        pool.remove(p)
        if len(pairs) >= MAX_PAIRS:
            rejected.extend(dict(item, reason="screen budget") for item in [p] + pool)
            break
        prior = duplicate(p["xyz"], pairs, motions, 0.24)
        if prior:
            rejected.append(dict(p, reason="duplicate " + prior))
            continue
        key = (p["motif"], *p["parents"])
        covered[key] = covered.get(key, 0) + 1
        pairs.append(dict(p, id=f"D{len(pairs) + 1}"))
    return {
        "smiles": canonical,
        "charge": 0,
        "multiplicity": 1,
        "symbols": [a.GetSymbol() for a in mol.GetAtoms()],
        "rdkit": rdBase.rdkitVersion,
        "seed": SEED,
        "force_field": field,
        "trials": trials,
        "candidates": singles + pairs,
        "rejections": rejected,
        "status": "planned" if pairs else "unresolved_no_poses",
    }
