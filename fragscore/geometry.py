"""Molecule construction, Tier-0 cut enumeration, H-capping, near-cut shells.

All geometry follows the spec conventions:
  - parent is embedded + MMFF pre-optimized here, then refined by xtb (level L0)
  - a single-bond cut (a1, a2) is split by BFS not crossing the cut bond
  - the dangling valence on the cut atom is restored with an H-cap placed along
    the original a1->a2 vector at a standard X-H length
  - the cap atom is tagged so downstream code can exclude it from every sum
"""
from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, BRICS

from . import validation as val

# Standard X-H bond lengths (Angstrom) by element of the cut atom.
_XH_LENGTH = {"C": 1.09, "N": 1.01, "O": 0.96, "S": 1.34, "P": 1.42, "F": 0.92,
              "Cl": 1.27, "Br": 1.41}
_DEFAULT_XH = 1.09


@dataclass
class Cut:
    """A single acyclic-single-bond cut (Tier-0 metadata)."""
    bond_idx: int
    a1: int                 # parent atom index
    a2: int                 # parent atom index
    is_rotatable: bool
    is_brics: bool
    is_recap: bool
    order: float            # parent bond order (1.0 for single)


@dataclass
class Fragment:
    """A capped fragment derived from one side of a cut."""
    mol: Chem.Mol
    frag_to_parent: dict[int, int]      # fragment atom idx -> parent atom idx
    cut_atom: int                       # fragment idx of the atom that lost a2
    cap_atom: int                       # fragment idx of the added cap H
    charge: int
    shell: dict[int, int] = field(default_factory=dict)  # heavy frag idx -> graph dist


def build_parent(smiles: str, seed: int = 0xC0FFEE) -> Chem.Mol:
    """SMILES -> 3D mol with explicit H, ETKDG embed, MMFF pre-optimization."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"could not parse SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        # fall back to random-coordinate embedding
        AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=seed)
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    return mol


def total_charge(mol: Chem.Mol) -> int:
    return sum(a.GetFormalCharge() for a in mol.GetAtoms())


def enumerate_cuts(mol: Chem.Mol, min_frag_heavy: int = 2) -> list[Cut]:
    """All acyclic single bonds between heavy atoms (Tier-0 candidate cuts).

    A bond is excluded if cutting it would leave a fragment with fewer than
    `min_frag_heavy` heavy atoms (default 2) — i.e. no trivial methyl/atom snips.
    """
    rot_smarts = Chem.MolFromSmarts("[!$(*#*)&!D1]-!@[!$(*#*)&!D1]")
    rot_bonds = {tuple(sorted(p)) for p in mol.GetSubstructMatches(rot_smarts)}
    brics_bonds = {tuple(sorted(b[0])) for b in BRICS.FindBRICSBonds(mol)}
    recap_bonds = val.recap_bonds(mol)
    total_heavy = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)

    cuts: list[Cut] = []
    for b in mol.GetBonds():
        if b.IsInRing():
            continue
        if b.GetBondType() != Chem.BondType.SINGLE:
            continue
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if a1.GetAtomicNum() == 1 or a2.GetAtomicNum() == 1:
            continue  # never cut X-H
        # minimum-fragment-size constraint (heavy atoms on the smaller side)
        side = _bfs_side(mol, a1.GetIdx(), (a1.GetIdx(), a2.GetIdx()))
        h_side = sum(1 for i in side if mol.GetAtomWithIdx(i).GetAtomicNum() > 1)
        if min(h_side, total_heavy - h_side) < min_frag_heavy:
            continue
        key = tuple(sorted((a1.GetIdx(), a2.GetIdx())))
        cuts.append(Cut(
            bond_idx=b.GetIdx(), a1=a1.GetIdx(), a2=a2.GetIdx(),
            is_rotatable=key in rot_bonds, is_brics=key in brics_bonds,
            is_recap=key in recap_bonds,
            order=b.GetBondTypeAsDouble(),
        ))
    return cuts


def _bfs_side(mol: Chem.Mol, start: int, blocked_bond: tuple[int, int]) -> set[int]:
    """Atoms reachable from `start` without crossing the cut bond."""
    blocked = frozenset(blocked_bond)
    seen = {start}
    q = deque([start])
    while q:
        cur = q.popleft()
        for nb in mol.GetAtomWithIdx(cur).GetNeighbors():
            j = nb.GetIdx()
            if {cur, j} == set(blocked) or j in seen:
                continue
            seen.add(j)
            q.append(j)
    return seen


def make_fragment(mol: Chem.Mol, a1: int, a2: int) -> Fragment:
    """Build the capped fragment containing a1 (cut bond a1-a2)."""
    conf = mol.GetConformer()
    keep = _bfs_side(mol, a1, (a1, a2))

    rw = Chem.RWMol()
    parent_to_frag: dict[int, int] = {}
    coords: list[np.ndarray] = []
    for pi in sorted(keep):
        pa = mol.GetAtomWithIdx(pi)
        na = Chem.Atom(pa.GetAtomicNum())
        na.SetFormalCharge(pa.GetFormalCharge())
        fi = rw.AddAtom(na)
        parent_to_frag[pi] = fi
        p = conf.GetAtomPosition(pi)
        coords.append(np.array([p.x, p.y, p.z]))

    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in keep and j in keep:
            rw.AddBond(parent_to_frag[i], parent_to_frag[j], b.GetBondType())

    # place the H-cap on the cut atom along the original a1->a2 vector
    cut_fi = parent_to_frag[a1]
    p1 = np.array(list(conf.GetAtomPosition(a1)))
    p2 = np.array(list(conf.GetAtomPosition(a2)))
    direction = p2 - p1
    direction /= (np.linalg.norm(direction) + 1e-12)
    sym = mol.GetAtomWithIdx(a1).GetSymbol()
    cap_pos = p1 + _XH_LENGTH.get(sym, _DEFAULT_XH) * direction
    cap_fi = rw.AddAtom(Chem.Atom(1))
    rw.AddBond(cut_fi, cap_fi, Chem.BondType.SINGLE)
    coords.append(cap_pos)

    frag = rw.GetMol()
    Chem.SanitizeMol(frag)
    conf_new = Chem.Conformer(frag.GetNumAtoms())
    for idx, xyz in enumerate(coords):
        conf_new.SetAtomPosition(idx, xyz.tolist())
    frag.AddConformer(conf_new, assignId=True)

    return Fragment(
        mol=frag,
        frag_to_parent={v: k for k, v in parent_to_frag.items()},
        cut_atom=cut_fi, cap_atom=cap_fi,
        charge=total_charge(frag),
    )


def near_cut_shell(frag: Fragment, radius: int = 2, lam: float = 1.0) -> dict[int, int]:
    """Heavy fragment atoms within `radius` bonds of the cut atom (cap excluded)."""
    mol = frag.mol
    dist = {frag.cut_atom: 0}
    q = deque([frag.cut_atom])
    while q:
        cur = q.popleft()
        if dist[cur] >= radius:
            continue
        for nb in mol.GetAtomWithIdx(cur).GetNeighbors():
            j = nb.GetIdx()
            if j not in dist:
                dist[j] = dist[cur] + 1
                q.append(j)
    shell = {i: d for i, d in dist.items()
             if i != frag.cap_atom and mol.GetAtomWithIdx(i).GetAtomicNum() > 1}
    frag.shell = shell
    return shell


def weight(g: int, lam: float = 1.0) -> float:
    return float(np.exp(-lam * g))
