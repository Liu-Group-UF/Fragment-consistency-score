"""Assemble the disruption vector and the Fragment Consistency Score (FCS).

Single-parent mode: every component is measured against one fixed parent, and
normalization is min-max *within that parent's candidate cuts*, so FCS ranks
cuts inside a molecule and is guaranteed to lie in (0, 1].
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from rdkit import Chem

from . import descriptors as dsc
from . import geometry as geo
from . import realizability as rz
from . import validation as val
from .xtb_runner import HARTREE_TO_KCAL, XtbResult, mol_to_xyz_arrays, run_xtb

# modality -> raw component names that feed it (combined after within-parent norm)
MODALITIES = {
    # elec measures DISRUPTION of retained electronics only. The cut-bond order
    # (wbo_cut) was dropped: it is a static property of the severed bond, not a
    # parent->fragment disruption, and it imported the very WBO signal FCS is meant
    # to be orthogonal to (OpenFF). Removing it deepened the RECAP/BRICS anti-
    # correlation, sharpened OpenFF orthogonality toward 0.5, and improved held-out
    # property-drift prediction (Track A) on all three databases.
    "elec":     ["d_wbo", "d_charge"],
    "energy":   ["dE_frag_abs"],
    "geom":     ["rmsd", "dE_relax"],
    "steric":   ["d_steric"],
    "manifold": ["d_env"],
}
PER_SIDE = {"d_wbo", "d_charge", "rmsd", "dE_relax", "d_steric", "d_env"}

# Physical scales for absolute normalization (norm="absolute"): each raw component
# x is mapped to a disruption in [0,1) via x/(x+scale) (so x=scale -> 0.5). Tuned
# as rough first guesses; override via the `scales` argument.
DEFAULT_SCALES = {
    "d_wbo": 0.10,        # Wiberg bond-order shift
    "d_charge": 0.05,     # partial charge shift (e)
    "dE_frag_abs": 20.0,  # hydrogenolysis energy (kcal/mol)
    "rmsd": 0.30,         # retained-atom RMSD (Angstrom)
    "dE_relax": 10.0,     # strain released (kcal/mol)
    "d_steric": 10.0,     # %Vbur change (percentage points)
    "d_env": 0.10,        # SOAP environment shift (1 - cosine)
}

_H2_ENERGY: float | None = None


def h2_energy() -> float:
    global _H2_ENERGY
    if _H2_ENERGY is None:
        res = run_xtb(["H", "H"], np.array([[0, 0, 0], [0, 0, 0.74]]), opt=True)
        _H2_ENERGY = res.energy
    return _H2_ENERGY


@dataclass
class ParentContext:
    name: str
    mol: Chem.Mol                 # geometry = xtb-optimized (level L0)
    energy: float                 # E(P), Hartree
    wbo: dict
    charges: np.ndarray
    coords: np.ndarray
    symbols: list[str]
    species: list[str]
    soap: object
    soap_rows: np.ndarray         # SOAP for every parent atom
    vbur: dict[int, float] = field(default_factory=dict)  # cached per center


def build_parent_context(name: str, smiles: str, radius: int = 2) -> ParentContext:
    mol = geo.build_parent(smiles)
    syms, xyz = mol_to_xyz_arrays(mol)
    res = run_xtb(syms, xyz, charge=geo.total_charge(mol), opt=True)
    # adopt the xtb-optimized geometry as the reference R^P
    conf = mol.GetConformer()
    for i, p in enumerate(res.coords):
        conf.SetAtomPosition(i, [float(p[0]), float(p[1]), float(p[2])])
    syms, xyz = mol_to_xyz_arrays(mol)
    species = sorted(set(syms))
    soap = dsc.build_soap(species)
    rows = dsc.soap_rows(soap, syms, xyz, centers=list(range(len(syms))))
    return ParentContext(name=name, mol=mol, energy=res.energy, wbo=res.wbo,
                         charges=res.charges, coords=xyz, symbols=syms,
                         species=species, soap=soap, soap_rows=rows)


def _side_components(ctx: ParentContext, frag: geo.Fragment, radius: int,
                     lam: float) -> tuple[dict, float]:
    """Per-side raw components + context energy (Hartree)."""
    shell = geo.near_cut_shell(frag, radius=radius, lam=lam)
    fsyms, fxyz = mol_to_xyz_arrays(frag.mol)
    sp = run_xtb(fsyms, fxyz, charge=frag.charge, opt=False)
    op = run_xtb(fsyms, fxyz, charge=frag.charge, opt=True)

    f2p = frag.frag_to_parent

    # --- electronic: WBO shift on retained near-cut bonds ---
    num = den = 0.0
    for b in frag.mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in shell and j in shell:
            w = geo.weight(min(shell[i], shell[j]), lam)
            wf = sp.wbo.get(tuple(sorted((i, j))), 0.0)
            wp = ctx.wbo.get(tuple(sorted((f2p[i], f2p[j]))), 0.0)
            num += w * (wf - wp) ** 2
            den += w
    d_wbo = float(np.sqrt(num / den)) if den > 0 else 0.0

    # --- electronic: partial-charge shift on retained atoms ---
    num = den = 0.0
    for fi, g in shell.items():
        w = geo.weight(g, lam)
        num += w * (sp.charges[fi] - ctx.charges[f2p[fi]]) ** 2
        den += w
    d_charge = float(np.sqrt(num / den)) if den > 0 else 0.0

    # --- geometric: RMSD of retained heavy atoms after relaxation ---
    relaxed = np.array(op.coords)
    shell_idx = list(shell.keys())
    P = relaxed[shell_idx]
    Q = ctx.coords[[f2p[i] for i in shell_idx]]
    rmsd = dsc.kabsch_rmsd(P, Q)
    dE_relax = (sp.energy - op.energy) * HARTREE_TO_KCAL  # >= 0, strain released

    # --- steric: %Vbur change at the cut atom ---
    a_parent = f2p[frag.cut_atom]
    if a_parent not in ctx.vbur:
        ctx.vbur[a_parent] = dsc.percent_buried_volume(ctx.symbols, ctx.coords, a_parent)
    vbur_frag = dsc.percent_buried_volume(fsyms, fxyz, frag.cut_atom)
    d_steric = abs(ctx.vbur[a_parent] - vbur_frag)

    # --- manifold: SOAP environment shift on retained atoms ---
    frag_rows = dsc.soap_rows(ctx.soap, fsyms, fxyz, centers=shell_idx)
    num = den = 0.0
    for k, fi in enumerate(shell_idx):
        w = geo.weight(shell[fi], lam)
        sim = dsc.cosine(frag_rows[k], ctx.soap_rows[f2p[fi]])
        num += w * (1.0 - sim)
        den += w
    d_env = float(num / den) if den > 0 else 0.0

    return ({"d_wbo": d_wbo, "d_charge": d_charge, "rmsd": rmsd,
             "dE_relax": dE_relax, "d_steric": d_steric, "d_env": d_env},
            sp.energy)


def evaluate_cut(ctx: ParentContext, cut: geo.Cut, radius: int = 2,
                 lam: float = 1.0) -> dict:
    """Raw (pre-normalization) components for one cut, sides aggregated by max."""
    f1 = geo.make_fragment(ctx.mol, cut.a1, cut.a2)
    f2 = geo.make_fragment(ctx.mol, cut.a2, cut.a1)
    c1, e1 = _side_components(ctx, f1, radius, lam)
    c2, e2 = _side_components(ctx, f2, radius, lam)

    rec = {k: max(c1[k], c2[k]) for k in PER_SIDE}            # weakest-link
    rec["wbo_cut"] = ctx.wbo.get(tuple(sorted((cut.a1, cut.a2))), 0.0)
    dE_frag = (e1 + e2 - ctx.energy - h2_energy()) * HARTREE_TO_KCAL
    rec["dE_frag"] = dE_frag
    rec["dE_frag_abs"] = abs(dE_frag)
    # orthogonal synthesizability axis + independent bond-character ground truth
    rec.update(rz.fragment_realizability([f1.mol, f2.mol]))
    rec["category"] = val.bond_category(ctx.mol, cut.a1, cut.a2)
    rec.update(bond=f"{cut.a1}-{cut.a2}", is_brics=cut.is_brics,
               is_recap=cut.is_recap, is_rotatable=cut.is_rotatable)
    return rec


def _minmax(x: np.ndarray) -> np.ndarray:
    lo, hi = x.min(), x.max()
    return (x - lo) / (hi - lo) if hi - lo > 1e-12 else np.zeros_like(x)


def _absolute(name: str, x: np.ndarray, scales: dict[str, float]) -> np.ndarray:
    """Saturating map x -> x/(x+scale) on a fixed physical scale (cross-molecule)."""
    s = scales[name]
    return x / (x + s)


def finalize(records: list[dict], alpha: dict[str, float] | None = None,
             norm: str = "minmax", scales: dict[str, float] | None = None) -> list[dict]:
    """Normalize raw components, build the D-vector and FCS.

    norm="minmax"   : within-parent min-max (default; ranks cuts inside a molecule).
    norm="absolute" : fixed physical-scale saturation (cross-molecule comparable).
    """
    if not records:
        return records
    raw_names = sorted({n for names in MODALITIES.values() for n in names})
    if norm == "absolute":
        scales = {**DEFAULT_SCALES, **(scales or {})}
        norm_vals = {n: _absolute(n, np.array([r[n] for r in records]), scales)
                     for n in raw_names}
    elif norm == "minmax":
        norm_vals = {n: _minmax(np.array([r[n] for r in records])) for n in raw_names}
    else:
        raise ValueError(f"unknown norm mode: {norm!r}")

    if alpha is None:
        alpha = {m: 1.0 / len(MODALITIES) for m in MODALITIES}

    for k, r in enumerate(records):
        D = {}
        for m, comps in MODALITIES.items():
            D[m] = float(np.mean([norm_vals[c][k] for c in comps]))
        r["D"] = D
        r["FCS"] = float(np.exp(-sum(alpha[m] * D[m] for m in MODALITIES)))
    return records


def score_parent(name: str, smiles: str, radius: int = 2, lam: float = 1.0,
                 alpha: dict[str, float] | None = None, min_frag_heavy: int = 2,
                 norm: str = "minmax", scales: dict[str, float] | None = None
                 ) -> list[dict]:
    ctx = build_parent_context(name, smiles, radius=radius)
    records = []
    for cut in geo.enumerate_cuts(ctx.mol, min_frag_heavy=min_frag_heavy):
        rec = evaluate_cut(ctx, cut, radius=radius, lam=lam)
        rec["parent"] = name
        records.append(rec)
    return finalize(records, alpha=alpha, norm=norm, scales=scales)
