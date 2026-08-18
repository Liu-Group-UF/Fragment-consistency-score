"""Bond-character ground truth for validating FCS (replaces the BRICS target).

A viability-preserving cut should fall on *inert* bonds and avoid cutting through
functional groups / conjugation. We label each candidate bond by an independent,
non-QM rule so FCS can be checked against it:

  inert            : C(sp3)-C(sp3), no heteroatom/carbonyl neighbor, not conjugated
  benzylic_allylic : sp3 carbon attached to an sp2/aromatic system
  fg_internal      : conjugated, or a heteroatom endpoint, or carbonyl-adjacent

Expectation: mean FCS(inert) > FCS(benzylic_allylic) > FCS(fg_internal).
"""
from __future__ import annotations

from rdkit import Chem

# RECAP cleavable bonds, encoded as explicit bond SMARTS (first two atoms = the
# breakable bond), matched on the heavy-atom graph. Derived from RDKit's
# Recap.reactionDefs; used as a second retrosynthetic baseline alongside BRICS.
RECAP_BOND_SMARTS = {
    "amide":        "[C;$(C=O);!$(C([#7])[#7])]-!@[#7;+0;!D1]",
    "ester":        "[C;$(C=O)]-!@[O;+0]",
    "amine":        "[N;!D1;+0;!$(N-C=[#7,#8,#15,#16])]-!@[#6]",
    "urea":         "[#7;+0;D2,D3]-!@[C;$(C=O);$(C-[#7])]",
    "ether":        "[#6]-!@[O;+0;$([OX2]([#6])[#6])]",
    "olefin":       "[C]=!@[C]",
    "cyclic_amine": "[#7;R;D3;+0]-!@[*]",
    "arN_aliphC":   "[n;+0]-!@[C]",
    "lactam_N_C":   "[N;+0;$(N-C=O)]-!@[C]",
    "biaryl":       "[c]-!@[c]",
    "arN_arC":      "[n;+0]-!@[c]",
    "sulfonamide":  "[#7;+0;D2,D3]-!@[S;$(S(=O)=O)]",
}
_RECAP_PATTS = [Chem.MolFromSmarts(s) for s in RECAP_BOND_SMARTS.values()]


def recap_bonds(mol: Chem.Mol) -> set[tuple[int, int]]:
    """Heavy-atom index pairs that RECAP-type rules consider cleavable.

    `mol` may carry explicit H (degree-sensitive SMARTS are matched on a no-H
    copy; AddHs keeps heavy-atom indices, so the pairs map back to `mol`).
    """
    t = Chem.RemoveHs(mol)
    broken: set[tuple[int, int]] = set()
    for patt in _RECAP_PATTS:
        for m in t.GetSubstructMatches(patt):
            broken.add(tuple(sorted(m[:2])))
    return broken


def _has_carbonyl(atom: Chem.Atom) -> bool:
    for nb in atom.GetNeighbors():
        b = atom.GetOwningMol().GetBondBetweenAtoms(atom.GetIdx(), nb.GetIdx())
        if nb.GetAtomicNum() == 8 and b.GetBondTypeAsDouble() == 2.0:
            return True
    return False


def _touches_sp2(atom: Chem.Atom) -> bool:
    return any(nb.GetIsAromatic() or nb.GetHybridization() == Chem.HybridizationType.SP2
               for nb in atom.GetNeighbors())


def bond_category(mol: Chem.Mol, a1: int, a2: int) -> str:
    bond = mol.GetBondBetweenAtoms(a1, a2)
    A, B = mol.GetAtomWithIdx(a1), mol.GetAtomWithIdx(a2)

    hetero = A.GetAtomicNum() not in (1, 6) or B.GetAtomicNum() not in (1, 6)
    carbonyl_adj = _has_carbonyl(A) or _has_carbonyl(B)
    if bond.GetIsConjugated() or hetero or carbonyl_adj:
        return "fg_internal"
    if _touches_sp2(A) or _touches_sp2(B):
        return "benzylic_allylic"
    return "inert"


CATEGORY_ORDER = ["inert", "benzylic_allylic", "fg_internal"]  # expected high->low FCS
