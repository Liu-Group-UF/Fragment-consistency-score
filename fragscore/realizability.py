"""Synthesizability axis (orthogonal to viability/FCS).

Realizability of a *disconnection* is proxied by how synthesizable the resulting
capped fragments are (SAscore; lower = easier to make). This is deliberately kept
separate from FCS so the two can be studied as orthogonal axes.
"""
from __future__ import annotations

import os
import sys

from rdkit import Chem
from rdkit.Chem import RDConfig

sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
import sascorer  # noqa: E402


def sascore(mol: Chem.Mol) -> float:
    """Ertl-Schuffenhauer synthetic accessibility score (1 easy ... 10 hard)."""
    return float(sascorer.calculateScore(mol))


def _heavy(mol: Chem.Mol) -> int:
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def fragment_realizability(frag_mols: list[Chem.Mol],
                           min_heavy: int = 3) -> dict[str, float]:
    """SAscore over the *substantive* fragments only.

    SAscore is unreliable for trivially small fragments (methane, water...): its
    size penalty inflates them, swamping the real signal. We therefore score only
    fragments with >= ``min_heavy`` heavy atoms; tiny caps are ignored. If both
    fragments are tiny, we fall back to scoring all of them.
    """
    flat = [Chem.RemoveHs(m) for m in frag_mols]
    big = [m for m in flat if _heavy(m) >= min_heavy]
    pool = big if big else flat
    scores = []
    for m in pool:
        try:
            scores.append(sascore(m))
        except Exception:
            scores.append(float("nan"))
    return {"sa_max": max(scores), "sa_mean": sum(scores) / len(scores),
            "n_substantive": len(big)}
