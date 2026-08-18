"""Geometric and steric/manifold descriptors: RMSD, %Vbur, SOAP env shift."""
from __future__ import annotations

import numpy as np
from ase import Atoms
from dscribe.descriptors import SOAP
from morfeus import BuriedVolume


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    """RMSD between two point sets after optimal rigid alignment (Kabsch)."""
    if len(P) == 0:
        return 0.0
    Pc = P - P.mean(0)
    Qc = Q - Q.mean(0)
    H = Pc.T @ Qc
    V, _, Wt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(V @ Wt))
    D = np.diag([1.0, 1.0, d])
    R = V @ D @ Wt
    Pr = Pc @ R
    return float(np.sqrt(np.mean(np.sum((Pr - Qc) ** 2, axis=1))))


def percent_buried_volume(symbols: list[str], coords: np.ndarray,
                          center0: int, radius: float = 3.5) -> float:
    """%Vbur in a sphere centered on atom `center0` (0-based)."""
    bv = BuriedVolume(symbols, coords, center0 + 1, radius=radius,
                      include_hs=True)
    return float(bv.fraction_buried_volume * 100.0)


def build_soap(species: list[str], r_cut: float = 4.0, n_max: int = 6,
               l_max: int = 4, sigma: float = 0.5) -> SOAP:
    return SOAP(species=species, r_cut=r_cut, n_max=n_max, l_max=l_max,
                sigma=sigma, periodic=False, sparse=False)


def soap_rows(soap: SOAP, symbols: list[str], coords: np.ndarray,
              centers: list[int]) -> np.ndarray:
    atoms = Atoms(symbols=symbols, positions=coords)
    return soap.create(atoms, centers=centers)


def cosine(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na < 1e-12 or nb < 1e-12:
        return 1.0
    return float(np.dot(a, b) / (na * nb))
