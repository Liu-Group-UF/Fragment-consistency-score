#!/usr/bin/env python
"""Sample and standardize a drug-like subset from ChEMBL chemreps.

Pipeline per molecule:
  parse -> strip salts (largest fragment) -> neutralize -> reject by element /
  radical / size / charge / disconnection -> dedup by InChIKey.

Reservoir-samples a raw pool while streaming the (large) file, then standardizes
the pool and keeps the first N that pass. Output: a `.smi` file (smiles chembl_id).
"""
from __future__ import annotations

import argparse
import gzip
import random
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
root = Path(__file__).resolve().parents[1]

ALLOWED_Z = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}  # H,B,C,N,O,F,Si,P,S,Cl,Br,I
_lfc = rdMolStandardize.LargestFragmentChooser()
_unch = rdMolStandardize.Uncharger()


def reservoir_sample(path: Path, k: int, seed: int):
    rng = random.Random(seed)
    pool = []
    with gzip.open(path, "rt") as fh:
        next(fh)  # header
        for n, line in enumerate(fh):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            item = (parts[0], parts[1])  # (chembl_id, smiles)
            if len(pool) < k:
                pool.append(item)
            else:
                j = rng.randint(0, n)
                if j < k:
                    pool[j] = item
    return pool


def standardize(smiles: str, min_heavy: int, max_heavy: int, max_abs_charge: int):
    """Return (canonical_smiles, inchikey, n_heavy, charge) or a rejection reason."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "parse"
    mol = _lfc.choose(mol)                      # largest fragment (salt strip)
    if mol is None or mol.GetNumAtoms() == 0:
        return None, "empty"
    mol = _unch.uncharge(mol)                   # neutralize where possible
    if "." in Chem.MolToSmiles(mol):
        return None, "disconnected"
    if any(a.GetAtomicNum() not in ALLOWED_Z for a in mol.GetAtoms()):
        return None, "element"
    if Descriptors.NumRadicalElectrons(mol) > 0:
        return None, "radical"
    nheavy = mol.GetNumHeavyAtoms()
    if nheavy < min_heavy:
        return None, "too_small"
    if nheavy > max_heavy:
        return None, "too_large"
    charge = Chem.GetFormalCharge(mol)
    if abs(charge) > max_abs_charge:
        return None, "charged"
    try:
        ikey = Chem.MolToInchiKey(mol)
    except Exception:
        ikey = Chem.MolToSmiles(mol)
    return (Chem.MolToSmiles(mol), ikey, nheavy, charge), "ok"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default="data/chembl_37_chemreps.txt.gz")
    ap.add_argument("--n", type=int, default=3000)
    ap.add_argument("--pool", type=int, default=20000, help="raw reservoir size (oversample)")
    ap.add_argument("--min-heavy", type=int, default=8)
    ap.add_argument("--max-heavy", type=int, default=35)
    ap.add_argument("--max-abs-charge", type=int, default=1)
    ap.add_argument("--seed", type=int, default=20260617)
    ap.add_argument("--out", default="data/chembl_sample_3000.smi")
    args = ap.parse_args()

    print(f"reservoir-sampling {args.pool} raw compounds (seed={args.seed}) ...", flush=True)
    pool = reservoir_sample(root / args.src, args.pool, args.seed)

    reasons = Counter()
    seen = set()
    kept = []
    for cid, smi in pool:
        res, why = standardize(smi, args.min_heavy, args.max_heavy, args.max_abs_charge)
        reasons[why] += 1
        if why != "ok":
            continue
        csmi, ikey, nheavy, charge = res
        if ikey in seen:
            reasons["duplicate"] += 1
            continue
        seen.add(ikey)
        kept.append((csmi, cid))
        if len(kept) >= args.n:
            break

    out = root / args.out
    with open(out, "w") as fh:
        for csmi, cid in kept:
            fh.write(f"{csmi} {cid}\n")

    print(f"\nprocessed {sum(reasons.values())} pool molecules; kept {len(kept)}")
    print("rejection / outcome breakdown:")
    for why, c in reasons.most_common():
        print(f"  {why:14s} {c}")
    print(f"wrote -> {out}")


if __name__ == "__main__":
    main()
