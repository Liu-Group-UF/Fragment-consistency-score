#!/usr/bin/env python
"""Sample and standardize a drug-like 10k subset from PubChem CID-SMILES.

PubChem's Extras/CID-SMILES.gz is a plain `CID<TAB>SMILES` dump of the whole
compound collection (~119M rows), so it slots straight into the same reservoir
+ standardize pipeline used for ChEMBL. Reservoir-samples a raw pool over the
full (streamed) gz for an unbiased draw, then standardizes the pool with the
*exact* ChEMBL `standardize()` (largest fragment -> neutralize -> element /
radical / size / charge / disconnection filters -> InChIKey dedup) so the
PubChem sample is directly comparable to the ChEMBL and MOSES 10k sets.

Output: a `.smi` file (smiles id), ids formatted as `PUBCHEM{cid}`.
"""
from __future__ import annotations

import argparse
import gzip
import random
import sys
from collections import Counter
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from sample_chembl import standardize  # noqa: E402


def reservoir_sample(path: Path, k: int, seed: int):
    """Unbiased reservoir sample of k (cid, smiles) pairs over the full gz stream."""
    rng = random.Random(seed)
    pool = []
    with gzip.open(path, "rt") as fh:
        for n, line in enumerate(fh):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            item = (parts[0], parts[1])  # (cid, smiles)
            if len(pool) < k:
                pool.append(item)
            else:
                j = rng.randint(0, n)
                if j < k:
                    pool[j] = item
            if n % 10_000_000 == 0 and n:
                print(f"  ...streamed {n:,} rows", flush=True)
    return pool


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default="data/pubchem_CID-SMILES.gz")
    ap.add_argument("--n", type=int, default=10000)
    ap.add_argument("--pool", type=int, default=30000, help="raw reservoir size (oversample)")
    ap.add_argument("--min-heavy", type=int, default=8)
    ap.add_argument("--max-heavy", type=int, default=50)
    ap.add_argument("--max-abs-charge", type=int, default=1)
    ap.add_argument("--seed", type=int, default=20260704)
    ap.add_argument("--out", default="data/pubchem_sample_10k.smi")
    args = ap.parse_args()

    print(f"reservoir-sampling {args.pool} raw compounds from {args.src} "
          f"(seed={args.seed}) ...", flush=True)
    pool = reservoir_sample(root / args.src, args.pool, args.seed)
    print(f"pool collected: {len(pool)} raw compounds; standardizing ...", flush=True)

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
        kept.append((csmi, f"PUBCHEM{cid}"))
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
