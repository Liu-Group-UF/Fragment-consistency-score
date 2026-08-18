#!/usr/bin/env python
"""Sample and standardize a 10k subset from the MOSES dataset.

Reuses the exact ChEMBL standardization pipeline (largest fragment -> neutralize
-> element/radical/size/charge filters -> InChIKey dedup) so the MOSES sample is
directly comparable to the ChEMBL 10k. Output: a `.smi` file (smiles id).
"""
from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from sample_chembl import standardize  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default="data/moses_dataset_v1.csv")
    ap.add_argument("--split", default="train", help="MOSES split to sample from")
    ap.add_argument("--n", type=int, default=10000)
    ap.add_argument("--pool", type=int, default=30000, help="raw sample size (oversample)")
    ap.add_argument("--min-heavy", type=int, default=8)
    ap.add_argument("--max-heavy", type=int, default=50)
    ap.add_argument("--max-abs-charge", type=int, default=1)
    ap.add_argument("--seed", type=int, default=20260701)
    ap.add_argument("--out", default="data/moses_sample_10k.smi")
    args = ap.parse_args()

    df = pd.read_csv(root / args.src)
    if args.split:
        df = df[df.SPLIT == args.split]
    print(f"{args.split!r} split: {len(df)} molecules; sampling pool of {args.pool} "
          f"(seed={args.seed}) ...", flush=True)
    pool = df.sample(n=min(args.pool, len(df)), random_state=args.seed)

    reasons = Counter()
    seen = set()
    kept = []
    for idx, smi in zip(pool.index, pool.SMILES):
        res, why = standardize(smi, args.min_heavy, args.max_heavy, args.max_abs_charge)
        reasons[why] += 1
        if why != "ok":
            continue
        csmi, ikey, nheavy, charge = res
        if ikey in seen:
            reasons["duplicate"] += 1
            continue
        seen.add(ikey)
        kept.append((csmi, f"MOSES{idx}"))
        if len(kept) >= args.n:
            break

    out = root / args.out
    with open(out, "w") as fh:
        for csmi, mid in kept:
            fh.write(f"{csmi} {mid}\n")

    print(f"\nprocessed {sum(reasons.values())} pool molecules; kept {len(kept)}")
    print("rejection / outcome breakdown:")
    for why, c in reasons.most_common():
        print(f"  {why:14s} {c}")
    print(f"wrote -> {out}")


if __name__ == "__main__":
    main()
