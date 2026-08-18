#!/usr/bin/env python
"""Fragment Consistency Score (FCS) — command-line driver.

Score the candidate single-bond cuts of one or more molecules and, optionally,
fragment each molecule at a chosen FCS threshold.

FCS answers, for a given parent molecule: *how much does cutting this particular
bond disrupt the local physical and chemical environment?* Every candidate
acyclic single bond is H-capped on both sides, re-evaluated with GFN2-xTB, and
scored across five modalities (electronic, energetic, geometric, steric,
manifold). The aggregate score lies in (0, 1]; higher = more consistent, i.e. a
cut that better preserves the surrounding environment. See docs/methodology.md.

Two modes
---------
  score      (default) : write the FCS of every candidate bond of every molecule.
  fragment             : additionally cut, in each molecule, all bonds whose FCS
                         exceeds --threshold, and report the resulting fragments.

Examples
--------
  # FCS on all candidate bonds of a SMILES file (smiles [name] per line)
  python run_fcs.py --smi examples/example_molecules.smi --out fcs.csv

  # A single molecule straight on the command line
  python run_fcs.py --smiles "CC(=O)Nc1ccc(O)cc1" --name paracetamol

  # Fragment each molecule at FCS > 0.7
  python run_fcs.py --smi examples/example_molecules.smi --mode fragment \
                    --threshold 0.7 --out fcs.csv
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

from fragscore.score import score_parent

RDLogger.DisableLog("rdApp.*")


# --------------------------------------------------------------------------- I/O
def load_smiles(path: Path) -> list[tuple[str, str]]:
    """Read a `.smi` file. Each non-empty, non-comment line is `SMILES [name]`."""
    out = []
    for ln in Path(path).read_text().splitlines():
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        parts = ln.split()
        smi = parts[0]
        name = parts[1] if len(parts) > 1 else smi
        out.append((name, smi))
    return out


# ------------------------------------------------------------------ fragmenting
def _canon_fragment(frag: Chem.Mol) -> str:
    """Canonical SMILES with attachment points normalized to plain [*]."""
    m = Chem.Mol(frag)
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0:
            a.SetIsotope(0)
    return Chem.MolToSmiles(m)


def _n_connections(frag: Chem.Mol) -> int:
    """How many cuts a fragment connects through (1 = terminal, 2 = linker, ...)."""
    return sum(1 for a in frag.GetAtoms() if a.GetAtomicNum() == 0)


def fragment_at_threshold(smi: str, recs: list[dict], threshold: float):
    """Cut every bond of `smi` whose FCS > threshold; return the fragment mols.

    Heavy-atom indices in the FCS records match Chem.MolFromSmiles(smi), because
    the scorer adds explicit H only after enumerating heavy-atom cuts.
    """
    mol = Chem.MolFromSmiles(smi)
    cut_pairs = [tuple(map(int, r["bond"].split("-")))
                 for r in recs if r["FCS"] > threshold]
    if not cut_pairs:
        return [], []
    bond_idxs = [mol.GetBondBetweenAtoms(a, b).GetIdx() for a, b in cut_pairs]
    broken = Chem.FragmentOnBonds(mol, bond_idxs, addDummies=True)
    frags = list(Chem.GetMolFrags(broken, asMols=True, sanitizeFrags=False))
    return cut_pairs, frags


# ------------------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser(
        description="Fragment Consistency Score (FCS) driver.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--smi", help="input .smi file (SMILES [name] per line)")
    src.add_argument("--smiles", help="score a single SMILES given on the command line")
    ap.add_argument("--name", default="mol", help="name for --smiles input")
    ap.add_argument("--mode", choices=["score", "fragment"], default="score",
                    help="'score' = FCS on every bond; 'fragment' = also cut at --threshold")
    ap.add_argument("--threshold", type=float, default=0.70,
                    help="fragment mode: cut all bonds with FCS > this")
    ap.add_argument("--out", default="fcs_scores.csv", help="per-bond FCS output CSV")
    ap.add_argument("--radius", type=int, default=2,
                    help="near-cut shell radius (bonds) for the local descriptors")
    ap.add_argument("--lam", type=float, default=1.0,
                    help="shell decay: shell atoms are weighted exp(-lam * graph_distance)")
    ap.add_argument("--min-frag-heavy", type=int, default=2,
                    help="skip cuts leaving a fragment below this many heavy atoms")
    ap.add_argument("--norm", choices=["minmax", "absolute"], default="minmax",
                    help="minmax = rank cuts within each molecule; "
                         "absolute = fixed physical scales, comparable across molecules")
    ap.add_argument("--limit", type=int, default=None,
                    help="only process the first N molecules of --smi (debug)")
    args = ap.parse_args()

    if args.smiles:
        mols = [(args.name, args.smiles)]
    else:
        mols = load_smiles(Path(args.smi))
        if args.limit:
            mols = mols[: args.limit]

    all_recs: list[dict] = []
    frag_rows: list[dict] = []
    conn_counter: Counter = Counter()

    for name, smi in mols:
        print(f"\n[scoring] {name}  {smi}", flush=True)
        try:
            recs = score_parent(name, smi, radius=args.radius, lam=args.lam,
                                min_frag_heavy=args.min_frag_heavy, norm=args.norm)
        except Exception as e:  # keep going across the set
            print(f"   !! failed: {e}", flush=True)
            continue
        if not recs:
            print("   (no candidate acyclic single bonds)", flush=True)
            continue

        # flatten the per-modality D-vector into columns and stash
        for r in recs:
            for m, v in r["D"].items():
                r[m] = v
            r.pop("D", None)
            r["parent"] = name
        all_recs.extend(recs)

        # per-molecule ranked table to stdout
        print(f"   {'bond':>7s}  {'FCS':>5s}   elec  energy  geom  steric  manif   flags")
        for r in sorted(recs, key=lambda x: -x["FCS"]):
            flags = " ".join(f for f, on in
                             [("RECAP", r["is_recap"]), ("BRICS", r["is_brics"]),
                              ("rot", r["is_rotatable"])] if on)
            print(f"   {r['bond']:>7s}  {r['FCS']:.3f}  {r['elec']:5.2f} "
                  f"{r['energy']:6.2f} {r['geom']:5.2f}  {r['steric']:5.2f}  "
                  f"{r['manifold']:5.2f}   {flags}")

        if args.mode == "fragment":
            cut_pairs, frags = fragment_at_threshold(smi, recs, args.threshold)
            if not cut_pairs:
                print(f"   [uncleaved at FCS > {args.threshold}]")
            else:
                print(f"   cut {len(cut_pairs)} bond(s) -> {len(frags)} fragment(s):")
                for fr in frags:
                    cs = _canon_fragment(fr)
                    k = _n_connections(fr)
                    conn_counter[k] += 1
                    frag_rows.append(dict(parent=name, fragment=cs, n_connections=k))
                    print(f"      k={k}  {cs}")

    if not all_recs:
        print("\nno molecules scored.")
        return

    df = pd.DataFrame(all_recs)
    # keep a tidy, public-friendly column order
    lead = ["parent", "bond", "FCS", "elec", "energy", "geom", "steric", "manifold",
            "category", "is_recap", "is_brics", "is_rotatable", "dE_frag"]
    cols = [c for c in lead if c in df.columns] + [c for c in df.columns if c not in lead]
    out = Path(args.out)
    df[cols].to_csv(out, index=False)
    print(f"\nwrote {len(df)} per-bond FCS records -> {out}")

    if args.mode == "fragment":
        fdf = pd.DataFrame(frag_rows)
        fout = out.with_name(out.stem + f"_fragments_thr{args.threshold}.csv")
        fdf.to_csv(fout, index=False)
        n_unique = fdf.fragment.nunique() if len(fdf) else 0
        print(f"fragment threshold FCS > {args.threshold}: "
              f"{len(fdf)} fragments ({n_unique} unique) -> {fout}")
        if conn_counter:
            print("fragments by #connections k:  " +
                  "  ".join(f"k={k}:{conn_counter[k]}" for k in sorted(conn_counter)))


if __name__ == "__main__":
    main()
