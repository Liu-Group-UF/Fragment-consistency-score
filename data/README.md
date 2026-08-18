# Benchmark databases (regenerate locally)

The three 10,000-molecule benchmark sets used in the paper — **ChEMBL**,
**MOSES**, and **PubChem** — are **not bundled** in this repository, to avoid
redistributing the source datasets under their differing licenses. Instead, the
`../curation/` scripts regenerate them **exactly** (fixed random seeds), so the
published sets are fully reproducible from the original public downloads.

Each set is standardized with the **same** pipeline so the three are directly
comparable:

> parse → strip salts (largest fragment) → neutralize → reject on element /
> radical / size / charge / disconnection → deduplicate by InChIKey.

Elements are restricted to {H, B, C, N, O, F, Si, P, S, Cl, Br, I}; heavy-atom
counts and formal charge are bounded (see each script's `--help`). Output is a
`.smi` file (`SMILES id`, one molecule per line) written here into `data/`.

## How to regenerate

First download the original public sources (not redistributed here):

| Script | Public source to download |
|---|---|
| `../curation/sample_chembl.py`  | ChEMBL `chembl_37_chemreps.txt.gz` (EMBL-EBI, CC BY-SA 3.0) |
| `../curation/sample_moses.py`   | MOSES dataset CSV with a `SPLIT` column (Polykovskiy et al.; derived from ZINC) |
| `../curation/sample_pubchem.py` | PubChem `Extras/CID-SMILES.gz` (NIH/NLM; free to use) |

Then run, for example:

```bash
python ../curation/sample_chembl.py  --src <path>/chembl_37_chemreps.txt.gz --n 10000 --out chembl_final10k.smi
python ../curation/sample_moses.py   --src <path>/moses_dataset.csv         --n 10000 --out moses_final10k.smi
python ../curation/sample_pubchem.py --src <path>/CID-SMILES.gz             --n 10000 --out pubchem_final10k.smi
```

The seeds are fixed inside each script, so re-running reproduces the identical
sets molecule-for-molecule. `.smi` outputs in this folder are git-ignored.

## Please cite / attribute the sources

- **ChEMBL** — EMBL-EBI; released under CC BY-SA 3.0 (attribution + share-alike).
- **MOSES** — Polykovskiy et al., *Molecular Sets (MOSES)*; derived from ZINC.
- **PubChem** — Kim et al., NIH/NLM; data are free to use.
