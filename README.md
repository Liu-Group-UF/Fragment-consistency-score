# Fragment Consistency Score (FCS)

**FCS scores where a molecule can be cut.** Given a molecule, it evaluates every
candidate single-bond cut and asks a physical question: *how much does severing
this bond disrupt the local physical and chemical environment around it?* Each
cut is H-capped on both sides, re-evaluated with a fast semi-empirical
quantum-chemistry method (GFN2-xTB), and scored across five complementary
modalities. The aggregate score lies in **(0, 1]** — **higher means a more
consistent cut**, one that better preserves the surrounding environment.

Unlike purely rule-based retrosynthetic fragmenters (RECAP, BRICS) or bond-order
heuristics, FCS is grounded in the actual electronic, energetic, geometric,
steric, and structural response of the molecule to the incision.

![FCS schematic](docs/figures/fcs_schematic.png)

*For one candidate acyclic cut `b` (highlighted), the parent is split and both
sides are H-capped, then re-scored across five modalities. The per-side
disruptions `Dₘ` (weakest-link `max` over the two sides) combine into
`FCS(b) = exp(−Σₘ αₘ Dₘ)`. Example shown: paracetamol cut at the amide bond.*

This repository lets you:

1. **Score** every candidate bond of any molecule (get an FCS per bond); or
2. **Fragment** a molecule by cutting all bonds above a chosen FCS threshold.

It also ships the curation code for the three 10k-molecule benchmark databases
(ChEMBL, MOSES, PubChem) — with fixed seeds, so the published sets regenerate
exactly from the original public sources.

---

## Repository layout

```
.
├── run_fcs.py                # command-line driver (score / fragment)
├── environment.yml           # conda environment (rdkit, xtb, dscribe, morfeus, ...)
├── fragscore/                # the FCS method (importable package)
│   ├── score.py              #   modality assembly + FCS aggregation
│   ├── geometry.py           #   cut enumeration, H-capping, near-cut shells
│   ├── descriptors.py        #   RMSD (Kabsch), %Vbur, SOAP environment shift
│   ├── xtb_runner.py         #   GFN2-xTB driver (energy, charges, Wiberg bond orders)
│   ├── realizability.py      #   synthetic-accessibility axis (orthogonal to FCS)
│   └── validation.py         #   independent bond-category / RECAP ground truth
├── docs/
│   ├── methodology.md        # full FCS specification (math + conventions)
│   └── figures/
│       └── fcs_schematic.png # the method at a glance (parent → cuts → modalities → FCS)
├── examples/
│   ├── example_molecules.smi          # 8 common drugs (ibuprofen, aspirin, ...)
│   └── example_molecules_extended.smi # aliphatic + aromatic set (24 molecules)
├── data/                     # (databases regenerate here — see data/README.md)
│   └── README.md
└── curation/                 # scripts that build the databases from public sources
    ├── sample_chembl.py
    ├── sample_moses.py
    └── sample_pubchem.py
```

---

## Installation

FCS needs RDKit and the **xtb** executable (GFN2-xTB), plus DScribe (SOAP) and
morfeus (buried volume). All are on conda-forge:

```bash
conda env create -f environment.yml
conda activate fragscore
```

Verify the backend is available:

```bash
python -c "from fragscore.score import score_parent; print('ok')"
xtb --version
```

> **Note.** GFN2-xTB is the geometry/electronic-structure engine. Every FCS
> evaluation runs several small xtb single-points/optimizations per candidate
> bond, so scoring a drug-sized molecule takes on the order of seconds to a
> minute depending on size and core count. Set `OMP_NUM_THREADS` to control xtb
> threading.

---

## Quick start

### 1. Score every candidate bond

```bash
# a single molecule on the command line
python run_fcs.py --smiles "CC(=O)Nc1ccc(O)cc1" --name paracetamol --out fcs.csv

# a file of molecules (one "SMILES [name]" per line)
python run_fcs.py --smi examples/example_molecules.smi --out fcs.csv
```

This prints a ranked per-bond table and writes `fcs.csv` with the FCS and the
five modality disruptions for every candidate bond of every molecule.

### 2. Fragment at a threshold

```bash
python run_fcs.py --smi examples/example_molecules.smi \
                  --mode fragment --threshold 0.7 --out fcs.csv
```

In `fragment` mode, within each molecule **all** bonds with `FCS > threshold`
are cut simultaneously. The fragments (as SMILES with `[*]` attachment points)
are printed and written to `fcs_fragments_thr0.7.csv`. Example on ibuprofen at
`--threshold 0.5`:

```
      bond    FCS   elec  energy  geom  steric  manif   flags
       3-4  0.758   0.70   0.62  0.07   0.00   0.00   BRICS rot
       1-3  0.712   0.34   1.00  0.00   0.20   0.16   rot
      7-10  0.674   0.20   0.55  0.68   0.46   0.08   BRICS rot
     10-12  0.502   0.50   0.00  0.94   1.00   1.00   rot
   cut 4 bond(s) -> 5 fragment(s):
      k=1  *C(C)C
      k=2  *C*
      k=2  *c1ccc(*)cc1
      k=2  *C(*)C
      k=1  *C(=O)O
```

(`k` = how many cuts a fragment connects through: 1 = terminal, 2 = linker, …)

### Useful options

| Flag | Meaning | Default |
|---|---|---|
| `--mode {score,fragment}` | score all bonds, or also fragment at a threshold | `score` |
| `--threshold` | fragment mode: cut every bond with FCS above this | `0.70` |
| `--norm {minmax,absolute}` | `minmax` ranks cuts *within* each molecule; `absolute` uses fixed physical scales, comparable *across* molecules | `minmax` |
| `--radius` | near-cut shell radius (bonds) for the local descriptors | `2` |
| `--lam` | shell decay; shell atoms weighted `exp(-lam · graph_distance)` | `1.0` |
| `--min-frag-heavy` | skip cuts that leave a fragment below this many heavy atoms | `2` |

Run `python run_fcs.py --help` for the full list.

> **`minmax` vs `absolute`.** `minmax` normalizes each modality against the
> spread of cuts *inside one molecule*, so FCS ranks that molecule's own bonds
> (ideal for "where should I cut this molecule?"). `absolute` maps each raw
> disruption onto a fixed physical scale, so scores are comparable *between*
> molecules. A single-bond molecule under `minmax` collapses to trivial 0/1
> extremes — use `absolute` when you need cross-molecule comparability.

---

## What the output columns mean

Per candidate bond, `run_fcs.py` writes:

- **`bond`** — the cut, as `atom_i-atom_j` (0-based heavy-atom indices matching
  `Chem.MolFromSmiles(smiles)`).
- **`FCS`** — the aggregate score, `exp(−Σ αₘ Dₘ)`, in (0, 1]; higher = more consistent.
- **`elec`, `energy`, `geom`, `steric`, `manifold`** — the five per-modality
  disruptions `Dₘ ≥ 0` (0 = no disruption). Equal weights `αₘ = 1/5` by default.
- **`category`** — an *independent* bond label (`inert` / `benzylic_allylic` /
  `fg_internal`) used to validate FCS, never as an input to it.
- **`is_recap`, `is_brics`, `is_rotatable`** — whether retrosynthetic rules /
  rotatable-bond rules flag this bond (for comparison only).
- Remaining columns are the raw per-modality quantities (Wiberg bond-order shift,
  partial-charge shift, relaxation energy, RMSD, %Vbur change, SOAP shift,
  hydrogenolysis energy, synthetic-accessibility) for full transparency.

### The five modalities

| Modality | Captures | Raw quantities |
|---|---|---|
| **Electronic** | disruption of the retained electron distribution | Wiberg bond-order shift, Mulliken partial-charge shift |
| **Energetic** | thermodynamic cost of the incision | H-capped hydrogenolysis energy |
| **Geometric** | structural distortion near the cut | retained-atom RMSD, strain released on relaxation |
| **Steric** | change in crowding at the cut atom | %buried-volume change |
| **Manifold** | change in the local structural environment | SOAP environment shift (1 − cosine) |

Each modality is measured **per side** and combined by a weakest-link `max` over
the two fragments, so a cut is only as good as its worse side. Full definitions,
sign conventions, and shell weighting are in [`docs/methodology.md`](docs/methodology.md).

---

## Using FCS from Python

```python
from fragscore.score import score_parent

records = score_parent("paracetamol", "CC(=O)Nc1ccc(O)cc1", norm="absolute")
for r in sorted(records, key=lambda x: -x["FCS"]):
    print(r["bond"], round(r["FCS"], 3), {m: round(v, 2) for m, v in r["D"].items()})
```

Each record is a dict with `bond`, `FCS`, the per-modality `D` vector, and the
raw component values.

---

## Benchmark databases

The paper's three standardized 10,000-molecule sets — **ChEMBL**, **MOSES**, and
**PubChem** — are **not bundled** here (to respect each source's redistribution
terms). Instead, the `curation/` scripts regenerate them **exactly** from fixed
seeds, so the published sets are fully reproducible. All three use the *same*
standardization pipeline, so they are directly comparable:

> parse → strip salts (largest fragment) → neutralize → reject on element /
> radical / size / charge / disconnection → deduplicate by InChIKey.

See [`data/README.md`](data/README.md) for the full regeneration recipe and
per-source attribution.

### Reproducing the databases from public sources

The `curation/` scripts need the original public downloads (not redistributed
here for size/licensing reasons):

| Script | Public source to download |
|---|---|
| `curation/sample_chembl.py` | ChEMBL `chembl_37_chemreps.txt.gz` |
| `curation/sample_moses.py` | MOSES dataset CSV (with `SPLIT` column) |
| `curation/sample_pubchem.py` | PubChem `Extras/CID-SMILES.gz` |

Each script reservoir-samples an oversized pool, applies the shared
`standardize()` filter, and writes a `.smi`. Example:

```bash
python curation/sample_chembl.py --src <path>/chembl_37_chemreps.txt.gz \
       --n 10000 --out chembl_10k.smi
```

Seeds are fixed in each script for reproducibility. Run with `--help` for options
(pool size, heavy-atom bounds, charge limits, seed).

---

## Method reference

The complete specification — notation, the exact definition of every modality,
the near-cut shell and its exponential weighting, normalization modes, and the
aggregation into FCS — lives in [`docs/methodology.md`](docs/methodology.md).

---

## Citation

If you use FCS, please cite the accompanying manuscript.
*(Citation details to be added on publication.)*

```bibtex
@article{fcs,
  title  = {Fragment Consistency Score},
  note   = {Manuscript in preparation},
  year   = {2026}
}
```

## License

Released under the MIT License (see `LICENSE`). No third-party datasets are
redistributed here; if you regenerate the benchmark databases with the
`curation/` scripts, honor the ChEMBL, MOSES/ZINC, and PubChem sources' terms
(see [`data/README.md`](data/README.md)).
