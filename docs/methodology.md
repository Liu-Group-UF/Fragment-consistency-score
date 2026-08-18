# Fragment Consistency Score (FCS) — Organic-Molecule Prototype Spec

**Scope:** single-parent disruption. Every quantity is measured relative to one
fixed parent molecule. The score answers: *"how much does this particular
incision disrupt the local viability landscape of this particular molecule?"*

**Sign convention:** disruption components `D_m ≥ 0` (0 = no disruption).
The aggregated `FCS ∈ (0, 1]`, **higher = more consistent / more viable**.

---

## 0. Notation and fixed conventions

| Symbol | Meaning |
|---|---|
| `P` | parent molecule, geometry-optimized at reference level `L0` |
| `R^P` | parent reference coordinates |
| `c` | a *cut*: a set of bonds removed from the molecular graph |
| `b = (a1, a2)` | a single cut bond; `a1, a2` are the **cut atoms** |
| `F1, F2` | the two fragments produced by a single-bond cut (`F1 ∋ a1`) |
| `F^H` | a fragment with **caps** added (see §1) |
| `S_r(a)` | **near-cut shell**: retained atoms within graph distance `r` of cut atom `a` |
| `g_ij` | graph (bond) distance of atom/bond from the nearest cut atom |
| `w_i = e^(−λ g_i)` | distance weight; default `λ = 1.0`, shell radius `r = 2` |

**Golden rule:** all disruption is measured on **retained** atoms (the ones that
survive into the fragment), never on caps, and always **relative to the parent's
in-context values**. Caps exist only to restore valence so the QM/descriptor
calls are well-defined; they are excluded from every sum.

---

## 1. Capping convention (the most important choice)

When bond `(a1, a2)` is cut, atom `a1` loses neighbor `a2`. Default = **H-cap**:

- Place a hydrogen on `a1` along the original `a1→a2` bond vector.
- Set the `a1–H` distance to the standard value for `a1`'s element/hybridization
  (e.g. C(sp3)–H = 1.09 Å, N–H = 1.01 Å, O–H = 0.96 Å).
- The cap H is tagged and **excluded** from all retained-atom summations.

Two geometries are derived per fragment:

- **Context geometry** `R^{F,ctx}`: retained atoms keep their *parent* coordinates;
  only the cap H is placed geometrically. **No relaxation.**
- **Relaxed geometry** `R^{F,relax}`: optimize `F^H` starting from the context geometry.

> Report sensitivity to an alternative **heavy-atom cap** (replace `a2`'s
> fragment with a methyl / "link atom"). Fix H-cap as the default for the
> prototype.

---

## 2. The disruption vector

For each side `s ∈ {1,2}` of a cut we compute five modality disruptions
`d_m^(s)`, then aggregate over sides (§3).

### 2.1 Electronic — `d_elec`

**(a) Bond-order shift on retained near-cut bonds.** Mayer/Wiberg bond order `W`
for every retained bond `(i,j)` with `i,j ∈ S_r`:

```
d_WBO = sqrt( Σ_{(i,j)∈S_r} w_ij (W^F_ij − W^P_ij)^2  /  Σ w_ij )
        w_ij = e^(−λ g_ij)
```
computed on the **context** geometry (isolates electronic relaxation from
geometric relaxation).

**(b) Incision cost of the cut bond itself.** The parent bond order of the cut
bond is a standalone disruption scalar — cutting a conjugated/aromatic/multiple
bond is intrinsically more disruptive:
```
WBO_cut = W^P_{a1,a2}
```

**(c) Partial-charge shift on retained atoms.** One consistent charge model
(default **Hirshfeld** or **CM5**; basis-stable, cheap):
```
d_charge = sqrt( Σ_{i∈S_r} w_i (q^F_i − q^P_i)^2  /  Σ w_i )
```

**(tier-2, optional)** condensed Fukui-function shift `Δf±` on `a1` for
reactivity continuity (needs N±1 electron single points).

```
d_elec = norm( d_WBO , d_charge , WBO_cut )      # see §3 for normalization
```

### 2.2 Energetic — `d_energy`

Atom-balanced, size-consistent **hydrogenolysis (fragmentation) energy** of the cut:
```
ΔE_frag = E(F1^H) + E(F2^H) − E(P) − E(H2)
```
This is the energy of the formal reaction `P + H2 → F1^H + F2^H` (valid for a
single σ-bond cut with H-caps; for k cut bonds, `P + k·H2 → Σ F_i^H`). It is
clean, balanced, and subsumes BDE-like information without homolytic/heterolytic
ambiguity. Large positive `ΔE_frag` ⇒ a strong/stabilized bond was broken ⇒ low
viability.

Compute at **context** geometry (vertical) and **relaxed** geometry (adiabatic).
The gap feeds §2.3.
```
d_energy = | ΔE_frag^vertical |        # kcal/mol
```

### 2.3 Geometric — `d_geom`

Relax `F^H`, measure how far retained atoms drift from their parent positions
(aligned on retained **heavy** atoms of `S_r`, caps excluded):
```
RMSD_ctx = min_{rot,trans} sqrt( (1/|S_r|) Σ_{i∈S_r} ‖ r^{F,relax}_i − r^P_i ‖^2 )
```
Plus the **strain released** on relaxation:
```
ΔE_relax = E(F^H, ctx) − E(F^H, relax)   ≥ 0
```
Large `RMSD_ctx` or `ΔE_relax` ⇒ the in-context geometry was held in place by the
discarded part ⇒ high geometric disruption.
```
d_geom = norm( RMSD_ctx , ΔE_relax )
```

### 2.4 Steric — `d_steric`

Percent buried volume around each cut atom, parent vs. capped fragment
(sphere radius default 3.5 Å, centered on `a1`):
```
d_steric = | %Vbur^P(a1) − %Vbur^{F1}(a1) |
```
Optionally also the Sterimol (L, B1, B5) shift of the substituent defined by the
cut. `%Vbur` is the primary signal; it captures "steric space that was occupied
by the discarded part and is now empty."

### 2.5 Manifold / realizability — `d_manifold`

**(a) Local-environment embedding shift** (the literal "viability manifold"
preservation). For each retained `i ∈ S_r`, a local descriptor `x_i`
(SOAP power spectrum, or a foundation-MLIP per-atom embedding):
```
d_env = Σ_{i∈S_r} w_i (1 − k(x^P_i, x^F_i)) / Σ w_i      # k = normalized kernel ∈[0,1]
```

**(b) Realizability / out-of-distribution.** Either a foundation-MLIP ensemble
uncertainty on `F^H`, or a synthesizability proxy (SAscore of `F^H`,
building-block catalog match). High OOD / low synthesizability ⇒ the fragment is
not a "realizable extension."
```
d_manifold = norm( d_env , d_OOD )
```

---

## 3. Aggregation: vector → scalar

**Side aggregation (weakest-link, default).** A cut is bad if *either* fragment is
non-viable:
```
D_m(c) = max_s d_m^(s)          # default; `mean` configurable
```

**Disruption vector** for cut `c`:
```
D(c) = ( D_elec, D_energy, D_geom, D_steric, D_manifold )
```

**Normalization (single-parent).** For *ranking cuts within one molecule*,
z-score each `D_m` across that parent's candidate cuts (the natural single-parent
reference distribution). For *cross-molecule* comparison, instead squash each raw
physical quantity with a fixed logistic of known scale (e.g. energy scale
30 kcal/mol, RMSD scale 0.3 Å) so values are commensurable across molecules.

**Scalar Fragment Consistency Score:**
```
FCS(c) = exp( − Σ_m α_m · D̂_m(c) ) ∈ (0, 1]
         α_m ≥ 0,  Σ α_m = 1   (default uniform)
```
`FCS = 1` ⇒ perfectly viability-preserving incision; `FCS → 0` ⇒ highly
disruptive. The `α_m` are the task knobs (FF parameterization weights electronics;
generative BB libraries weight realizability; etc.) and can be *learned* against a
downstream target later.

**Multi-bond cuts.** Cap all `k` cut bonds simultaneously; aggregate each modality
over the cut bonds by RMS (or sum), then proceed as above.

---

## 4. Algorithm (per parent)

```
1. Optimize parent P at L0 → R^P; cache parent properties once:
     {W^P_ij}, {q^P_i}, {x^P_i} (SOAP/embedding), %Vbur^P(·), E(P).
2. Enumerate candidate cuts C (acyclic single bonds for prototype;
   later: ring-opening pairs, multi-bond).
3. For each cut c, for each side s:
     a. build F^H (context geom) — add H-caps
     b. single point → W^F, q^F, x^F, E(F^H,ctx)
     c. relax F^H → E(F^H,relax), R^{F,relax}; RMSD_ctx
     d. %Vbur, SOAP/embedding, OOD/SA
     e. assemble d_m^(s)
4. Aggregate sides → D_m(c); normalize → D̂_m(c); FCS(c).
5. Output: per-cut disruption vector + FCS; rank cuts within P.
```

### Computational tiers (practicality)
- **Tier 0 — graph only (instant):** RDKit bond order, ring membership,
  rotatable flag. Pre-filter obviously-bad cuts.
- **Tier 1 — xtb / GFN2 (seconds):** WBO, charges, ΔE_frag, relaxation, RMSD,
  SOAP. **The workhorse for screening and ranking.**
- **Tier 2 — DFT (validation subset):** Hirshfeld/CM5 charges, EDA, Fukui,
  accurate energies. Used to calibrate Tier 1.
- **Foundation MLIP:** per-atom embeddings + OOD + fast energies; the bridge to
  scale and to the eventual MOF/COF extension.

---

## 5. Output schema (per cut)

```json
{
  "parent_id": "str",
  "cut": {"bonds": [[a1, a2]], "type": "acyclic_single"},
  "components_raw": {
    "d_WBO": 0.0, "WBO_cut": 0.0, "d_charge": 0.0,
    "dE_frag_vert": 0.0, "dE_frag_adiab": 0.0,
    "RMSD_ctx": 0.0, "dE_relax": 0.0,
    "d_steric_Vbur": 0.0,
    "d_env": 0.0, "d_OOD": 0.0
  },
  "D_vector": {"elec": 0.0, "energy": 0.0, "geom": 0.0,
               "steric": 0.0, "manifold": 0.0},
  "FCS": 1.0,
  "tier": 1,
  "level_of_theory": "GFN2-xTB",
  "cap": "H"
}
```

---

## 6. Validation targets (prototype)

1. **Recovery:** do BRICS/RECAP/OpenFF-fragmenter "good" cuts score high (high FCS)
   and arbitrary mid-bond cuts score low?
2. **Tier agreement:** Tier-1 (xtb) FCS vs. Tier-2 (DFT) FCS — Spearman ρ. This is
   the scalability claim.
3. **Modality ablation:** which `D_m` carry the discriminative signal; are any
   redundant?
4. **One downstream task:** e.g. fragment-QM energy accuracy, or generative
   building-block validity, where higher mean FCS predicts better outcomes.

---

## 7. Open parameters to fix empirically

- shell radius `r`, decay `λ`
- charge model (Hirshfeld vs CM5)
- bond-order definition (Wiberg vs Mayer) — Mayer is better for correlated/QM
- side aggregation (max vs mean)
- normalization scales for cross-molecule mode
- cap default sensitivity (H vs heavy-atom)
```
