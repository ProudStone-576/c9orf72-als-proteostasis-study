# A C9orf72-Selective, Dose-Dependent Proteostasis-Stress Signature in ALS Brain

### Computational discovery report — prepared for research review

> ⚠️ **Computational hypothesis-generation study. Not clinical advice.** All
> results are associations from public transcriptomic data. No compound, dose,
> or intervention is recommended. Every claim requires experimental validation
> and clinical evaluation. No compound is asserted to treat, slow, or cure ALS.

**Prepared:** 2026-07-03 · **Pipeline:** als-c9orf72-drug-repurposing v0.1.0
**Author/contact:** _[submitting investigator to complete]_
**Status:** internal discovery report / pre-registration-quality draft for an ALS
research center. Independent replication and wet-lab validation required.

---

## Structured abstract

**Background.** C9orf72 repeat expansion is the commonest genetic cause of ALS.
Most transcriptomic drug-repurposing work contrasts "ALS vs control", conflating
generic ALS biology and post-mortem signal with genotype-specific mechanism.

**Approach.** Re-analysis of public post-mortem brain RNA-seq (GSE67196;
Prudencio et al. 2015) which uniquely contains **C9-ALS, sporadic ALS (sALS),
and control** across **two regions** (cerebellum, frontal cortex). We isolated
the **C9-specific** transcriptional axis by subtracting the sporadic-ALS effect,
requiring cross-region replication, then characterized and independently tested
it (iPSC neurons GSE233261, GSE275765; isogenic microglia GSE302295; LINCS L1000
perturbations via Enrichr).

**Findings.**
1. A **C9-selective proteostasis-stress signature** — heat-shock chaperones
   (HSPB1, DNAJB1, CRYAB, BAG3, SERPINH1) + unfolded-protein response + the
   PERK–CHOP–GADD34 integrated stress response — is elevated in C9-ALS in **both**
   regions and is **absent in sporadic ALS** (module z: C9 ≈ +0.9 vs sALS ≈ −0.4
   vs control ≈ −0.34; C9-vs-sALS p = 0.008 in each tissue; sALS-vs-control null,
   p = 0.55 / 0.73). GO "response to unfolded protein" adj-p ≈ 5×10⁻⁵.
2. The signature is **C9orf72-dose-dependent**: module activation scales inversely
   with C9orf72 expression, across all samples (ρ = −0.68 cerebellum, −0.85
   cortex) **and within C9 patients alone** (ρ = −0.74, p = 0.037) — anchoring the
   phenotype to the degree of haploinsufficiency.
3. **Adaptive and maladaptive arms co-activate**: the protective chaperone arm and
   the pro-apoptotic CHOP/GADD34 ISR arm are both strongly up in C9 only —
   nominating the maladaptive ISR arm as a target.
4. **C9-ALS is molecularly heterogeneous**: patients split into proteostasis-high
   (~5/8) and proteostasis-low (~3/8) subgroups in both regions.
5. **The signature is late/tissue-context-dependent**: it does **not** appear in
   young iPSC-derived C9 neurons or microglia (module not elevated; C9orf72
   down-regulation itself does replicate) — implying an accumulation-dependent,
   aged-CNS phenotype rather than an early cell-autonomous one.

**Interpretation.** In C9-ALS brain, the depth of C9orf72 loss scales a coordinated
proteostatic-stress program combining a protective chaperone response with a
maladaptive ISR. It is genotype-specific, patient-stratifying, and a candidate
**disease-stage/burden readout** — but is not recapitulated by current young iPSC
models. This motivates **C9-stratified**, proteostasis-directed hypotheses tested
in aged/patient-derived systems.

---

## 1. Significance / what is new
- Moves from "ALS vs control" to a **C9-vs-sporadic** contrast, isolating
  genotype-specific biology and removing generic ALS + post-mortem confounds.
- Identifies a **cross-region-replicated, C9-selective proteostasis signature**
  that sporadic ALS does not share.
- Shows the signature is **quantitatively tied to C9orf72 dosage even within C9
  patients** — a mechanistic link rarely demonstrated at the signature level.
- Separates a **maladaptive ISR arm** (druggable) from the adaptive chaperone arm.
- Provides a **negative-but-informative** cross-model result (absent in iPSC),
  reframing the signature as late/accumulation-dependent and cautioning iPSC
  modeling of C9 proteostasis.

## 2. Background
The GGGGCC expansion in C9orf72 causes ALS/FTD via (i) C9orf72 haploinsufficiency
(reduced expression; impaired autophagy) and (ii) gain-of-function RNA foci and
dipeptide-repeat (DPR) proteins from RAN translation, which impose proteotoxic
and translational stress. Because DPR/RAN-translation stress is unique to the
expansion, C9-ALS should carry mechanism that sporadic ALS lacks. Standard
"ALS-vs-control" designs cannot see it.

## 3. Data
| role | dataset | system | groups | note |
|---|---|---|---|---|
| discovery | GSE67196 (Prudencio 2015) | post-mortem cerebellum + frontal cortex | C9-ALS (8/tissue), sALS (10), control (8–9) | has all three groups + two regions |
| replication | GSE233261 | iPSC i3-neurons | 4 C9 vs 3 control | multi-donor |
| validation | GSE275765 | iPSC i3-neurons | 21 C9 vs 21 healthy (3+3 lines) | activity-treated cultures |
| validation (isogenic) | GSE302295 | iPSC microglia | C9-HRE vs isogenic-corrected | causality design |
| perturbation | LINCS L1000 (Enrichr) | cell lines | ~16k drug signatures | reversal screen |

## 4. Methods (summary; full code in the repository)
- **Normalization:** raw counts → CPM → log2(CPM+1); genes with CPM>1 in ≥30% of
  samples retained. Ensembl→HGNC symbol mapping via mygene.info where needed.
- **Differential expression:** Welch t-test on log2CPM per contrast (c9-vs-control,
  sALS-vs-control, c9-vs-sALS), Benjamini–Hochberg FDR. Effect sizes (log2FC,
  Cohen's d) reported alongside p — never p alone.
- **C9-specific axis:** per gene, `delta = log2FC(c9 vs ctrl) − log2FC(sALS vs
  ctrl)`; kept when |delta| large, direction confirmed by the direct c9-vs-sALS
  contrast, and replicated in the same direction in both regions.
- **Module score:** per-sample mean z-score of the proteostasis gene set (single-
  sample, gene-wise standardized). Adaptive (chaperone) and maladaptive (ISR:
  DDIT3/CHOP, PPP1R15A/GADD34, DEDD2, TGIF1) sub-modules scored separately.
- **Enrichment:** hypergeometric over-representation vs curated mechanism sets;
  Enrichr for GO Biological Process 2021 and MSigDB Hallmark 2020.
- **Group tests:** one-sided Mann–Whitney U on module scores. Dose dependence:
  Spearman correlation of module score vs C9orf72 log2CPM, across all samples and
  within C9 patients only.
- **Reproducibility:** fixed seeds, versioned config, all thresholds in
  `configs/`; single command reruns the pipeline (`python run_all.py --real`
  then the discovery/validation scripts).

## 5. Results

### 5.1 A C9-specific, cross-region signature (Fig 1)
C9orf72 itself is down-regulated in both regions with very large effect sizes
(cerebellum log2FC −1.33, d = −2.58; cortex −0.77, d = −2.09) — an internal
positive control for haploinsufficiency. Subtracting the sporadic-ALS effect and
requiring cross-region replication yields a 27-gene C9-specific core dominated by
chaperone/stress genes (HSPB1, DNAJB1, CRYAB, SERPINH1, BAG3, DDIT3, PPP1R15A).
C9-vs-sporadic effect correlation is moderate in cerebellum (ρ = 0.49) and low in
cortex (ρ = 0.14), confirming a genotype-specific residual exists.

### 5.2 It is proteostasis, and it is C9-selective (Fig 2)
Enrichment is unambiguous: **GO "response to unfolded protein" adj-p ≈ 5×10⁻⁵**;
`protein_homeostasis` top curated set (fold 24.5, BH p = 0.028); Hallmark
**mTORC1 signalling** (adj-p ≈ 3×10⁻³). A per-sample proteostasis module is
elevated in C9-ALS in both regions and flat in sporadic ALS:

| tissue | control | sporadic ALS | C9-ALS | C9 vs sALS | sALS vs control |
|---|---|---|---|---|---|
| cerebellum | −0.34 | −0.44 | **+0.89** | p = 0.008 | p = 0.55 (null) |
| frontal cortex | −0.35 | −0.41 | **+0.90** | p = 0.008 | p = 0.73 (null) |

### 5.3 Dose dependence on C9orf72 (Fig 3a)
Module activation scales inversely with C9orf72 expression: ρ = −0.68 (p = 1×10⁻⁴,
cerebellum) and −0.85 (p ≈ 0, cortex) across all samples, and **ρ = −0.74
(p = 0.037) within C9 patients alone** in both regions. The proteostatic response
tracks the depth of C9orf72 loss, not merely disease status.

### 5.4 Adaptive and maladaptive arms co-fire (Fig 3b)
In C9-ALS both the chaperone arm (+0.90) and the pro-apoptotic CHOP/GADD34 ISR
arm (+0.86) are strongly up; controls and sporadic ALS are negative on both. The
maladaptive ISR arm is engaged specifically in C9 — a candidate intervention point.

### 5.5 Patient heterogeneity / candidate subtypes (Fig 3c)
C9 patients split into proteostasis-high (~5/8) and proteostasis-low (~3/8)
subgroups in both regions; low scorers resemble controls. Combined with 5.3, the
low subgroup likely retains higher C9orf72 expression — a molecular-subtype
hypothesis for C9-ALS.

### 5.6 External validation: late/context-dependent (Fig 4)
In independent iPSC i3-neurons (GSE275765, 21 C9 vs 21 healthy) the module is
**not** elevated in C9 (C9 −0.22 vs healthy +0.22), although C9orf72 itself is
lower in C9 (label sanity check passed). Isogenic microglia (GSE302295) were
inconclusive (module null; C9orf72 sanity check failed → mapping not trusted).
An earlier iPSC-neuron replication (GSE233261) likewise reproduced C9orf72
down-regulation (log2FC −0.45, d = −2.27) but not the broad signature. Together:
the proteostasis signature is a feature of **aged post-mortem C9 brain**, not of
young iPSC-derived cells.

### 5.7 Drug-repurposing screen (provisional, unreplicated)
A LINCS L1000 reversal screen on the cerebellum signature nominated mTOR/PI3K
inhibitors (autophagy inducers), HSP90 inhibitors, and BET inhibitors. This did
**not** recur in the iPSC replication and is reported as a provisional,
cohort-specific hypothesis only. Given 5.4, the more defensible therapeutic logic
is to **augment** proteostatic capacity and **dampen the maladaptive ISR arm**,
not to suppress the whole (largely protective) program.

## 6. Discussion
The data support a coherent model: in C9-ALS brain, the degree of C9orf72 loss
scales a proteotoxic-stress program — likely driven by DPR/RAN-translation and
autophagy impairment — that combines a protective chaperone/UPR response with a
maladaptive PERK–CHOP–GADD34 ISR. It is genotype-specific (sporadic ALS is flat),
dose-graded, and patient-stratifying. Its absence in young iPSC neurons implies it
is accumulation/age-dependent, making it a candidate **stage/burden biomarker** and
a reason iPSC models may under-represent C9 proteostatic pathology.

**Therapeutic hypotheses (for research testing only, C9-stratified):**
- Augment chaperone capacity (HSF1 activation / HSP co-inducers).
- Enhance BAG3–HSPB8 chaperone-assisted selective autophagy.
- Dampen the maladaptive ISR arm (PERK / CHOP / GADD34 modulation).
- These belong in **C9-stratified** cohorts and in **aged/patient-derived**
  models — not unselected ALS or young iPSC neurons — a plausible reason broad
  proteostasis-modulator ALS trials have underperformed.

## 7. Limitations
- Small discovery cohort (8 C9/tissue); FDR-underpowered at the single-gene level
  (the module survives because group separation is near-complete, but n is small).
- Single discovery study; two regions = strong internal, not external, replication
  of the full signature.
- Bulk post-mortem tissue: cell-type composition, RIN, PMI, agonal state confounds.
- iPSC validation is negative and could reflect model immaturity, culture context,
  or true absence; the isogenic microglia test was technically inconclusive.
- Module and sub-module gene sets are curated; alternative definitions may shift
  specifics. Association ≠ causation; a signature is not a drug target.
- No clinical/outcome data in the discovery cohort; subtype clinical relevance
  is untested.

## 8. Proposed validation experiments (for the center)
1. Score the proteostasis module in an independent, **C9-stratified** post-mortem
   cohort (e.g. NYGC/Target-ALS) with sALS + control; test C9-selectivity and the
   C9orf72-dose relationship at scale.
2. Correlate module activation with **DPR burden** and disease duration/stage.
3. In **aged / long-term** C9 iPSC-motor-neuron models (and patient tissue), test
   whether **augmenting** proteostasis and **dampening the CHOP/GADD34 ISR arm**
   reduce DPR/TDP-43 pathology and improve survival.
4. Test whether the proteostasis-high vs -low split tracks clinical trajectory in
   C9-ALS.

## 9. Data & code availability
- Public datasets: GSE67196, GSE233261, GSE275765, GSE302295 (NCBI GEO); LINCS
  L1000 via Enrichr (maayanlab.cloud); gene mapping via mygene.info.
- Code, configs, and all result tables/figures: this repository. Reproduce with
  `python run_all.py --real`, then `run_c9_specific_analysis.py`,
  `run_discovery_deep.py`, `run_module_validation.py`.
- Result artifacts: `reports/final/*.json`, `reports/tables/c9_specific_*.csv`,
  `reports/figures/c9_*`.

## 10. Ethics / boundaries
Computational hypothesis generation only, using public data. No patient-level
identifiers, no clinical recommendation, no dosing, no wet-lab or gene-editing
protocols. Findings must be independently validated experimentally and evaluated
clinically before any translational interpretation.

## Figures
- **Fig 1** `reports/figures/c9_specificity_scatter_cerebellum.png` /
  `_frontal_cortex.png` — C9 vs sporadic-ALS gene effects; C9-specific genes off
  the shared-ALS diagonal.
- **Fig 2** `reports/figures/c9_proteostasis_module_by_group.png` — module by
  group (C9 vs sALS vs control), both regions.
- **Fig 3** `reports/figures/c9_proteostasis_deep.png` — (a) C9orf72-dose scatter,
  (b) adaptive vs maladaptive arms, (c) C9 patient heterogeneity.
- **Fig 4** `reports/figures/module_external_validation.png` — iPSC neuron /
  microglia validation (module not elevated).

## Key references (datasets/tools; complete before submission)
1. Prudencio M, et al. *Nat Neurosci* 2015 (GSE67196).
2. GSE233261; GSE275765; GSE302295 (NCBI GEO).
3. Subramanian A, et al. LINCS L1000, *Cell* 2017.
4. Kuleshov MV, et al. Enrichr, *Nucleic Acids Res* 2016.
5. Wu C, et al. mygene.info / BioGPS.

**No clinical recommendation is made. All results are computational hypotheses
requiring independent experimental validation and clinical evaluation.**
