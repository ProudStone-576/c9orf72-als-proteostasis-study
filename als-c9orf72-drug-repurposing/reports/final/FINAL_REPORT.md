# C9orf72 ALS Drug-Repurposing — Final Research Report

> ⚠️ **Computational hypothesis generation only.** No clinical, diagnostic,
> dosing, or treatment recommendation is made or implied. **Every candidate
> below is an untested hypothesis that requires experimental validation and
> clinical evaluation.** No compound is claimed to cure, slow, or treat ALS.
> Signature reversal is **not** evidence of efficacy.

**Date:** 2026-07-02  **Pipeline version:** 0.1.0
**Data status:** real public data (GEO GSE67196), manually reviewed.

---

## 1. Executive summary
Using the real C9orf72-ALS brain transcriptome dataset **GSE67196 (Prudencio et
al., *Nat Neurosci* 2015)**, we derived a molecular disease signature (C9-ALS vs
healthy control) in cerebellum and frontal cortex, then asked which compounds in
the **LINCS L1000** perturbation catalog reverse it. No single gene survived
genome-wide FDR at this sample size (underpowered: 8 C9-ALS vs 8–9 controls per
tissue), **but the analysis reproduces a key expected biology internally**:
*C9orf72 itself is down-regulated* in both tissues with very large effect sizes
(cerebellum log2FC −1.33, Cohen's d −2.58; cortex −0.77, d −2.09), consistent
with C9orf72 haploinsufficiency. Signature-reversal against LINCS L1000 yields a
mechanistically coherent, reproducible set of candidate classes — dominated by
**mTOR/PI3K inhibitors (autophagy inducers)**, plus **HSP90 inhibitors
(proteostasis)** and **BET bromodomain inhibitors**. Autophagy induction is
directly relevant to the C9orf72 autophagy-lysosome deficit, making it the
leading mechanistic hypothesis *within this cohort*.

**Critical update from independent replication (GSE233261, iPSC neurons):** only
the **C9orf72 haploinsufficiency** signal replicates. The broad disease signature
does **not** transfer (rank correlation ≈0) and the mTOR/autophagy drug ranking
does **not** recur. The repurposing candidates below are therefore a
**provisional, cohort-specific, unreplicated hypothesis** — not a supported
result. See §5 and `CONSOLIDATED_FINDINGS.md`. Hypothesis generation only.

## 2. Datasets used
| dataset | source | tissue | platform | C9-ALS | control | (sALS) | access |
|---|---|---|---|---|---|---|---|
| GSE67196 | GEO (Prudencio 2015) | frontal cortex | RNA-seq (HTSeq counts) | 8 | 9 | 10 | public |
| GSE67196 | GEO (Prudencio 2015) | cerebellum | RNA-seq (HTSeq counts) | 8 | 8 | 10 | public |

- 53 samples total; genotype labels (`c9ALS` / `sALS` / `Healthy`) taken directly
  from the GEO series matrix. sALS samples were **excluded** from the primary
  C9-specific contrast.
- Provenance recorded in `data/metadata/GSE67196_sample_metadata.csv`.
- Only public data; nothing controlled-access was used.

## 3. Quality-control & processing
- Raw HTSeq gene counts → CPM → log2(CPM+1). Genes kept if CPM>1 in ≥30% of
  samples: **15,351 / 23,344** genes retained.
- Contrast: **c9ALS vs Healthy control**, run separately per tissue (no cross-
  tissue merging; cerebellum serves as an independent replication tissue).
- Test: Welch t-test on log2CPM with Benjamini–Hochberg FDR (DESeq2/edgeR is the
  preferred production choice — see limitations).

## 4. Molecular signature
- **FDR-significant genes: 0** in each tissue at padj<0.05 & |log2FC|≥1. This is
  an honest reflection of small n (n=8 vs 8–9) against a 15k-gene multiple-
  testing burden — not evidence of "no signal."
- **Internal positive control:** *C9orf72* is among the most down-regulated genes
  in both tissues (cerebellum p=4e-4, d=−2.58; cortex p=6e-4, d=−2.09),
  the direction expected under haploinsufficiency. Its FDR is non-significant
  only because of the testing burden.
- For reversal we therefore use **rank-based signatures** (top 150 up / 150 down
  by signed −log10p per tissue), the standard Connectivity-Map/LINCS input.
- **Cross-tissue agreement:** Spearman rank correlation of log2FC between
  cerebellum and cortex = **+0.34** (positive, modest) — a shared directional
  trend across two different brain regions.
- Genes ranked in the **same direction in both tissues** (ranked consensus, 10
  genes): up = COL4A2, POR; down = **C9orf72**, PSPC1, PEPD, CASD1, CRYZL1,
  MIR7-3HG, and others. PSPC1 (a paraspeckle/RNA-processing protein) and C9orf72
  are notable given C9 RNA biology.

Figures: `reports/figures/real_volcano_*.png`, `real_pca_*.png`,
`real_heatmap_*.png`. Tables: `reports/tables/real_de_*.csv`,
`real_ranked_consensus_signature.csv`.

## 5. Replication findings
- Two tissues from the same cohort act as a within-study replication.
- The C9orf72 down-regulation **replicates in both tissues** (direction + large
  effect), as does a positive global rank correlation (+0.34).
- **Non-replication is the norm at the single-gene FDR level**: the cross-tissue
  ranked-signature intersection is small (10 genes), reflecting genuine
  regional biological differences plus low power. This is reported, not hidden.

### External replication — DONE (GSE233261, iPSC-derived neurons, 4 C9 vs 3 ctrl)
An independent dataset (different lab, model system, platform) was analysed. Outcome:
- **C9orf72 haploinsufficiency REPLICATES** — C9orf72 down-regulated again
  (log2FC −0.45, Cohen's d −2.27, p=0.058). This is the one robust, portable signal.
- **The broad disease signature does NOT transfer** — genome-wide log2FC rank
  correlation with the discovery profiles ≈0 (cerebellum −0.09, cortex −0.04).
- **The drug-reversal hypothesis does NOT recur** — 0 of the discovery reverser
  classes (mTOR/autophagy, HSP90, BET) reappear; the iPSC-neuron up-signature
  yields 0 significant LINCS reversers.

**→ The mTOR/autophagy candidate ranking in §7 is therefore cohort-specific and
NOT supported by independent replication.** See
`reports/final/CONSOLIDATED_FINDINGS.md` and `replication_summary.json` for the
full, honest assessment. Treat §7 as a provisional, unreplicated hypothesis.

## 6. Pathway / mechanism findings
Over-representation of the ranked-consensus genes against the curated C9orf72
mechanism sets is **weak and driven by C9orf72 itself** (overlap = 1 gene per
set), landing in the *dipeptide-repeat toxicity*, *RNA toxicity*, and *autophagy*
themes (nominal p≈0.004–0.006; BH padj≈0.02 across 10 sets). Interp't cautiously:
this is essentially the positive-control gene, not a broad pathway signal.
Table: `reports/tables/real_mechanism_enrichment.csv`.

## 7. Compound ranking (LINCS L1000 signature reversal)
- **Query:** cerebellum ranked signature (150 up / 150 down) vs LINCS L1000
  Chem-Pert up/down libraries via the public Enrichr API.
- **Metric:** *reproducibility* — the number of independent LINCS experiments
  (distinct cell line / dose / time) in which a drug significantly reverses the
  signature (Enrichr adj-p<0.05), with gene-overlap counts retained.
- **Directionality (important):** reversal is **one-directional** — drugs
  significantly **suppress the disease-UP program**, but **no** LINCS drug
  significantly **restores the disease-DOWN genes** (best adj-p 0.15). Rankings
  therefore reflect up-gene suppression only.
- 96 drugs had ≥1 significant reversing experiment.

**Top candidates through the prioritization framework** (evidence score =
0.30·reversal + 0.15·curated-mechanism; other dimensions un-curated, see §8):

| rank | compound | class → C9 mechanism | reversing exps | gene overlap | best adj-p |
|---|---|---|---|---|---|
| 1 | BI-2536 | PLK1/BET → transcription | 17 | 32 | 0.0012 |
| 2 | WYE-125132 | mTOR → **autophagy** | 10 | 17 | 0.013 |
| 3 | INK-128 (sapanisertib) | mTOR → **autophagy** | 7 | 21 | 0.005 |
| 4 | NVP-BEZ235 | PI3K/mTOR → **autophagy** | 7 | 19 | 0.0012 |
| 5 | radicicol | HSP90 → proteostasis | 8 | 24 | 0.006 |
| 6 | QL-XII-47 | mTOR-pathway kinase | 5 | 22 | 0.015 |
| 7 | OSI-027 | mTOR → **autophagy** | 6 | 15 | 0.007 |
| 8 | Torin-1 | mTOR → **autophagy** | 5 | 14 | 0.020 |
| 9 | GDC-0980 | PI3K/mTOR → **autophagy** | 3 | 8 | — |
| 10 | sirolimus (rapamycin) | mTOR → **autophagy** | 3 | 10 | — |

Full tables: `reports/tables/real_compound_reversal_lincs.csv`,
`real_candidate_ranking.csv`. Figure: `reports/figures/real_candidate_ranking.png`.

**Dominant theme:** mTOR/PI3K inhibition (autophagy induction). Rapamycin/
sirolimus — a well-known autophagy inducer — appears organically in the top 10.

## 8. Candidate evidence cards
Cards for the top 10 are in `reports/final/real_candidate_evidence_cards.json`.
Each records the reversal reproducibility, gene overlap, curated mechanism class,
and — honestly — the evidence dimensions **still pending manual curation**:
CNS/BBB penetrance, prior neurodegeneration/ALS evidence, public safety data,
evidence quality, and true cross-dataset replication. Because those five
dimensions are un-curated (not fabricated), the framework applies a uniform
missing-data risk penalty, so absolute scores are **lower bounds** and the
ranking is driven by reversal + mechanism.

Leading hypothesis card — **mTOR inhibitors (autophagy inducers), e.g.
sirolimus/Torin-1/INK-128/NVP-BEZ235:**
- *Mechanism hypothesis:* C9orf72 haploinsufficiency impairs autophagy
  initiation; mTOR inhibition induces autophagy and could counter the
  disease-associated up-regulated program observed here.
- *Support:* multiple chemically distinct mTOR inhibitors independently and
  reproducibly reverse the disease-UP signature across LINCS experiments; the
  disease signature itself shows the expected C9orf72 down-regulation.
- *Un-curated / uncertain:* CNS exposure, neuronal (vs cancer-cell-line)
  relevance, safety, and prior ALS evidence are not yet assembled here.
- *Disclaimer:* hypothesis only; requires experimental + clinical validation.

## 9. Limitations (this analysis)
1. **Single cohort, small n** (8 C9-ALS per tissue) — underpowered; no gene
   passes genome-wide FDR. Findings are hypothesis-level.
2. **No external replication** yet (only two tissues of one study).
3. **Bulk postmortem brain** — cell-type composition, RIN, PMI, and agonal state
   confound; not motor-neuron-resolved.
4. **Lightweight DE** (Welch t on log2CPM). DESeq2/edgeR with covariate modeling
   is the preferred production method and may change specifics.
5. **Reversal proxy:** LINCS L1000 signatures are largely non-neuronal cancer
   cell lines at fixed doses/times, queried via Enrichr over-representation — a
   proxy for a full connectivity analysis. Reversal is one-directional.
6. **Mechanism-relevance scores are analyst priors**, not database facts.
7. **Five evidence dimensions un-curated** — absolute prioritization scores are
   lower bounds.
8. **Association ≠ causation; reversal ≠ efficacy.**

## 10. Next experimental-validation questions
1. Do the top mTOR-inhibitor / autophagy-inducer candidates rescue C9orf72
   phenotypes in **iPSC-derived motor neurons** from C9-ALS patients (autophagy
   flux, DPR levels, TDP-43 mislocalization, survival)?
2. Does the disease-UP signature and its reversal **replicate in an independent
   C9-ALS cohort** (e.g. Answer ALS iPSN, or another GEO series) and in
   **neuronal** perturbation data?
3. Which specific up-regulated genes drive the reversal signal, and are they
   neuronal or glial in single-cell data?
4. Can the down-gene program (incl. C9orf72) be restored by any intervention —
   the direction no current LINCS drug addressed?

## 11. Statement
No clinical recommendation of any kind is made. All results are computational
hypotheses requiring independent experimental validation and clinical
evaluation. See `docs/limitations.md` and `CLAUDE.md` for the full ethical
boundaries.

### Reproduce
```bash
# 1) fetch + prep real data (writes data/processed + data/metadata)
python scripts/prep_real_data.py
# 2) DE + signatures + replication + mechanism enrichment
python run_real_analysis.py
# 3) LINCS L1000 signature reversal (network: Enrichr API)
python run_compound_reversal.py
# 4) prioritization + evidence cards
python run_prioritization_real.py
```
