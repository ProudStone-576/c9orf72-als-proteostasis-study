# Research Protocol — C9orf72 ALS Drug Repurposing (Hypothesis Generation)

**Status:** computational hypothesis generation only. No clinical claims.
**Version:** 0.1.0

## 1. Background
C9orf72 hexanucleotide (GGGGCC) repeat expansion is the most common genetic
cause of ALS and frontotemporal dementia. Proposed disease mechanisms include
RNA toxicity (repeat RNA foci), dipeptide-repeat (DPR) protein toxicity from
RAN translation, nucleocytoplasmic transport disruption, stress-granule / TDP-43
dysregulation, impaired autophagy (C9orf72 haploinsufficiency), mitochondrial
dysfunction, proteostasis failure, neuroinflammation, axonal-transport deficits,
and synaptic dysfunction. Drug repurposing seeks existing compounds whose
transcriptional effects oppose the disease's molecular signature.

## 2. Hypothesis
A reproducible transcriptomic signature distinguishes C9orf72 ALS samples from
controls, and a subset of existing compounds produce transcriptional changes
that reverse (anti-correlate with) that signature. Such compounds are
prioritized as **candidates for experimental testing**, not treatments.

## 3. Primary research question
Which existing compounds most strongly reverse a **replicated** C9orf72 ALS
molecular signature, and what mechanistic and evidence support each?

## 4. Secondary questions
- Which signature genes/pathways **replicate** across independent datasets?
- Which findings are **cell-type-specific** vs general?
- Which mechanism themes dominate the replicated signature?
- Where do datasets **disagree**, and why?

## 5. Dataset inclusion criteria
- Contains C9orf72-associated ALS samples **and** non-ALS controls.
- Tissue/cell type is one of: motor neurons, iPSC-derived motor neurons, spinal
  cord, cortex, blood, or fibroblasts.
- Metadata includes disease status, tissue/cell type, platform, cohort.
- Public or approved-access; genotype (C9orf72) confirmable.

## 6. Exclusion criteria
- No confirmable C9orf72 genotype or no suitable controls.
- Insufficient metadata to define groups or covariates.
- Platform/normalization incompatible and not batch-correctable with
  justification.
- Controlled-access data without granted approval.

## 7. Analysis plan
1. Inspect metadata; define disease/control groups and covariates.
2. QC: per-sample metrics, outlier flags; document filtering thresholds.
3. Normalize per platform (RNA-seq: CPM/TMM or DESeq2/edgeR/limma; microarray:
   RMA/quantile). Batch-correct **only** when justified and documented.
4. Differential expression: report log2FC, effect size (Cohen's d), adjusted
   p (BH), and per-group N. Do not rely on p-values alone.
5. Build directional signature (up/down) under pre-registered thresholds.
6. Pathway analysis: over-representation and gene-set scoring across mechanism
   themes.
7. Visualize: volcano, MA, PCA/UMAP, heatmaps.

## 8. Validation / replication plan
- Use ≥2 independent datasets when available.
- Replication metrics: effect-direction consistency, rank correlation,
  pathway-level overlap.
- Report **non-replicating** findings explicitly.
- Build a consensus signature only from replicated / strongly supported signals.
- Keep cell-type-specific findings distinct from general ones.

## 9. Compound reversal plan
- Use public perturbation resources (LINCS / Connectivity Map) when accessed.
- Reversal score defined mathematically (see `src/compounds.py`,
  `docs/methods.md`): negative rank correlation + directional overlap, with a
  penalty for thin gene overlap.
- Report gene-overlap counts alongside every score.
- Do **not** claim efficacy. Keep compound scores separate from biological
  evidence scores.

## 10. Prioritization plan
Transparent weighted score (weights in `configs/scoring_weights.yaml`):
```
final_score =
  0.30 * signature_reversal_score +
  0.20 * replication_score +
  0.15 * mechanism_relevance_score +
  0.10 * cns_relevance_score +
  0.10 * prior_neurodegeneration_evidence_score +
  0.10 * safety_evidence_score +
  0.05 * evidence_quality_score -
  risk_penalty
```
`risk_penalty` aggregates known toxicity concerns and missing-data penalties.

## 11. Bias / risk of bias
- Selection bias in public datasets (which cohorts get sequenced).
- Batch/platform confounding with disease status.
- Postmortem confounders (RIN, PMI, agonal state).
- Cell-type composition confounding in bulk tissue.
- Perturbation data mostly from non-neuronal cell lines.
- Publication bias in "prior neurodegeneration evidence".
- Scoring-weight subjectivity (mitigated by exposing weights + sensitivity).

## 12. Limitations
See `docs/limitations.md`. Core: association ≠ causation; reversal ≠ efficacy;
in-silico only; requires wet-lab and clinical validation.

## 13. Expected outputs
- Dataset inventory with access status and relevance.
- Replicated molecular signature + pathway themes.
- Ranked compound candidates with evidence cards.
- Final report with limitations and next experimental-validation questions.
- No clinical recommendations of any kind.
