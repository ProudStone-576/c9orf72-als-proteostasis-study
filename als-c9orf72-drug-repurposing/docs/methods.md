# Methods

## Overview
The pipeline turns C9orf72-ALS-vs-control transcriptomes into a replicated
molecular signature, tests which compound perturbation signatures reverse it,
and prioritizes candidates with a transparent score. Reusable logic is in
`src/`; notebooks drive exploration and reporting.

## 1. Quality control (`src/qc.py`)
Per-sample metrics (total signal, detected genes, mean/median expression) and a
z-score-based outlier flag on per-sample means. QC only reports; filtering is an
explicit, documented decision.

## 2. Preprocessing (`src/preprocess.py`)
- `filter_low_expression`: drop genes not above `min_value` in at least
  `min_fraction_samples` of samples.
- Normalization helpers: `log2_transform`, `quantile_normalize`,
  `standardize_genes`. For real RNA-seq, prefer counts→DESeq2/edgeR/limma or
  CPM/TMM; for microarray, RMA. Document whichever is used.
- `align_datasets`: restrict to shared genes only. It does **not** silently
  merge or batch-correct.

## 3. Differential expression (`src/differential_expression.py`)
For each gene, disease vs control: log2 fold change (mean difference on the
log2 scale), Cohen's d, a two-sided test (`mann_whitney` default, or `t_test`),
and BH-adjusted p-values. Significant genes require **both** `padj` and
`|log2fc|` thresholds — never p alone.

### Optional R hook (DESeq2/edgeR/limma)
If a method requires DESeq2/edgeR/limma, keep it in an isolated R script
(`Rscript de_deseq2.R counts.csv coldata.csv out.csv`) called from Python via
`subprocess`. The R stack is commented in `environment.yml`. Document inputs,
outputs, and the exact call. The Python DE path above suits normalized/
continuous data and the synthetic demo.

## 4. Signature construction (`src/signatures.py`)
`build_signature` keeps genes passing thresholds, then the top-N per direction
by |log2fc|. A `DiseaseSignature` holds up/down gene lists and signed scores.

## 5. Replication (`src/signatures.py`)
- `direction_agreement`: fraction of signature genes whose sign matches across
  datasets.
- `rank_correlation`: Spearman (default) of log2fc over shared genes.
- `signature_overlap`: concordant vs discordant directional overlap counts.
- `consensus_signature`: a gene enters only if significant with a **consistent**
  direction in ≥`min_datasets`; conflicting-direction genes are dropped.
Non-replication is reported, not hidden.

## 6. Pathway analysis (`src/pathways.py`)
- `hypergeometric_enrichment`: over-representation of signature genes in each
  mechanism gene set (BH-adjusted). Dependency-light; runs offline.
- `mechanism_scores`: per-sample gene-set score for each mechanism theme.
- `gseapy_enrichr`: optional wrapper for Enrichr/GSEA against MSigDB/Reactome/GO
  (network required; returns None if gseapy absent).

## 7. Compound reversal (`src/compounds.py`)
Two complementary definitions (full math in the module docstring):
- **Correlation reversal:** `-spearman(disease_scores, drug_scores)` over shared
  genes.
- **Overlap reversal:** `(reversing − aggravating) / (reversing + aggravating)`
  using directional gene-set overlaps.
Both are mapped to 0..1, averaged, then **shrunk toward 0.5** by
`min(1, n_overlap / min_overlap)` so thin overlaps cannot score high by chance.
Gene-overlap counts are always returned. No efficacy is claimed.

## 8. Prioritization (`src/prioritization.py`)
Transparent weighted sum of seven 0..1 components minus a risk penalty:
```
final_score = Σ wᵢ·componentᵢ − risk_penalty
```
Weights (`configs/scoring_weights.yaml`) sum to 1.0. `risk_penalty` combines a
toxicity component and a missing-data component (fraction of guardrail fields
absent). Missing components count as 0 in the sum **and** add missing-data
penalty, so absence is penalized rather than ignored. Molecular reversal and
biological evidence are distinct inputs.

## 9. Reproducibility
Seeds via `src.utils.set_seed`; versions via `src.utils.log_versions`; all
tunables in `configs/`; `run_all.py` is the single entrypoint. The synthetic
demo (`src/pipeline.py`) exercises every stage without real data.
