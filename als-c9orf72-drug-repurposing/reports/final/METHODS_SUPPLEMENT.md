# Methods supplement — all statistical tests

Association study; hypothesis generation only. Python 3.11.9; exact versions in
`requirements.lock.txt`. Seeds fixed (`configs/project_config.yaml`, seed 42).
Reproduce: `python reproduce.py`.

## Data processing (all bulk/sorted RNA-seq)
- Input: raw gene counts (RSEM/featureCounts/HTSeq per dataset).
- Ensembl→HGNC symbol via mygene.info where inputs were Ensembl; versions stripped;
  duplicate symbols collapsed by sum.
- Normalization: CPM = counts / library size × 1e6; log2(CPM + 1).
- Gene filter: retain genes with CPM > 1 in ≥ 30% of samples in the analysed set.
- No cross-dataset batch merging; each cohort analysed separately.

## Differential expression
- Test: Welch's t-test (unequal variance) per gene on log2CPM.
- Multiple testing: Benjamini–Hochberg FDR (`statsmodels multipletests`).
- Effect sizes reported: log2 fold change and Cohen's d (pooled SD).
- Pooled sorted-neuron model (GSE219278): per-gene OLS `expr ~ disease + region`;
  disease coefficient p; BH FDR.

## Causal TDP-43-LOF reference (GSE296714)
- 6 TDP-43 knockdown vs 6 control i3-cortical neurons; Welch t + BH.
- Signature = top 200 up and top 200 down by signed −log10(p)
  (sign(log2FC) × −log10 p), disjoint sets. Frozen:
  `reports/tables/tdp43_lof_signature.csv`.
- Validity (sanity, not a test): TARDBP log2FC −2.9; STMN2 −3.2 (padj 3×10⁻⁸);
  UNC13A, ELAVL3, RANBP1 down (canonical TDP-43-repressed targets).

## Module / program scoring (per sample)
- Proteostasis module z = mean of per-gene z-scores across the locked 12-gene set,
  z-scored within the analysed submatrix.
- TDP-LOF score = mean z(up-on-loss) − mean z(down-on-loss).
- Neuronal-fraction proxy = mean z of 8 pan-neuronal markers (covariate).

## Hypothesis tests (discovery, GSE67196; per region)
- Group comparisons: one-sided Mann–Whitney U (direction pre-specified) for
  proteostasis and TDP-LOF: C9 vs control, C9 vs sporadic ALS, sporadic vs control.
- Dose association: Spearman ρ of module vs C9orf72 log2CPM — all samples; within
  C9 patients only; within sporadic ALS only (negative control).
- Composition control: partial Spearman of module vs C9orf72, adjusting for the
  neuronal-fraction proxy (rank-residual method).
- Permutation null: 500 size-matched random gene sets; empirical p = (#|ρ_random|
  ≥ |ρ_observed| + 1)/(500 + 1).
- Program independence: Spearman ρ between proteostasis and TDP-LOF scores.

## Replication (Step 5, GSE219278 sorted; pseudobulk by donor × cell type)
- Per cell type (Neurons / OligoLineage / OtherGlia): one-sided Mann–Whitney U,
  C9-ALS vs control, for the locked proteostasis and TDP-LOF programs; Δ (mean
  difference of z); proteostasis–TDP-LOF ρ.

## Enrichment
- Over-representation: hypergeometric vs curated mechanism sets; BH FDR.
- Enrichr API: GO Biological Process 2021, MSigDB Hallmark 2020 (adjusted p from
  Enrichr's Benjamini–Hochberg).

## Key numbers (reference)
| test | statistic |
|---|---|
| proteostasis C9 > sporadic ALS (GSE67196) | p = 0.008 (both regions) |
| proteostasis vs C9orf72 within C9 patients | ρ = −0.74, p = 0.037 |
| proteostasis vs C9orf72, composition-adjusted | partial ρ = 0.61, p = 8×10⁻⁴ |
| permutation vs random gene sets | p = 0.002 |
| TDP-LOF C9 > sporadic ALS | p = 0.99 (not elevated) |
| proteostasis vs TDP-LOF (cortex) | ρ = −0.84 |
| GO "response to unfolded protein" (C9-specific core) | adj-p ≈ 5×10⁻⁵ |
| replication: proteostasis C9-ALS > control (GSE219278 other-glia) | p = 0.003 |
| replication: TDP-LOF C9-ALS > control | p = 0.27–0.90 (not elevated) |

## Negative results (reported, not hidden)
- Pre-registered C9-specific/neuron-restricted TDP-LOF coupling: rejected.
- Single-gene DE in sorted cortex (per stratum and pooled): 0 at FDR (underpowered).
- Region-differential (cortex-specific) C9 response: no coherent enrichment.
- iPSC-neuron proteostasis (GSE275765/GSE233261): module not elevated (late/aged-
  tissue phenotype).
