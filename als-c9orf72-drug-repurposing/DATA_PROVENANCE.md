# Data provenance, exclusions & gene sets (frozen at v0.1.0)

All data are public. Raw files are downloaded on demand (never committed; see
`.gitignore`). Exact package versions: `requirements.lock.txt` (Python 3.11.9).

## Datasets (accession → role → URL)
| accession | role | download URL (suppl/matrix) |
|---|---|---|
| GSE67196 | discovery (C9-ALS/sALS/control; cerebellum+frontal cortex) | ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67196/ |
| GSE296714 | **causal** TDP-43 knockdown reference (i3-neurons, 6 KD vs 6 ctrl) | .../GSE296nnn/GSE296714/suppl/GSE296714_gene_counts.humphrey_i3_cortical.csv.gz |
| GSE219278 | replication + cell-type (FACS neurons/oligo/glia; C9-ALS vs ctrl; motor+frontal) | .../GSE219nnn/GSE219278/suppl/GSE219278_allSamples_rsem_genes_results_counts_annotated.tsv.gz |
| GSE233261 | iPSC-neuron replication (4 C9 vs 3 ctrl) | .../GSE233nnn/GSE233261/suppl/GSE233261_counts_table.tsv.gz |
| GSE275765 | external validation (i3-neurons, 21 C9 vs 21 healthy) | .../GSE275nnn/GSE275765/suppl/GSE275765_LTG_KCL_featurecounts.txt.gz |
| GSE302295 | validation (isogenic microglia) | .../GSE302nnn/GSE302295/suppl/GSE302295_normalized_counts.txt.gz |
| LINCS L1000 | perturbation reversal (provisional) | Enrichr API maayanlab.cloud/Enrichr |
| gene ID map | Ensembl→HGNC symbols | mygene.info /v3/query |

## Considered and NOT used (with reason)
- GSE153960 (NYGC, 1838 samples): no C9orf72 genotype field in GEO metadata → cannot isolate C9 → excluded.
- GSE219281 (sorted nuclei, C9): RAW.tar ≈ 49 GB (mixed assay) → infeasible → excluded.
- GSE219280: RAW.tar ≈ 11 GB (per-sample) → infeasible → excluded.
- GSE174332 (motor-cortex snRNA, C9/sALS/control): no processed matrix in GEO suppl → deferred (candidate for Step-5 replication if processed data obtained).

## Sample exclusions / grouping rules
- GSE67196: sporadic-ALS (sALS) samples excluded from the C9-specific *contrast*
  but retained as the genotype-specificity negative control. Groups from the
  series-matrix `genotype` field (c9ALS / sALS / Healthy→control).
- GSE219278: analysis restricted to disease ∈ {C9ALS, Control} for the
  replication; C9-FTD retained in the file but not used in the C9-ALS-vs-control
  test. Columns parsed as `disease_donor_region_celltype`.
- Gene filter (all bulk sets): keep genes with CPM>1 in ≥30% of samples.
- Normalization: raw counts → CPM → log2(CPM+1). DE: Welch t-test, BH FDR.

## Locked gene modules (do not edit after v0.1.0)
- **Proteostasis module**: HSPB1, DNAJB1, SERPINH1, CRYAB, BAG3, DDIT3,
  PPP1R15A, DEDD2, TGIF1, HSPA1A, HSPA1B, HSPH1
  (adaptive/chaperone arm: HSPB1, DNAJB1, SERPINH1, CRYAB, BAG3, HSPA1A, HSPA1B,
  HSPH1; maladaptive/ISR arm: DDIT3, PPP1R15A, DEDD2, TGIF1).
- **TDP-43 loss-of-function signature**: derived from GSE296714 KD vs control
  (top 200 up / 200 down by signed −log10p); frozen in
  `reports/tables/tdp43_lof_signature.csv`.
- **Neuronal-fraction proxy**: RBFOX3, SYT1, SNAP25, NEFL, MAP2, GAP43, SYP, ENO2.
- Mechanism gene sets: `configs/gene_sets.yaml`.

## Reproduce
`python reproduce.py` (see `--list`). Seeds fixed in `configs/project_config.yaml`.
