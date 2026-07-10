# Data Dictionary

## Dataset inventory (`src/data_access.py::DatasetRecord`)
| field | type | description |
|---|---|---|
| dataset_id | str | Accession or internal id (e.g. GSExxxxx). |
| source | str | Repository: GEO, ArrayExpress, AnswerALS, etc. |
| title | str | Human-readable study title. |
| tissue_or_celltype | str | e.g. iPSC-derived motor neurons, spinal cord, blood. |
| platform | str | RNA-seq, microarray (name), single-cell, etc. |
| n_c9_als | int/None | # C9orf72 ALS samples. **None until human-confirmed.** |
| n_control | int/None | # control samples. **None until human-confirmed.** |
| genotype_info | str | e.g. "C9orf72 confirmed", "mixed ALS", "unknown". |
| metadata_quality | str | high / medium / low / unknown. |
| access_status | str | public / registration_required / controlled_access / unavailable. |
| url | str | Source URL for manual verification. |
| relevance_score | float/None | 0..1 triage relevance (filled during review). |
| notes | str | Provenance, caveats, required manual steps. |

## Sample metadata (expression datasets)
| column | type | description |
|---|---|---|
| (index) | str | Sample id; must match expression matrix columns. |
| condition | str | `disease` or `control`. |
| tissue | str | Tissue / cell type. |
| platform | str | Assay platform. |
| cohort | str | Cohort / batch identifier. |

## Differential expression table (`src/differential_expression.py`)
| column | type | description |
|---|---|---|
| (index) | str | Gene id/symbol. |
| log2fc | float | log2 fold change, disease − control (positive = up in disease). |
| mean_disease | float | Mean expression in disease group. |
| mean_control | float | Mean expression in control group. |
| cohens_d | float | Standardized effect size. |
| stat | float | Test statistic. |
| pvalue | float | Raw p-value. |
| padj | float | BH-adjusted p-value. |
| n_disease | int | # disease samples. |
| n_control | int | # control samples. |

## Signature (`src/signatures.py::DiseaseSignature`)
| field | type | description |
|---|---|---|
| up_genes | list[str] | Genes up in disease. |
| down_genes | list[str] | Genes down in disease. |
| scores | dict | gene → signed effect (log2fc). |

## Reversal scores (`src/compounds.py`)
| column | type | description |
|---|---|---|
| compound_id | str | Compound identifier. |
| reversal_score | float | 0..1, overlap-shrunk (0.5 = neutral). |
| reversal_score_raw | float | 0..1 before overlap shrinkage. |
| corr_reversal | float | −Spearman(disease, drug) over shared genes. |
| overlap_reversal | float | (reversing−aggravating)/total, −1..1. |
| reversing_overlap | int | # genes moved opposite to disease. |
| aggravating_overlap | int | # genes moved same as disease. |
| n_overlap | int | Shared-gene count backing the score. |
| confidence | float | min(1, n_overlap/min_overlap). |

## Candidate ranking (`src/prioritization.py`)
Adds the seven weighted 0..1 components, `toxicity_concern` (0..1),
`weighted_sum`, `risk_penalty`, and `final_score`. See
`configs/scoring_weights.yaml` for weights.
