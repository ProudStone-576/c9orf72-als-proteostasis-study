# C9orf72 ALS Drug-Repurposing — Research Report (TEMPLATE)

> ⚠️ Computational hypothesis generation only. No clinical, diagnostic, dosing,
> or treatment recommendations. **Every candidate requires experimental
> validation and clinical evaluation.** No compound is claimed to cure, slow, or
> treat ALS.

**Report date:** _____   **Analyst:** _____   **Pipeline version:** _____
**Data status:** ☐ synthetic demo ☐ real public data (reviewed & approved)

---

## 1. Executive summary
_2–4 sentences: what was analyzed, what replicated, top candidate hypotheses,
and the headline caveat (association/hypothesis only)._

## 2. Datasets used
| dataset_id | source | tissue/cell type | platform | n C9-ALS | n control | access | relevance |
|---|---|---|---|---|---|---|---|
| | | | | | | | |

_Note any that were registration-required/controlled and how access was
obtained (or not)._

## 3. Quality-control results
- Samples in / out, filtering thresholds, outliers flagged.
- Batch/covariate structure (PCA), and whether correction was applied + why.

## 4. Molecular signature
- # up / # down genes, thresholds used.
- Top up-regulated and down-regulated genes (with log2FC, padj, effect size).
- Volcano / MA / heatmap references (`reports/figures/`).

## 5. Replication findings
- Rank correlation and direction agreement across datasets.
- Genes/pathways that **replicated**.
- Findings that **did not** replicate (report explicitly).
- Cell-type-specific vs general findings.

## 6. Pathway findings
- Enriched mechanism themes (RNA toxicity, DPR, NCT, stress granules, autophagy,
  mitochondrial, proteostasis, neuroinflammation, axonal transport, synaptic).
- Enrichment table reference (`reports/tables/`).

## 7. Compound ranking
| rank | compound | reversal | n_overlap | replication | mechanism | CNS | prior-neurodegen | safety | risk | final_score |
|---|---|---|---|---|---|---|---|---|---|---|
| | | | | | | | | | | |

_State the reversal-score definition used and that overlap counts back it._

## 8. Candidate evidence cards
For each top candidate:
- **Compound / MoA:**
- **Mechanism hypothesis:** _how it might oppose C9orf72 ALS biology._
- **Disease pathways potentially affected:**
- **Evidence sources:** _datasets, perturbation source, literature (with refs)._
- **CNS / BBB evidence (public):**
- **Prior neurodegeneration evidence:**
- **Safety information (public):**
- **Contradictions / known toxicity concerns:**
- **Uncertainty / missing data:**
- **Why it might be worth testing in a research model:**
- **Disclaimer:** Hypothesis only; requires experimental + clinical validation.

## 9. Limitations
_Summarize from `docs/limitations.md`; call out the biggest threats to validity
for THIS analysis._

## 10. Next experimental-validation questions
- Which candidates to test in iPSC-derived motor neuron models?
- Which signature genes/pathways are the key readouts?
- What controls and dose/time ranges would a wet-lab team design (for the
  experimentalists to specify — not prescribed here)?
- What orthogonal data (proteomics, single-cell) would strengthen the signature?

## 11. Statement
No clinical recommendations are made. All findings are computational hypotheses
requiring independent experimental validation and clinical evaluation.
