# als-c9orf72-drug-repurposing

**Frozen release: `v0.1.0`.** A transparent, reproducible **computational
hypothesis-generation** program on C9orf72-ALS.

## Headline discovery (v0.1.0) — association, not causation
> **C9orf72 expression loss is associated with a C9-selective proteostasis-stress
> program that is transcriptionally distinct from canonical TDP-43
> loss-of-function.**

- C9-selective vs sporadic ALS (p = 0.008, two regions); graded with C9orf72
  level within C9 patients (ρ = −0.74); survives composition adjustment +
  permutation.
- A TDP-43 loss-of-function program defined from a **causal** knockdown reference
  (GSE296714) is **not** C9-specific and is **inversely** correlated with
  proteostasis — the two are distinct axes.
- Replicates in an independent FACS-sorted cohort (GSE219278), glia-predominant.
- Full report: `reports/final/DISCOVERY_SUBMISSION.md`; visual abstract:
  `reports/final/VISUAL_ABSTRACT.html`; 300-word abstract: `ABSTRACT_300.md`;
  experiment + decision rule: `EXPERIMENTAL_VALIDATION_PLAN.md`; pre-registration:
  `PREREGISTRATION.md`; provenance: `DATA_PROVENANCE.md`; methods:
  `METHODS_SUPPLEMENT.md`.
- **"Causal" is reserved for the TDP-43-knockdown reference only.** No treatment
  claim; associations do not establish causality, clinical utility, or efficacy.

## Reproduce everything (one command)
```bash
python -m pip install -r requirements.lock.txt   # exact frozen versions (Py 3.11)
python reproduce.py                              # regenerates every figure/table/JSON
python reproduce.py --list                       # show ordered stages
python -m pytest                                 # unit tests for scoring code
```
Downloads public GEO data on demand; queries Enrichr + mygene. Seeds fixed in
`configs/project_config.yaml`.

---

## Earlier component: drug-repurposing pipeline
The project began as a hypothesis-generation pipeline asking:

> Can existing compounds reverse a reproducible molecular disease signature of
> C9orf72-associated ALS, and which biological mechanisms and patient-subgroup
> features support each candidate?

> ⚠️ **This is computational hypothesis generation only.** Nothing here is a
> treatment, diagnosis, dosing, or clinical recommendation. Every candidate is
> a hypothesis that **requires experimental validation and clinical
> evaluation**. No compound here is claimed to cure, slow, or treat ALS.

## Scientific limitations (read first)
- Transcriptomic association ≠ causation. Signature reversal ≠ efficacy.
- Public datasets are heterogeneous (tissue, platform, cohort). Bulk tissue
  confounds cell-type composition; postmortem data carries RIN/PMI effects.
- Compound perturbation data (e.g. LINCS/CMap) is mostly non-neuronal cell
  lines; CNS relevance must be argued, not assumed.
- The prioritization score is a **decision aid**, not evidence. Weights are
  choices, exposed in `configs/scoring_weights.yaml`.
- See `docs/limitations.md` for the full list.

## Pipeline steps
1. **Literature map** — curated C9orf72 ALS mechanism evidence
   (`notebooks/01_literature_map.ipynb`).
2. **Dataset inventory** — public dataset triage with access status
   (`notebooks/02_dataset_inventory.ipynb`).
3. **QC** — sample-level quality control before any modeling.
4. **Differential expression** — C9orf72 ALS vs control, with effect sizes and
   adjusted p-values.
5. **Pathway analysis** — over-representation / gene-set scoring across the
   mechanism themes.
6. **Signature replication** — direction agreement, rank correlation, and
   consensus across ≥2 independent datasets.
7. **Compound reversal** — anti-correlation of disease vs drug signatures
   (`notebooks/07_compound_reversal.ipynb`).
8. **Candidate prioritization** — transparent weighted score minus a risk
   penalty.
9. **Final report** — ranked candidates with evidence cards and limitations.

## Setup
```bash
# Option A: conda
conda env create -f environment.yml
conda activate als-c9orf72-drug-repurposing

# Option B: pip (Python 3.11)
python -m pip install -r requirements.txt
```

## Run the safe synthetic demo (no real data)
```bash
python run_all.py          # end-to-end on labelled-synthetic data
python -m pytest           # unit tests for scoring functions
```
Outputs land in `reports/figures/`, `reports/tables/`, and
`reports/final/synthetic_demo_report.json`. **All demo results are synthetic**
and exist only to verify the mechanics.

## Real analysis (completed — hypothesis only)
A full real-data run has been executed on **GEO GSE67196 (Prudencio et al.,
*Nat Neurosci* 2015)** — C9orf72-ALS vs healthy control, postmortem frontal
cortex + cerebellum RNA-seq.

- **Signature:** C9orf72 itself is down-regulated in both tissues (large effect
  sizes; internal positive control for haploinsufficiency). No gene passes
  genome-wide FDR at this sample size (8 C9-ALS/tissue) — findings are
  hypothesis-level; rank-based signatures are used for reversal.
- **Compound reversal (real LINCS L1000 via Enrichr):** reversal is
  one-directional (drugs suppress the disease-UP program). Top candidate classes
  are **mTOR/PI3K inhibitors (autophagy inducers — most C9-relevant)**, HSP90
  inhibitors, and BET inhibitors. Rapamycin/sirolimus appears organically.
- **Results:** `reports/final/FINAL_REPORT.md`,
  `reports/final/real_candidate_evidence_cards.json`,
  `reports/tables/real_*.csv`, `reports/figures/real_*.png`.

Reproduce the whole real pipeline (needs network):
```bash
python run_all.py --real
```

> Reversal is a hypothesis, not efficacy. Every candidate needs experimental
> validation and clinical evaluation. No clinical claims are made.

## Dataset access
No datasets are auto-downloaded. `src/data_access.py` provides placeholder
adapters (GEO, ArrayExpress) that print the manual review + download steps.
Datasets are labelled `public`, `registration_required`, `controlled_access`,
or `unavailable`. Answer ALS and similar cohorts require a data-use agreement
and are never fetched automatically.

## Reproducibility
- Seeds set centrally (`configs/project_config.yaml → random_seed`).
- Package versions logged to `reports/environment_versions.txt`.
- All thresholds/weights in `configs/`.
- Raw data is never overwritten; intermediates go to `data/processed/`.
- `run_all.py` is the single pipeline entrypoint.

## Ethical boundaries
See `CLAUDE.md` and `docs/limitations.md`. Short version: hypotheses only,
no clinical claims, no wet-lab or gene-editing instructions, human review
required before any real biological interpretation.

## Repository layout
```
protocol/   research protocol, data dictionary, reproducibility checklist
data/       raw / processed / metadata / external (raw is read-only)
notebooks/  01..09 exploration + reporting
src/        reusable pipeline modules (config-driven)
configs/    project_config, scoring_weights, gene_sets (all tunables)
tests/      unit tests for preprocess/signatures/compounds/prioritization
reports/    figures / tables / final
docs/       methods, limitations
```
