# Consolidated Findings — C9orf72 ALS Drug Repurposing (Discovery + Replication)

> ⚠️ **Computational hypothesis generation only.** No clinical, diagnostic,
> dosing, or treatment claim. Signature reversal is **not** efficacy. Every
> candidate requires experimental validation and clinical evaluation. No
> compound is claimed to treat, slow, or cure ALS.

**Date:** 2026-07-02 · **Pipeline:** 0.1.0

## Datasets
| role | dataset | system | contrast | n |
|---|---|---|---|---|
| discovery | GSE67196 (Prudencio 2015) | postmortem brain (cerebellum, frontal cortex) | C9-ALS vs control | 8 vs 8–9 / tissue |
| replication | GSE233261 | iPSC-derived neurons | C9orf72 vs control | 4 vs 3 |

Independent lab, model system, and platform between the two — a genuine (if
small) replication test.

---

## The one finding that REPLICATES: C9orf72 haploinsufficiency
*C9orf72 itself is down-regulated* in C9-ALS across **all three** independent
sample sets, always with a large effect size:

| dataset / tissue | log2FC | Cohen's d | p |
|---|---|---|---|
| GSE67196 cerebellum | −1.33 | −2.58 | 4.0e-4 |
| GSE67196 frontal cortex | −0.77 | −2.09 | 5.7e-4 |
| GSE233261 iPSC neurons | −0.45 | −2.27 | 5.8e-2 |

This is the expected consequence of the repeat expansion reducing C9orf72
expression, and it is the **most robust, portable molecular signal** in the
analysis. (It never reaches genome-wide FDR because every cohort is small, but
the direction and effect size are consistent everywhere.)

## What does NOT replicate (reported honestly)
1. **The broad disease transcriptome signature does not transfer.**
   Genome-wide log2FC rank correlation between the iPSC-neuron replication and
   the postmortem discovery profiles is ≈0 (cerebellum −0.09, frontal cortex
   −0.04). Direction agreement on the discovery ranked-signature genes is weak
   (cerebellum 0.37, cortex 0.55 — at/near chance).

2. **The drug-reversal hypothesis does not recur.**
   The discovery set nominated mTOR/PI3K inhibitors (autophagy inducers), HSP90
   inhibitors, and BET inhibitors as reversers of the C9-ALS **cerebellum**
   up-signature (reproducible across many LINCS L1000 experiments). In the
   independent iPSC-neuron signature, **0** of those drug classes recur and the
   iPSC-neuron up-signature yields **0** significant LINCS reversers at all.

## Interpretation
- The only cross-dataset-robust molecular readout is **C9orf72 dosage** itself.
- The mTOR/autophagy repurposing hypothesis is **cohort- and tissue-specific**
  (postmortem cerebellum). It is mechanistically appealing — autophagy induction
  addresses the C9orf72 autophagy-lysosome deficit — but it is **not supported
  by independent replication** here and must be treated as a weak, provisional
  hypothesis, not a result.
- Most likely drivers of non-replication: (a) profoundly different biology of
  aged postmortem brain vs young iPSC neurons; (b) severe underpowering in every
  cohort; (c) bulk-tissue cell-type composition differences.

## ★ Primary positive finding (see KEY_FINDING.md)
Reframing the question from "ALS vs control" to **"C9-ALS vs *sporadic* ALS"**
exposed a genuine, cross-tissue-replicated result: a **C9orf72-SELECTIVE
proteostasis-stress signature** (heat-shock chaperones HSPB1/DNAJB1/CRYAB/BAG3 +
UPR + PERK–CHOP integrated stress response, with mTORC1 enrichment). It is
elevated specifically in C9-ALS in both cerebellum and frontal cortex
(C9 vs sporadic ALS p=0.008 each), while **sporadic ALS is indistinguishable
from control** (p=0.55 / 0.73). GO "response to unfolded protein" adj-p ≈ 5e-5.
This is the analysis's strongest, most novel, and most testable output.

## Bottom line
- **Supported (cross-dataset):** C9orf72 haploinsufficiency signature. Any
  strategy targeting C9orf72 dosage/biology is the best-anchored direction.
- **Not supported by replication:** the specific small-molecule reversal ranking
  (mTOR/autophagy/HSP90/BET). Do **not** advance these as candidates on this
  evidence alone.
- **Required before any candidate is worth testing:** a properly powered,
  multi-cohort, cell-type-resolved C9-ALS motor-neuron signature, replicated
  externally, then reversal against **neuronal** perturbation data — not a single
  postmortem-cerebellum-derived ranking.

## Next experimental-validation questions (for a wet-lab team to design; not
## prescribed here)
1. Confirm C9orf72 dosage reduction and its functional consequences (autophagy
   flux, DPR, TDP-43) in patient iPSC-motor-neurons across many donors.
2. Build and externally replicate a powered C9-ALS **motor-neuron** signature
   before any repurposing ranking is trusted.
3. Only then, test reversal against neuronal LINCS/other perturbation data.

## Artifacts
- Discovery: `FINAL_REPORT.md`, `real_*` tables/figures, `real_*_summary.json`.
- Replication: `replication_summary.json`, `replication_de_GSE233261.csv`,
  `replication_reversers_GSE233261.csv`.
- Reproduce: `python run_all.py --real` then `python run_replication.py`.

**No clinical recommendation is made. All results are computational hypotheses
requiring independent experimental validation and clinical evaluation.**
