# Limitations and Ethical Boundaries

## This is hypothesis generation only
Every output is a **computational hypothesis**. Nothing here is a treatment,
diagnosis, dosing guidance, or clinical recommendation. **Every candidate
requires experimental validation and clinical evaluation.** No compound is
claimed to cure, slow, or treat ALS.

## Scientific limitations
1. **Association ≠ causation.** Differential expression reflects correlation
   with disease status, confounded by cell-type composition, batch, and
   postmortem factors (RIN, PMI, agonal state).
2. **Reversal ≠ efficacy.** A compound whose signature anti-correlates with the
   disease signature may still be inert, toxic, or fail to reach the CNS. The
   reversal score is a prioritization heuristic, not evidence of benefit.
3. **Perturbation data mismatch.** LINCS/CMap signatures come largely from
   non-neuronal cancer cell lines and fixed doses/times. Extrapolation to human
   motor neurons is a strong, untested assumption.
4. **Signature instability.** Small ALS cohorts, heterogeneous C9orf72
   penetrance, and platform differences make signatures fragile; replication is
   necessary but not sufficient.
5. **Cell-type resolution.** Bulk tissue mixes neurons, glia, and vasculature.
   Cell-type-specific and general findings are reported separately, but bulk
   data cannot fully resolve them.
6. **Gene-set / pathway choices.** Mechanism gene sets here are illustrative
   marker lists, not exhaustive curated pathways. Enrichment depends on the
   chosen background and sets.
7. **Scoring subjectivity.** Prioritization weights are analyst choices. They
   are exposed in `configs/scoring_weights.yaml`; run sensitivity analyses and
   never treat the score as ground truth.
8. **Missing / biased evidence.** "Prior neurodegeneration evidence" and
   "safety evidence" reflect what is published and public, subject to
   publication and reporting bias. Missing data is penalized, not imputed.
9. **Synthetic demo.** The bundled end-to-end run uses **synthetic** data to
   verify mechanics only. It carries **no** biological meaning.

## Ethical boundaries (enforced)
- No treatment, dosing, supplement, or self-medication advice.
- No clinical claims.
- No wet-lab protocols.
- No CRISPR guide sequences or gene-editing instructions.
- No claim that any compound cures/slows/treats ALS.
- Human review required before any real biological interpretation.
- Restricted/controlled datasets are never auto-downloaded.

## Intended use
For researchers to **generate and triage hypotheses** for downstream
experimental testing (e.g. iPSC-motor-neuron models) and independent review.
Not for patients, clinicians, or any medical decision-making.
