# Key Finding — A C9orf72-Selective Proteostasis-Stress Signature in ALS Brain

> ⚠️ **Computational hypothesis generation only.** No clinical, diagnostic,
> dosing, or treatment recommendation. Findings need experimental validation and
> clinical evaluation. No compound is claimed to treat, slow, or cure ALS.

**Date:** 2026-07-03 · Data: GEO **GSE67196** (Prudencio 2015), reanalysed.
Reproduce: `python run_c9_specific_analysis.py`.

---

## The finding in one sentence
The transcriptional program that separates **C9orf72-ALS from *sporadic* ALS**
in post-mortem brain — replicated across **two independent regions (cerebellum
and frontal cortex)** — is a coordinated **proteostasis-stress response**:
heat-shock chaperones + the unfolded-protein response + the PERK–CHOP integrated
stress response, coupled to **mTORC1 signalling**. It is **selectively elevated
in C9-ALS and essentially absent in sporadic ALS.**

## Why this is a distinct angle
Almost all ALS transcriptomic repurposing treats "ALS" as one disease and
contrasts ALS vs control. That mixes (a) generic ALS biology and (b) generic
post-mortem-brain signal into the "disease signature." GSE67196 uniquely carries
**c9ALS + sporadic ALS + control in the same cohort and two tissues**, letting us
subtract sporadic ALS and isolate the **genotype-specific** residual:

```
C9-specific effect(gene) = log2FC(c9ALS vs control) − log2FC(sALS vs control)
```
kept only when (i) large, (ii) confirmed by the direct c9ALS-vs-sALS contrast,
and (iii) **replicated in the same direction in both brain regions**.

## The evidence

**1. A 27-gene cross-tissue C9-specific core.** Dominated by chaperones and
stress-response genes:
- Chaperones / co-chaperones: **HSPB1** (HSP27), **DNAJB1** (HSP40), **CRYAB**
  (αB-crystallin), **SERPINH1** (HSP47), **BAG3** (chaperone-assisted autophagy).
- Integrated stress response / ER stress: **DDIT3** (CHOP), **PPP1R15A**
  (GADD34), **DEDD2**, **TGIF1**.
- Plus **C9orf72 itself down** (the haploinsufficiency positive control).

**2. Enrichment is unambiguous and independently confirmed (Enrichr):**
- Curated mechanism sets: `protein_homeostasis` is the top hit (fold 24.5,
  BH p = 0.028).
- GO Biological Process: **"response to unfolded protein" (GO:0006986),
  adj-p ≈ 5×10⁻⁵** (HSPB1, DNAJB1, BAG3, DDIT3, SERPINH1, HSPA1A/B …), plus
  "regulation of cellular response to heat/stress."
- MSigDB Hallmark: **mTORC1 signalling (adj-p ≈ 3×10⁻³)** and PI3K/AKT/mTOR.

**3. It is C9-SELECTIVE, not generic ALS (the key control).** A z-scored
proteostasis-module score per sample, tested across the three groups in each
tissue:

| tissue | control | sporadic ALS | C9-ALS | C9 vs sALS | C9 vs ctrl | **sALS vs ctrl** |
|---|---|---|---|---|---|---|
| cerebellum | −0.34 | −0.44 | **+0.89** | p=0.008 | p=0.010 | **p=0.55 (null)** |
| frontal cortex | −0.35 | −0.41 | **+0.90** | p=0.008 | p=0.014 | **p=0.73 (null)** |

Sporadic ALS looks like controls; only C9-ALS is elevated — in **both** regions.
(p=0.0078 is the minimum attainable for these group sizes, i.e. near-complete
separation.) Figure: `reports/figures/c9_proteostasis_module_by_group.png`;
specificity scatters: `c9_specificity_scatter_*.png`.

## Interpretation
This is the transcriptional fingerprint of **C9-specific proteotoxic stress** —
consistent with dipeptide-repeat (DPR) / RAN-translation products, which are
unique to the C9orf72 expansion, overloading the chaperone and translational-
stress machinery. Sporadic ALS, lacking that insult, does not mount it.

**Therapeutic reframing (important):** the up-regulated core is an *adaptive,
protective* chaperone/autophagy response (HSPB1/BAG3/CRYAB/DNAJB1). So the
rational hypothesis is **not to suppress it** (why a naïve "signature reversal"
found nothing coherent on this refined set) but to **augment proteostatic
capacity** and/or modulate the maladaptive PERK–CHOP/GADD34 branch:
- HSF1 activation / HSP co-inducers (chaperone-boosting) — a class that has been
  clinically explored in ALS broadly;
- BAG3–HSPB8 chaperone-assisted selective autophagy enhancement;
- integrated-stress-response modulation targeting the CHOP/GADD34 axis;
- the mTORC1 enrichment independently nominates autophagy modulation.

The strongest, testable clinical-research hypothesis this generates: **proteostasis-
targeting agents should be evaluated in *C9orf72-stratified* patients, not
unselected ALS** — a plausible reason broad ALS trials of such agents have been
inconclusive. Stated as a hypothesis only.

## Honest limitations
- Small n (c9=8, sALS=10, control=8–9 per tissue); FDR-underpowered — the module
  test is significant because separation is near-complete, but the cohort is one
  study.
- Post-mortem bulk brain: cell-type composition, RIN, PMI confounds; not
  motor-neuron-resolved.
- Two tissues of one cohort = strong internal, not external, replication. An
  independent iPSC-neuron set (GSE233261) confirmed **C9orf72 down-regulation**
  but was too small/different to test the module (see `replication_summary.json`).
- Chaperone induction can be protective *or*, if maladaptive, harmful; direction
  of therapeutic benefit is unproven.
- Association ≠ causation; a signature ≠ a drug target.

## What would confirm it
1. Score the proteostasis module in an independent, larger C9-stratified cohort
   (e.g. NYGC/Answer ALS) and in C9 iPSC-motor-neurons across many donors.
2. Test whether DPR burden correlates with module activation.
3. In C9 iPSC-motor-neuron models, test whether **augmenting** (not suppressing)
   proteostasis (HSF1/HSP co-induction, BAG3–HSPB8 autophagy, ISR modulation)
   improves survival and reduces DPR/TDP-43 pathology.

**No clinical recommendation is made. All results are computational hypotheses
requiring independent experimental validation and clinical evaluation.**
