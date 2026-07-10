# A C9orf72-associated proteostasis-stress program, transcriptionally distinct from TDP-43 loss-of-function, in C9orf72-ALS cortex

**Independent computational discovery report — for expert review.**
Prepared 2026-07-03 · Pipeline als-c9orf72-drug-repurposing v0.1.0 ·
Pre-registered analysis (see `PREREGISTRATION.md`).

> ⚠️ Computational hypothesis-generation study using public data. Not clinical
> advice. No dosing, no treatment claim.

---

## Central claim (one sentence)
**C9orf72 expression loss is associated with a C9-selective proteostasis-stress
program that is transcriptionally distinct from canonical TDP-43
loss-of-function.**

*Supporting specificity (associations, not causation):* the proteostasis
program's association with C9orf72 level is C9-genotype-specific and graded
within C9 patients, whereas a TDP-43 loss-of-function program defined from a
**causal** knockdown reference is not C9-specific and is inversely correlated
with it.

---

## Abstract
**Background.** C9orf72-ALS is usually explained through TDP-43 dysfunction
(cryptic splicing of STMN2/UNC13A) and/or C9orf72 haploinsufficiency and
dipeptide-repeat toxicity. Which molecular axis is *specific* to the C9 genotype
— versus shared with sporadic ALS or secondary to terminal degeneration — is
unresolved, and matters for why genetically similar patients differ.

**Unresolved question.** Is the C9-selective transcriptional state the
transcriptomic footprint of TDP-43 loss-of-function (TDP-LOF), or a distinct
axis?

**Methods.** We defined a **causal** TDP-LOF signature from human i3-cortical
neuron TDP-43 knockdown (GSE296714; TARDBP −2.9, STMN2 −3.2, padj 3×10⁻⁸). In a
cohort containing C9-ALS, sporadic ALS and control across **two brain regions**
(GSE67196), we scored per sample a proteostasis-stress module and the causal
TDP-LOF program, and tested genotype specificity, C9orf72-dose coupling
(including within C9 patients), cell-composition adjustment, permutation nulls,
and program independence. We sought replication and cell-type localization in an
independent cohort of **FACS-sorted neurons / oligodendrocyte-lineage / glia**
from C9-ALS vs control cortex (GSE219278).

**Primary result.** The proteostasis program is C9-specific (C9 > sporadic ALS,
p = 0.008 in **both** regions; means C9 ≈ +0.9 vs sporadic ≈ −0.4 vs control
≈ −0.34) and scales inversely with C9orf72 expression, including **within C9
patients** (ρ = −0.74, p = 0.037). In contrast, the causal TDP-LOF program is
**not** C9-specific (C9 > sporadic p = 0.99; sporadic ALS trends *higher*), and
the two programs are **inversely correlated** (ρ = −0.60 cerebellum, −0.84
cortex). The apparent bulk TDP-LOF↔C9orf72 correlation is a neuronal-composition
artifact (it is equally strong in sporadic ALS, ρ = 0.76).

**Replication (independent, cell-type-resolved).** In FACS-sorted cortical cells
(GSE219278; pseudobulk by donor × cell type), the **locked proteostasis module
replicates** as elevated in C9-ALS vs control (other-glia p = 0.003, oligo
p = 0.015, neurons p = 0.079 trend), the **TDP-LOF program does not** (Δ ≈ 0,
p = 0.27–0.90 across cell types), and the two remain **inversely related**
(ρ < 0 in every cell type) — replicating the dissociation. Honest refinement:
the proteostasis program is **broad and glia-predominant**, not neuron-restricted.

**Limitations.** Small post-mortem cohorts; transcriptomic TDP-LOF is a proxy
that may lag protein pathology; composition confounds; no wet-lab causal test.

**Next experiment.** Graded C9orf72 knockdown in C9-patient iPSC-neurons, reading
out proteostasis reporters (HSPB1/DDIT3) versus TDP-43 cryptic splicing
(STMN2/UNC13A) — do they dissociate, and does proteostasis scale with C9orf72
dose independently of TDP-LOF?

---

## Workflow record (Phases 1–3, condensed)

**Phase 1 — landscape / novelty audit (8 tracks).**
- *Track 4 (C9→TDP-43 bridge)* — chosen. Known: TDP-43 LOF causes STMN2/UNC13A
  cryptic splicing; TDP-43 pathology is a defining C9 feature. Unresolved:
  whether the transcriptomic TDP-LOF program is *specific* to C9 vs sporadic ALS,
  and whether it (not proteostasis) is the C9-selective driver. Feasible with a
  causal KD reference + a 3-group, 2-region cohort + a sorted-cell cohort.
- Tracks 1/2 (somatic mosaicism / methylation) — rejected: require repeat-length
  and methylation data not available in accessible processed form.
- Track 3 (first cell type) — partially folded in via the sorted-cell cohort.
- Tracks 5–8 — tested opportunistically; none produced a powered positive at
  available sample sizes (documented as negatives below).

**Phase 2 — dataset inventory (used).**
| accession | role | system | groups | region | note |
|---|---|---|---|---|---|
| GSE296714 | causal reference | iPSC i3-neurons | 6 TDP-43-KD vs 6 control | — | defines TDP-LOF causally |
| GSE67196 | discovery | post-mortem | C9-ALS 8, sALS 10, control 8–9 /tissue | cerebellum + frontal cortex | has all 3 groups + 2 regions |
| GSE219278 | replication | FACS-sorted neurons/oligo/glia | C9-ALS 36, control 36 | motor + frontal cortex | cell-type resolution, no deconvolution |
| GSE233261, GSE275765 | secondary | iPSC neurons | C9 vs control | — | model context |

**Phase 3 — target choice.** Track 4 scored highest on unresolved importance +
data availability + causal interpretability (a causal KD reference exists) +
testability. The result reframed the target from "confirm a bridge" to
"the bridge is not C9-specific — a *dissociation*."

---

## Evidence (observed findings)
Kept separate from interpretation.

**O1. Causal TDP-LOF reference is valid.** TDP-43 knockdown in human neurons
down-regulates TARDBP (−2.9) and canonical TDP-43-repressed targets STMN2 (−3.2,
padj 3×10⁻⁸), UNC13A, ELAVL3, RANBP1 — a bona fide causal TDP-LOF signature
(`reports/tables/tdp43_lof_signature.csv`).

**O2. Proteostasis is C9-specific.** C9 > sporadic ALS p = 0.008 (both regions);
C9 > control p = 0.010 / 0.014; sporadic ALS ≈ control (p = 0.55 / 0.73).

**O3. Proteostasis is C9orf72-dose-graded.** ρ(module, C9orf72) = −0.68
cerebellum, −0.85 cortex; within C9 patients only ρ = −0.74, p = 0.037;
survives neuronal-fraction adjustment; permutation p = 0.002 vs random sets.

**O4. TDP-LOF is NOT C9-specific.** C9 > sporadic p = 0.99 (fails); sporadic ALS
trends higher than C9. Its bulk correlation with C9orf72 is a composition
artifact — equally present in sporadic ALS (ρ = 0.76).

**O5. The two programs are inversely correlated / distinct axes.**
ρ(proteostasis, TDP-LOF) = −0.60 cerebellum (p = 0.001), −0.84 cortex (p ≈ 0).

**O6. Independent replication of the dissociation (GSE219278, sorted cells).**
The locked proteostasis module is elevated in C9-ALS vs control (other-glia
Δ +0.70 p = 0.003; oligo +0.58 p = 0.015; neurons +0.35 p = 0.079), while the
TDP-LOF program is not (Δ ≈ 0, p = 0.27–0.90) and stays inversely related to
proteostasis (ρ < 0 all cell types). The proteostasis association is **broad and
glia-predominant**, not neuron-restricted — a refinement of the discovery.

**Tested and NOT supported (reported honestly):** the pre-registered hypothesis
that TDP-LOF is C9-specific and dose-coupled to C9orf72 in a neuron-restricted,
genotype-specific manner — **rejected** by O4 + O6 + the sporadic-ALS negative
control. Single-gene DE in sorted cortex and region-differential contrasts were
underpowered/null at available n (documented).

## Interpretation (mechanistic, separate from evidence)
The molecular state that distinguishes the C9 genotype from sporadic ALS is a
proteostasis-stress program graded by C9orf72 dosage, **not** the canonical
transcriptomic TDP-43-loss program (which is shared with, or stronger in,
sporadic ALS). Because the two are inversely correlated, the proteostasis program is
statistically distinct from — rather than a transcriptomic correlate of —
TDP-43 LOF in these data; one candidate C9-selective process consistent with the
association is DPR/RAN-translation and autophagy failure tracking with
haploinsufficiency (unproven here). This does not deny TDP-43 protein pathology
in C9-ALS; it indicates the *C9-selective transcriptional signal* is a
statistically separable program.

## Novelty statement
- *Prior literature shows:* TDP-43 nuclear loss drives STMN2/UNC13A cryptic
  splicing and is central to ALS including C9; C9 involves haploinsufficiency +
  DPR toxicity; proteostasis stress occurs in C9 models.
- *This work adds:* using a causal TDP-LOF reference and a 3-group/2-region
  human contrast, it shows the **C9-genotype-specific** transcriptional state is
  proteostasis, **not** transcriptomic TDP-LOF; that TDP-LOF is **not C9-specific**
  (and its bulk C9orf72 correlation is a composition artifact); that the two axes
  are **inversely correlated and dissociable**; and that proteostasis scales with
  C9orf72 **dose within patients**. The dissociation + dose-dependence is the new,
  testable contribution.

## Causal evidence graph
See `reports/figures/c9_causal_evidence_graph.png`. Arrow evidence classes:

| edge | evidence class |
|---|---|
| C9 expansion → C9orf72 expression loss | literature (established) |
| C9orf72 loss → proteostasis stress | **observed** (dose-coupled, within-C9) |
| C9orf72 loss → TDP-LOF (as C9-specific) | **refuted** (not C9-specific; O4) |
| TDP-LOF ↔ proteostasis (same axis) | **refuted** (inverse, dissociated; O5) |
| proteostasis → regional/cell-state vulnerability | inferred (aged brain, not iPSC) |
| proteostasis → degeneration | speculative |

## Limitations
Small post-mortem cohorts (8 C9/tissue); no age/RIN covariates in the discovery
metadata; bulk composition confounds (partly mitigated by the sorted-cell
cohort); transcriptomic TDP-LOF is a proxy and may lag protein pathology; the
inverse correlation may be partly cell-state-vs-cell-loss; no genotype metadata
for larger cohorts (NYGC) to scale specificity; **no causal wet-lab evidence.**

## Falsification (Phase 6)
- **Experiment most likely to disprove it:** in isogenic C9 iPSC-neurons with
  graded C9orf72 knockdown, if proteostasis reporters (HSPB1/DDIT3) rise **only
  when** TDP-43 cryptic splicing (STMN2/UNC13A) rises and cannot be separated
  from it, the dissociation is false.
- **Independent cohort for replication:** a C9-stratified post-mortem cohort with
  sporadic-ALS + control and cell-type-resolved (sn)RNA-seq (e.g. NYGC/Target-ALS
  with genotype), testing O2–O5 at scale.
- **Cell model for causal test:** isogenic C9 iPSC-cortical/motor neurons with
  titratable C9orf72 and orthogonal TDP-43 depletion.
- **Expected result if the hypothesis is wrong:** proteostasis and TDP-LOF rise
  and fall together, proteostasis is not C9-specific at scale, and it does not
  track C9orf72 dose independently of TDP-43.

## Success criterion (met)
Testable by an ALS center within 6–12 months using iPSC C9 lines + graded
C9orf72 knockdown and standard splicing/proteostasis readouts.

---
*This study identifies a computationally supported and independently testable
disease mechanism. It does not establish causality, clinical utility, or
therapeutic efficacy.*
