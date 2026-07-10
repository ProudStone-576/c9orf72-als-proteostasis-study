# Pre-registration — C9orf72 → TDP-43 loss-of-function coupling

Registered BEFORE running the final human-tissue tests. Track 4 (C9→TDP-43 bridge).

## Primary hypothesis
In C9orf72-ALS human brain, activation of a **causally-defined TDP-43 loss-of-
function (TDP-LOF) transcriptional program** is quantitatively coupled to
**C9orf72 expression loss**, and this coupling is:
- (H1) C9-genotype-**specific** — present in C9-ALS, absent (as a *coupling*) in
  sporadic ALS, even though sporadic ALS also has TDP-43 pathology;
- (H2) **dose-dependent** — TDP-LOF scales with C9orf72 level, including *within
  C9 patients only* (removing disease-status confound);
- (H3) **neuron-restricted** — elevated in physically sorted C9-ALS neurons but
  not in sorted glia (independent cohort);
- (H4) **regionally patterned** across brain regions.

## Definitions (fixed in advance)
- **TDP-LOF signature**: top up/down genes from TDP-43 **knockdown vs control**
  in human i3-cortical neurons (GSE296714, 6v6) — a *causal* reference for
  TDP-43 loss.
- **TDP-LOF score** (per sample): mean z(up-genes) − mean z(down-genes).
- **C9orf72 dose**: C9orf72 gene expression (log2 CPM) per sample.
- **Neuronal fraction proxy**: mean z of pan-neuronal markers (RBFOX3, SYT1,
  SNAP25, NEFL, MAP2, GAP43, SYP) — used as a covariate to test cell-composition
  confounding.

## Datasets (roles fixed in advance)
- Causal reference: GSE296714 (i3-neuron TDP-43 KD).
- Discovery: GSE67196 (C9-ALS / sporadic ALS / control; cerebellum + frontal
  cortex).
- Independent replication + cell-type localization: GSE219278 (FACS-sorted
  neurons / oligodendrocyte-lineage / other-glia; C9-ALS vs control; motor +
  frontal cortex).

## Negative controls / falsifiers (fixed in advance)
1. **Genotype specificity:** within sporadic ALS, TDP-LOF must NOT couple to
   C9orf72 (if it does, the coupling is generic, not C9-driven).
2. **Composition:** the C9orf72↔TDP-LOF coupling must survive adjustment for the
   neuronal-fraction proxy (else it is just neuron loss).
3. **Cell type:** sorted C9 neurons must show the elevation; sorted glia should
   be weaker/absent.
4. **Random gene sets:** size-matched random signatures must NOT reproduce the
   coupling (permutation null).

## Decision rule
The claim is supported only if H1 + H2 hold in discovery AND H3 replicates in the
independent sorted-cell cohort AND negative controls behave as specified. Any
failure is reported, not hidden. Effect sizes + p-values reported throughout;
this is discovery + one independent replication, not proof of causality.
