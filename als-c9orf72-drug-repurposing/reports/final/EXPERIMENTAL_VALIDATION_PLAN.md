# Experimental validation plan — are the C9orf72-proteostasis and TDP-43-LOF axes separable?

**Purpose.** Convert the computational association (v0.1.0) into a wet-lab test
of whether the C9-selective proteostasis-stress program can be engaged
independently of TDP-43 loss-of-function.

> Computational hypothesis only. This plan is a proposal for an ALS lab; it makes
> no treatment claim. Decision rule is fixed BEFORE any data are collected.

## Hypothesis under test
C9orf72 expression loss is associated with a proteostasis-stress program that is
transcriptionally distinct from TDP-43 loss-of-function. The experiment asks
whether reducing C9orf72 engages proteostasis markers **without** requiring
TDP-43 loss-of-function.

## Model
Isogenic C9orf72 iPSC-derived **cortical or motor neurons** (same genetic
background; a patient C9 line with an isogenic repeat-corrected control is
ideal). Neurons matured ≥ day 30. n ≥ 4 differentiations per condition; 2
independent iPSC lines if feasible.

## Design — 4 conditions (2×2, C9orf72 × TDP-43)
| # | condition | C9orf72 | TDP-43 |
|---|---|---|---|
| 1 | Baseline | normal | normal |
| 2 | **Graded C9orf72 knockdown** | reduced (dose series: ~25/50/75%) | normal |
| 3 | **Independent TDP-43 depletion** | normal | depleted |
| 4 | **Combined** | reduced | depleted |

- C9orf72 knockdown: siRNA/shRNA or CRISPRi, titrated to a dose series (the
  computational association is *graded*, so a dose series is essential, not a
  single knockdown).
- TDP-43 depletion: independent siRNA/shRNA or degron, matched depletion level.
- Include non-targeting controls; confirm on-target knockdown by qPCR/Western.

## Readouts (pre-specified)
**Proteostasis (the C9-associated program):**
- mRNA/protein: **HSPB1, DDIT3 (CHOP), HSPA5 (BiP)** — the locked module's
  chaperone + ISR arms.
- **Ubiquitin/p62 aggregates** (immunocytochemistry, insoluble fraction).
- **Autophagic flux** (LC3-II ± bafilomycin; p62 turnover).

**TDP-43 loss-of-function (the axis to separate from):**
- **STMN2** truncated/cryptic transcript and **UNC13A cryptic exon** inclusion
  (RT-PCR / targeted RNA-seq) — the canonical, quantitative TDP-43-LOF readouts.
- TDP-43 nuclear:cytoplasmic ratio.

**Disease impact (secondary):**
- Neuronal survival (longitudinal imaging), neurite length, stress-granule
  formation (G3BP1), and electrophysiology (MEA) where available.

## Pre-specified DECISION RULE (locked before running)
- **Hypothesis SURVIVES** if graded C9orf72 reduction (condition 2) **increases
  proteostasis markers (HSPB1/DDIT3/HSPA5, aggregates, or flux) even when TDP-43
  cryptic splicing (STMN2/UNC13A) remains low or unchanged** — i.e. proteostasis
  moves on the C9orf72 axis without requiring TDP-43 LOF, and scales with the
  knockdown dose.
- **Hypothesis FAILS** if proteostasis markers **rise only alongside TDP-43
  loss-of-function** (condition 3/4) and cannot be elevated by C9orf72 reduction
  alone (condition 2 ≈ condition 1 on proteostasis).

## Interpretation grid
| condition-2 proteostasis | condition-2 STMN2/UNC13A cryptic | reading |
|---|---|---|
| ↑ (dose-graded) | unchanged/low | **axes separable → hypothesis supported** |
| ↑ | ↑ (proportionate) | confounded — cannot separate → not supported |
| unchanged | — | C9orf72 reduction alone insufficient → not supported |

## Analysis
- Two-way design: main effect of C9orf72 knockdown, main effect of TDP-43
  depletion, and **interaction** on each proteostasis readout.
- Dose-response (condition 2 series) tested by trend test.
- Report effect sizes + CIs; pre-registered primary endpoint = HSPB1/DDIT3
  protein under condition 2 vs 1 with STMN2 cryptic held low.

## Feasibility
Standard iPSC-neuron + knockdown + RT-PCR/ICC/MEA methods; ~6–12 months for a lab
with an isogenic C9 line. No new reagents required beyond standard knockdown
tools and cryptic-splicing primers.

*This plan tests a computationally supported, independently testable mechanism.
It does not establish causality, clinical utility, or therapeutic efficacy.*
