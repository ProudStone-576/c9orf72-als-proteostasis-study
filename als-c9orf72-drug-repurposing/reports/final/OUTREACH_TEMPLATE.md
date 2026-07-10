# Outreach template — approach ALS labs with the experiment, not a treatment claim

Frame: a testable mechanism + a defined experiment. No therapeutic claim.

## Short email / message
> Subject: Testable C9orf72 mechanism — proposal for a 4-condition isogenic
> iPSC-neuron experiment
>
> I ran an independent computational analysis of public C9orf72-ALS
> transcriptomes and identified a **C9-selective proteostasis-stress program
> associated with C9orf72 expression loss that is transcriptionally distinct from
> canonical TDP-43 loss-of-function** (defined against a TDP-43-knockdown
> reference). It is C9-specific vs sporadic ALS, graded with C9orf72 level within
> patients, and replicates in an independent FACS-sorted cohort; TDP-43
> loss-of-function is *not* C9-specific and is inversely correlated with it.
>
> I am **not** proposing a treatment. I am proposing a **four-condition isogenic
> iPSC-neuron experiment** (baseline / graded C9orf72 knockdown / independent
> TDP-43 depletion / combined) with proteostasis readouts (HSPB1, DDIT3, HSPA5,
> ubiquitin aggregates, autophagic flux) versus TDP-43-LOF readouts (STMN2 and
> UNC13A cryptic splicing) to determine **whether the two axes are causally
> separable**. Decision rule is pre-specified.
>
> Full report, pre-registration, methods, and reproducible code (one command)
> are attached / at [repo link]. I would value 20 minutes to see if this is worth
> testing in your lab.

## One-line framing
"I identified a C9-selective proteostasis program associated with C9orf72
expression and distinct from transcriptomic TDP-43 loss-of-function; I am
proposing a four-condition isogenic iPSC-neuron experiment to determine whether
the axes are causally separable."

## What to attach
- `ABSTRACT_300.md` (or the visual abstract PNG/HTML).
- `DISCOVERY_SUBMISSION.md` (full report, association wording).
- `EXPERIMENTAL_VALIDATION_PLAN.md` (4-condition design + decision rule).
- `METHODS_SUPPLEMENT.md`; link to the repo (`reproduce.py`, v0.1.0 tag).

## Guardrails when discussing
- Say "associated", not "causes". Reserve "causal" for the TDP-43-knockdown
  reference only.
- Lead with the experiment and the decision rule, not the hypothesis's appeal.
- State limitations up front (small cohorts, post-mortem, no wet-lab evidence yet).
- Never imply clinical utility or a therapy.
