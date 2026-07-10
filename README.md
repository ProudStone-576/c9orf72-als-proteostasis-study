# ALS — machine learning & drug-repurposing workspace

Working repository for **computational, hypothesis-generation** work on
amyotrophic lateral sclerosis (ALS). It bundles exploratory analysis of ALS
clinical/lab datasets together with a self-contained C9orf72 drug-repurposing
study (included as a submodule).

> ⚠️ **Hypothesis generation only.** Nothing here is a treatment, diagnosis,
> dose, supplement, or clinical recommendation. No compound is claimed to cure,
> slow, or treat ALS. Association is not causation. Every result requires
> independent experimental validation and clinical evaluation.

## Privacy — no data in this repo

Patient-level and clinical datasets are **deliberately excluded** and must never
be committed:

- `*.xlsx`, `*.csv`, `*.tsv`, `*.parquet`, and the `data/` tree are blocked by
  [`.gitignore`](.gitignore), along with secrets (`.env`, keys, tokens,
  credentials).
- Datasets live on the local machine only. Do **not** commit raw patient-level
  files, private exports, or API keys unless a license explicitly permits
  redistribution.
- To include a small, license-clean sample deliberately, force-add it:
  `git add -f <path>`.

If you clone this repo you will **not** receive any dataset — that is intended.

## Layout

```
.
├── Untitled.ipynb                 exploratory ALS clinical/lab EDA (outputs stripped)
├── als-c9orf72-drug-repurposing/  C9orf72-ALS study (git submodule, see its README)
├── settings/                      local tooling config
└── .gitignore                     data & secret exclusions
```

The substantive scientific pipeline — disease signature, compound reversal,
candidate prioritization, reports, and tests — lives in the
**`als-c9orf72-drug-repurposing`** submodule. Read
[`als-c9orf72-drug-repurposing/README.md`](als-c9orf72-drug-repurposing/README.md)
for methods, the headline association (C9orf72 loss ↔ a C9-selective
proteostasis-stress program — association, not causation), and how to reproduce.

## Getting the submodule

```bash
git clone --recurse-submodules <this-repo-url>
# or, after a plain clone:
git submodule update --init --recursive
```

## Notebooks

`Untitled.ipynb` is exploration only; its cell outputs are stripped so no data
rows are stored in git. Point it at your **local** copy of the dataset to
re-run. Keep reusable logic in the submodule's `src/`, not in notebooks.

## Scientific boundaries

This workspace must not recommend treatment/dosing, make clinical claims,
generate wet-lab or gene-editing protocols, or treat correlation as causation.
See [`../CLAUDE.md`](../CLAUDE.md) and the submodule's `docs/limitations.md`.
When in doubt, add the disclaimer, not the claim.
