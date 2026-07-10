"""Compound-signature reversal analysis.

A drug repurposing candidate is interesting if its transcriptional signature
is ANTI-correlated with the disease signature: it pushes disease-up genes down
and disease-down genes up. We define the reversal score mathematically below
and always return the gene-overlap counts that back it.

We DO NOT claim efficacy. A high reversal score is a hypothesis, not a result.

Reversal score definitions
--------------------------
Let disease signature scores be s_g (signed log2fc) over disease genes G_d,
and drug signature scores be t_g over the drug's measured genes.

1) Correlation reversal (continuous), over shared genes S = G_d ∩ G_drug:
       corr_reversal = -spearman( s_S , t_S )
   Range ~[-1, 1]; higher (more positive) = stronger reversal.

2) Overlap reversal (set-based):
   Using drug up/down gene sets and disease up/down gene sets,
       reversing = |Dup ∩ drug_down| + |Ddown ∩ drug_up|
       aggravating = |Dup ∩ drug_up|   + |Ddown ∩ drug_down|
       overlap_reversal = (reversing - aggravating) / max(1, reversing + aggravating)
   Range [-1, 1]; higher = stronger reversal.

Both are rescaled to 0..1 for prioritization (see prioritization.py), but the
raw values and overlap counts are kept for transparency.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
from scipy import stats

from .signatures import DiseaseSignature


@dataclass
class CompoundSignature:
    """A single compound's transcriptional signature. scores: gene -> signed value."""

    compound_id: str
    scores: Dict[str, float]
    moa: str = ""                       # mechanism of action (annotation only)
    IS_SYNTHETIC: bool = False

    @property
    def up_genes(self) -> List[str]:
        return [g for g, v in self.scores.items() if v > 0]

    @property
    def down_genes(self) -> List[str]:
        return [g for g, v in self.scores.items() if v < 0]


def correlation_reversal(disease: DiseaseSignature, drug: CompoundSignature) -> Dict[str, float]:
    """Continuous reversal via negative Spearman correlation over shared genes."""
    shared = [g for g in disease.genes if g in drug.scores]
    n = len(shared)
    if n < 3:
        return {"corr_reversal": np.nan, "n_overlap": n}
    s = np.array([disease.scores[g] for g in shared])
    t = np.array([drug.scores[g] for g in shared])
    rho, _ = stats.spearmanr(s, t)
    return {"corr_reversal": float(-rho) if np.isfinite(rho) else np.nan, "n_overlap": n}


def overlap_reversal(disease: DiseaseSignature, drug: CompoundSignature) -> Dict[str, float]:
    """Set-based reversal with explicit reversing/aggravating gene counts."""
    d_up, d_down = set(disease.up_genes), set(disease.down_genes)
    g_up, g_down = set(drug.up_genes), set(drug.down_genes)
    reversing = len(d_up & g_down) + len(d_down & g_up)
    aggravating = len(d_up & g_up) + len(d_down & g_down)
    denom = max(1, reversing + aggravating)
    return {
        "overlap_reversal": (reversing - aggravating) / denom,
        "reversing_overlap": reversing,
        "aggravating_overlap": aggravating,
        "n_overlap": reversing + aggravating,
    }


def reversal_score(
    disease: DiseaseSignature,
    drug: CompoundSignature,
    min_overlap: int = 10,
) -> Dict[str, float]:
    """Combine correlation and overlap reversal; penalize thin overlaps.

    The returned `reversal_score` is on a 0..1 scale (0.5 = neutral) and is
    down-weighted toward neutral when the shared-gene overlap is below
    `min_overlap`, so weak/incomplete signatures cannot score high by luck.
    """
    corr = correlation_reversal(disease, drug)
    ov = overlap_reversal(disease, drug)

    # Map each raw metric from [-1,1] to [0,1]; NaN -> neutral 0.5.
    corr_01 = 0.5 if np.isnan(corr["corr_reversal"]) else (corr["corr_reversal"] + 1) / 2
    ov_01 = (ov["overlap_reversal"] + 1) / 2
    combined = float(np.mean([corr_01, ov_01]))

    # Confidence shrink toward 0.5 when overlap is small.
    n_overlap = max(corr["n_overlap"], ov["n_overlap"])
    confidence = min(1.0, n_overlap / float(min_overlap)) if min_overlap > 0 else 1.0
    shrunk = 0.5 + (combined - 0.5) * confidence

    return {
        "compound_id": drug.compound_id,
        "reversal_score": shrunk,
        "reversal_score_raw": combined,
        "corr_reversal": corr["corr_reversal"],
        "overlap_reversal": ov["overlap_reversal"],
        "reversing_overlap": ov["reversing_overlap"],
        "aggravating_overlap": ov["aggravating_overlap"],
        "n_overlap": n_overlap,
        "confidence": confidence,
    }


def score_compound_library(
    disease: DiseaseSignature,
    compounds: List[CompoundSignature],
    min_overlap: int = 10,
) -> pd.DataFrame:
    """Score a list of compounds; return a table sorted by reversal_score."""
    rows = [reversal_score(disease, c, min_overlap=min_overlap) for c in compounds]
    df = pd.DataFrame(rows).set_index("compound_id")
    return df.sort_values("reversal_score", ascending=False)


# --------------------------------------------------------------------------- #
# Synthetic compound library for the demo
# --------------------------------------------------------------------------- #
def make_synthetic_compounds(
    disease: DiseaseSignature,
    gene_universe: List[str],
    n_compounds: int = 40,
    n_reversing: int = 5,
    seed: int = 42,
) -> List[CompoundSignature]:
    """Build a labelled-synthetic compound library.

    `n_reversing` compounds are engineered to anti-correlate with the disease
    signature (strong reversers). The rest are random/noise or partial. All are
    flagged IS_SYNTHETIC=True.
    """
    rng = np.random.default_rng(seed)
    compounds: List[CompoundSignature] = []
    d_up, d_down = disease.up_genes, disease.down_genes

    for i in range(n_compounds):
        is_reverser = i < n_reversing
        scores: Dict[str, float] = {}
        if is_reverser:
            # Push disease-up genes down and disease-down genes up.
            for g in d_up:
                scores[g] = -abs(rng.normal(1.2, 0.3))
            for g in d_down:
                scores[g] = abs(rng.normal(1.2, 0.3))
            # add some noise genes
            extra = rng.choice(gene_universe, size=50, replace=False)
            for g in extra:
                scores.setdefault(g, rng.normal(0, 0.5))
            moa = "synthetic_reverser"
        else:
            # Random signature over a random subset of the gene universe.
            k = rng.integers(80, 200)
            genes = rng.choice(gene_universe, size=int(k), replace=False)
            for g in genes:
                scores[g] = rng.normal(0, 1.0)
            moa = "synthetic_random"
        compounds.append(
            CompoundSignature(
                compound_id=f"SYN_CPD_{i:03d}",
                scores=scores,
                moa=moa,
                IS_SYNTHETIC=True,
            )
        )
    return compounds
