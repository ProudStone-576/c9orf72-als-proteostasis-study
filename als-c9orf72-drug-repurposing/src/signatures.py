"""Disease signature construction and cross-dataset replication.

A "signature" is a set of up- and down-regulated genes (with effect sizes)
derived from a DE table. Replication compares signatures from independent
datasets by direction agreement, rank correlation, and gene overlap. A
consensus signature is built only from replicated / strongly-supported genes.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy import stats


@dataclass
class DiseaseSignature:
    """Directional signature. `scores` maps gene -> signed effect (log2fc)."""

    up_genes: List[str]
    down_genes: List[str]
    scores: Dict[str, float] = field(default_factory=dict)

    @property
    def genes(self) -> List[str]:
        return list(self.up_genes) + list(self.down_genes)

    def to_frame(self) -> pd.DataFrame:
        rows = [{"gene": g, "direction": "up", "score": self.scores.get(g, np.nan)}
                for g in self.up_genes]
        rows += [{"gene": g, "direction": "down", "score": self.scores.get(g, np.nan)}
                 for g in self.down_genes]
        return pd.DataFrame(rows)


def build_signature(
    de: pd.DataFrame,
    padj_threshold: float = 0.05,
    log2fc_threshold: float = 1.0,
    top_n: int | None = 200,
) -> DiseaseSignature:
    """Build a directional signature from a DE table.

    Keeps genes passing padj and |log2fc| thresholds, then optionally the top_n
    per direction by absolute effect size.
    """
    sig = de[(de["padj"] < padj_threshold) & (de["log2fc"].abs() >= log2fc_threshold)]
    up = sig[sig["log2fc"] > 0].sort_values("log2fc", ascending=False)
    down = sig[sig["log2fc"] < 0].sort_values("log2fc", ascending=True)
    if top_n is not None:
        up = up.head(top_n)
        down = down.head(top_n)
    scores = {**up["log2fc"].to_dict(), **down["log2fc"].to_dict()}
    return DiseaseSignature(
        up_genes=list(up.index), down_genes=list(down.index), scores=scores
    )


def build_ranked_signature(
    de: pd.DataFrame,
    top_n: int = 150,
    rank_by: str = "signed_logp",
) -> DiseaseSignature:
    """Build a rank-based directional signature (CMap/LINCS style).

    No significance cutoff: take the top_n genes most up in disease and the
    top_n most down, ranked by a signed statistic. This is the standard input
    to signature-reversal / connectivity analysis, and is appropriate when
    per-gene FDR is underpowered (small n) but the ranked profile still carries
    a coherent directional signal.

    rank_by:
      - "signed_logp": sign(log2fc) * -log10(pvalue)  (default; balances
        direction and evidence)
      - "stat":        the test statistic column
      - "log2fc":      fold change only
    """
    d = de.copy()
    if rank_by == "signed_logp":
        d["_rank"] = np.sign(d["log2fc"]) * -np.log10(d["pvalue"].clip(lower=1e-300))
    elif rank_by == "stat":
        d["_rank"] = d["stat"]
    elif rank_by == "log2fc":
        d["_rank"] = d["log2fc"]
    else:
        raise ValueError(f"unknown rank_by: {rank_by}")
    d = d.dropna(subset=["_rank"])
    up = d.sort_values("_rank", ascending=False).head(top_n)
    down = d.sort_values("_rank", ascending=True).head(top_n)
    # guard against overlap when top_n is large relative to gene count
    down = down.loc[~down.index.isin(up.index)]
    scores = {**up["log2fc"].to_dict(), **down["log2fc"].to_dict()}
    return DiseaseSignature(
        up_genes=list(up.index), down_genes=list(down.index), scores=scores
    )


def direction_agreement(de_a: pd.DataFrame, de_b: pd.DataFrame, genes: List[str]) -> float:
    """Fraction of `genes` whose log2fc sign agrees between two DE tables."""
    shared = [g for g in genes if g in de_a.index and g in de_b.index]
    if not shared:
        return np.nan
    sa = np.sign(de_a.loc[shared, "log2fc"].to_numpy())
    sb = np.sign(de_b.loc[shared, "log2fc"].to_numpy())
    nonzero = (sa != 0) & (sb != 0)
    if nonzero.sum() == 0:
        return np.nan
    return float((sa[nonzero] == sb[nonzero]).mean())


def rank_correlation(de_a: pd.DataFrame, de_b: pd.DataFrame, method: str = "spearman") -> float:
    """Rank correlation of log2fc over the shared gene universe."""
    shared = de_a.index.intersection(de_b.index)
    if len(shared) < 3:
        return np.nan
    a = de_a.loc[shared, "log2fc"]
    b = de_b.loc[shared, "log2fc"]
    if method == "spearman":
        r, _ = stats.spearmanr(a, b)
    else:
        r, _ = stats.pearsonr(a, b)
    return float(r)


def signature_overlap(sig_a: DiseaseSignature, sig_b: DiseaseSignature) -> Dict[str, int]:
    """Directional overlap counts between two signatures."""
    up_a, up_b = set(sig_a.up_genes), set(sig_b.up_genes)
    dn_a, dn_b = set(sig_a.down_genes), set(sig_b.down_genes)
    return {
        "up_up": len(up_a & up_b),
        "down_down": len(dn_a & dn_b),
        "concordant": len(up_a & up_b) + len(dn_a & dn_b),
        "discordant": len(up_a & dn_b) + len(dn_a & up_b),
    }


def replication_report(
    de_a: pd.DataFrame,
    de_b: pd.DataFrame,
    sig_a: DiseaseSignature,
    sig_b: DiseaseSignature,
    method: str = "spearman",
) -> Dict[str, float]:
    """Summarize replication between two datasets. Reports non-replication too."""
    overlap = signature_overlap(sig_a, sig_b)
    return {
        "rank_correlation": rank_correlation(de_a, de_b, method),
        "direction_agreement_sigA_in_B": direction_agreement(de_a, de_b, sig_a.genes),
        "concordant_overlap": overlap["concordant"],
        "discordant_overlap": overlap["discordant"],
        "up_up": overlap["up_up"],
        "down_down": overlap["down_down"],
    }


def consensus_signature(
    de_list: List[pd.DataFrame],
    padj_threshold: float = 0.05,
    log2fc_threshold: float = 1.0,
    min_datasets: int = 2,
) -> DiseaseSignature:
    """Build a consensus signature from genes replicated across datasets.

    A gene enters the consensus only if it passes thresholds with a CONSISTENT
    direction in at least `min_datasets` datasets. Its consensus score is the
    mean log2fc across the datasets where it is significant.
    """
    up_counts: Dict[str, int] = {}
    down_counts: Dict[str, int] = {}
    score_accum: Dict[str, List[float]] = {}

    for de in de_list:
        sig = de[(de["padj"] < padj_threshold) & (de["log2fc"].abs() >= log2fc_threshold)]
        for gene, row in sig.iterrows():
            score_accum.setdefault(gene, []).append(row["log2fc"])
            if row["log2fc"] > 0:
                up_counts[gene] = up_counts.get(gene, 0) + 1
            else:
                down_counts[gene] = down_counts.get(gene, 0) + 1

    up_genes, down_genes, scores = [], [], {}
    for gene in set(up_counts) | set(down_counts):
        up_n = up_counts.get(gene, 0)
        down_n = down_counts.get(gene, 0)
        if up_n >= min_datasets and up_n > down_n:
            up_genes.append(gene)
            scores[gene] = float(np.mean(score_accum[gene]))
        elif down_n >= min_datasets and down_n > up_n:
            down_genes.append(gene)
            scores[gene] = float(np.mean(score_accum[gene]))
        # genes with conflicting directions are intentionally dropped
    return DiseaseSignature(up_genes=up_genes, down_genes=down_genes, scores=scores)


def gene_set_score(
    expression: pd.DataFrame, genes: List[str]
) -> pd.Series:
    """Mean z-scored expression of a gene set per sample (simple ssGSEA-like).

    expression: genes x samples. Returns a per-sample score Series.
    """
    present = [g for g in genes if g in expression.index]
    if not present:
        return pd.Series(0.0, index=expression.columns)
    sub = expression.loc[present]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1, ddof=0).replace(0, np.nan), axis=0)
    return z.fillna(0.0).mean(axis=0)
