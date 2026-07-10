"""Pathway / gene-set enrichment.

Uses a simple, dependency-light hypergeometric over-representation test so the
demo runs without external services. For real analyses, prefer gseapy
(Enrichr / GSEA / prerank) against MSigDB/Reactome/GO -- a thin wrapper is
provided and used when gseapy is installed.
"""
from __future__ import annotations

from typing import Dict, List, Optional

import numpy as np
import pandas as pd
from scipy import stats


def hypergeometric_enrichment(
    hit_genes: List[str],
    gene_sets: Dict[str, List[str]],
    background: List[str],
    multiple_testing: str = "fdr_bh",
) -> pd.DataFrame:
    """Over-representation test of `hit_genes` against each gene set.

    Returns a table with overlap, set size, expected, fold enrichment, p, padj.
    """
    from statsmodels.stats.multitest import multipletests

    bg = set(background)
    hits = set(hit_genes) & bg
    N = len(bg)          # population size
    n = len(hits)        # draws
    rows = []
    for name, genes in gene_sets.items():
        gs = set(genes) & bg
        K = len(gs)      # successes in population
        if K == 0:
            continue
        overlap = len(hits & gs)
        # P(X >= overlap) with hypergeometric survival (inclusive).
        p = stats.hypergeom.sf(overlap - 1, N, K, n) if overlap > 0 else 1.0
        expected = n * K / N if N else np.nan
        fold = (overlap / expected) if expected else np.nan
        rows.append(
            {
                "gene_set": name,
                "overlap": overlap,
                "set_size": K,
                "expected": expected,
                "fold_enrichment": fold,
                "pvalue": p,
                "overlap_genes": ",".join(sorted(hits & gs)),
            }
        )
    if not rows:
        return pd.DataFrame(
            columns=["gene_set", "overlap", "set_size", "expected",
                     "fold_enrichment", "pvalue", "padj", "overlap_genes"]
        )
    df = pd.DataFrame(rows)
    _, padj, _, _ = multipletests(df["pvalue"], method=multiple_testing)
    df["padj"] = padj
    return df.sort_values("pvalue")


def mechanism_scores(
    expression: pd.DataFrame, mechanism_genes: Dict[str, List[str]]
) -> pd.DataFrame:
    """Per-sample gene-set score for each mechanism (samples x mechanisms)."""
    from .signatures import gene_set_score

    data = {name: gene_set_score(expression, genes)
            for name, genes in mechanism_genes.items()}
    return pd.DataFrame(data)


def gseapy_enrichr(
    hit_genes: List[str],
    gene_sets: str = "GO_Biological_Process_2021",
    organism: str = "human",
) -> Optional[pd.DataFrame]:
    """Thin wrapper around gseapy Enrichr. Returns None if gseapy is absent.

    Network access is required; keep this out of the offline synthetic demo.
    """
    try:
        import gseapy as gp
    except Exception:  # noqa: BLE001
        return None
    try:
        enr = gp.enrichr(gene_list=list(hit_genes), gene_sets=gene_sets, organism=organism)
        return enr.results
    except Exception:  # noqa: BLE001 - network/service errors are non-fatal
        return None
