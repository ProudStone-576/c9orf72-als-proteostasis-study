"""Preprocessing: gene filtering and normalization.

The synthetic demo produces log2-scale values, so normalization here is a
light standardization step. For real data, plug in platform-appropriate
normalization (e.g. CPM/TMM for RNA-seq, RMA for microarray) and document it.
"""
from __future__ import annotations

from typing import Tuple

import numpy as np
import pandas as pd


def filter_low_expression(
    expression: pd.DataFrame,
    min_value: float = 1.0,
    min_fraction_samples: float = 0.2,
) -> pd.DataFrame:
    """Drop genes expressed above `min_value` in fewer than the required fraction.

    expression: genes x samples.
    """
    if expression.empty:
        return expression
    n_samples = expression.shape[1]
    min_samples = max(1, int(np.ceil(min_fraction_samples * n_samples)))
    passes = (expression > min_value).sum(axis=1) >= min_samples
    return expression.loc[passes]


def log2_transform(expression: pd.DataFrame, pseudocount: float = 1.0) -> pd.DataFrame:
    """log2(x + pseudocount). Use on linear-scale (count/intensity) data only."""
    return np.log2(expression + pseudocount)


def quantile_normalize(expression: pd.DataFrame) -> pd.DataFrame:
    """Quantile-normalize columns (samples) to a common distribution.

    Rank-based; makes sample distributions comparable. genes x samples in/out.
    """
    ranked_mean = (
        expression.stack().groupby(expression.rank(method="first").stack().astype(int)).mean()
    )
    # Map each column's ranks to the shared quantile means.
    def _map_col(col: pd.Series) -> pd.Series:
        ranks = col.rank(method="min").astype(int)
        return ranks.map(ranked_mean)

    return expression.apply(_map_col)


def standardize_genes(expression: pd.DataFrame) -> pd.DataFrame:
    """Z-score each gene (row) across samples. Constant genes map to 0."""
    mu = expression.mean(axis=1)
    sd = expression.std(axis=1, ddof=0).replace(0, np.nan)
    z = expression.sub(mu, axis=0).div(sd, axis=0)
    return z.fillna(0.0)


def align_datasets(
    a: pd.DataFrame, b: pd.DataFrame
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Restrict two gene x sample matrices to their shared gene set (same order).

    Batch-aware processing rule: alignment only. It does NOT merge or
    batch-correct silently; combining cohorts is an explicit downstream choice.
    """
    shared = a.index.intersection(b.index)
    return a.loc[shared], b.loc[shared]
