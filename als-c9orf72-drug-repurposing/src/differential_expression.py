"""Differential expression between disease and control groups.

Reports effect size (log2 fold change and Cohen's d), test statistic,
raw p-value, BH-adjusted p-value, and per-group sample counts. Decisions
should never rest on p-values alone -- effect size is always returned too.

For real RNA-seq, prefer DESeq2/edgeR/limma (see docs/methods.md and the
isolated R hook). This Python path suits normalized/continuous data and the
synthetic demo.
"""
from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

TestName = Literal["t_test", "mann_whitney"]


def _cohens_d(a: np.ndarray, b: np.ndarray) -> float:
    """Cohen's d effect size between groups a and b (pooled SD)."""
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return np.nan
    va, vb = a.var(ddof=1), b.var(ddof=1)
    pooled = np.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    if pooled == 0:
        return 0.0
    return (a.mean() - b.mean()) / pooled


def differential_expression(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
    condition_col: str = "condition",
    disease_label: str = "disease",
    control_label: str = "control",
    test: TestName = "mann_whitney",
    multiple_testing: str = "fdr_bh",
) -> pd.DataFrame:
    """Run per-gene DE (disease vs control).

    expression: genes x samples. metadata index must match expression columns.
    Returns a DataFrame indexed by gene with:
      log2fc, mean_disease, mean_control, cohens_d, stat, pvalue, padj,
      n_disease, n_control.
    Positive log2fc = higher in disease.
    """
    cond = metadata.loc[expression.columns, condition_col]
    dis_cols = cond.index[cond == disease_label]
    ctrl_cols = cond.index[cond == control_label]
    if len(dis_cols) == 0 or len(ctrl_cols) == 0:
        raise ValueError("Both disease and control samples are required for DE.")

    dis = expression[dis_cols].to_numpy()
    ctrl = expression[ctrl_cols].to_numpy()

    mean_dis = dis.mean(axis=1)
    mean_ctrl = ctrl.mean(axis=1)
    log2fc = mean_dis - mean_ctrl  # data assumed log2-scale

    stat = np.full(expression.shape[0], np.nan)
    pval = np.full(expression.shape[0], np.nan)
    d = np.full(expression.shape[0], np.nan)

    for i in range(expression.shape[0]):
        a, b = dis[i], ctrl[i]
        d[i] = _cohens_d(a, b)
        try:
            if test == "t_test":
                s, p = stats.ttest_ind(a, b, equal_var=False)
            elif test == "mann_whitney":
                s, p = stats.mannwhitneyu(a, b, alternative="two-sided")
            else:
                raise ValueError(f"Unknown test: {test}")
        except ValueError:
            s, p = np.nan, 1.0
        stat[i], pval[i] = s, p

    pval = np.nan_to_num(pval, nan=1.0)
    _, padj, _, _ = multipletests(pval, method=multiple_testing)

    return pd.DataFrame(
        {
            "log2fc": log2fc,
            "mean_disease": mean_dis,
            "mean_control": mean_ctrl,
            "cohens_d": d,
            "stat": stat,
            "pvalue": pval,
            "padj": padj,
            "n_disease": len(dis_cols),
            "n_control": len(ctrl_cols),
        },
        index=expression.index,
    ).sort_values("padj")


def significant_genes(
    de: pd.DataFrame,
    padj_threshold: float = 0.05,
    log2fc_threshold: float = 1.0,
) -> pd.DataFrame:
    """Filter DE table to significant genes by adjusted p AND effect size."""
    mask = (de["padj"] < padj_threshold) & (de["log2fc"].abs() >= log2fc_threshold)
    return de.loc[mask]
