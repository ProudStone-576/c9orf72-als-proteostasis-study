"""Plotting helpers. Every figure is saved to reports/figures/ by the caller.

Uses a non-interactive backend so notebooks and the run_all script both work.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import matplotlib
matplotlib.use("Agg")  # headless-safe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _save(fig, out_path: Optional[str | Path]) -> None:
    if out_path is not None:
        out_path = Path(out_path)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def volcano_plot(
    de: pd.DataFrame,
    padj_threshold: float = 0.05,
    log2fc_threshold: float = 1.0,
    out_path: Optional[str | Path] = None,
    title: str = "Differential expression (volcano)",
):
    """Volcano plot: log2fc vs -log10(padj)."""
    fig, ax = plt.subplots(figsize=(6, 5))
    neglogp = -np.log10(de["padj"].clip(lower=1e-300))
    sig = (de["padj"] < padj_threshold) & (de["log2fc"].abs() >= log2fc_threshold)
    ax.scatter(de.loc[~sig, "log2fc"], neglogp[~sig], s=8, c="#b0b0b0", label="ns")
    ax.scatter(de.loc[sig, "log2fc"], neglogp[sig], s=10, c="#c0392b", label="significant")
    ax.axhline(-np.log10(padj_threshold), ls="--", c="k", lw=0.7)
    ax.axvline(log2fc_threshold, ls="--", c="k", lw=0.7)
    ax.axvline(-log2fc_threshold, ls="--", c="k", lw=0.7)
    ax.set_xlabel("log2 fold change (disease - control)")
    ax.set_ylabel("-log10(adjusted p)")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8)
    _save(fig, out_path)
    return fig


def ma_plot(de: pd.DataFrame, out_path: Optional[str | Path] = None, title: str = "MA plot"):
    """MA plot: mean expression vs log2fc."""
    fig, ax = plt.subplots(figsize=(6, 5))
    mean_expr = (de["mean_disease"] + de["mean_control"]) / 2
    ax.scatter(mean_expr, de["log2fc"], s=8, c="#3498db", alpha=0.6)
    ax.axhline(0, ls="--", c="k", lw=0.7)
    ax.set_xlabel("mean expression")
    ax.set_ylabel("log2 fold change")
    ax.set_title(title)
    _save(fig, out_path)
    return fig


def pca_plot(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
    color_col: str = "condition",
    out_path: Optional[str | Path] = None,
    title: str = "PCA of samples",
):
    """PCA scatter of samples colored by a metadata column."""
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler

    X = StandardScaler().fit_transform(expression.T.to_numpy())
    pcs = PCA(n_components=2, random_state=0).fit_transform(X)
    fig, ax = plt.subplots(figsize=(6, 5))
    labels = metadata.loc[expression.columns, color_col].astype(str)
    for lab in labels.unique():
        m = (labels == lab).to_numpy()
        ax.scatter(pcs[m, 0], pcs[m, 1], s=30, label=lab, alpha=0.8)
    ax.set_xlabel("PC1")
    ax.set_ylabel("PC2")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8)
    _save(fig, out_path)
    return fig


def signature_heatmap(
    expression: pd.DataFrame,
    genes: list[str],
    metadata: pd.DataFrame,
    condition_col: str = "condition",
    out_path: Optional[str | Path] = None,
    title: str = "Signature heatmap",
):
    """Heatmap of z-scored signature genes, samples ordered by condition."""
    present = [g for g in genes if g in expression.index]
    if not present:
        return None
    sub = expression.loc[present]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1, ddof=0).replace(0, np.nan), axis=0)
    order = metadata.loc[expression.columns, condition_col].sort_values().index
    z = z[order]
    fig, ax = plt.subplots(figsize=(8, 6))
    im = ax.imshow(z.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
    ax.set_xlabel("samples (ordered by condition)")
    ax.set_ylabel("signature genes")
    ax.set_title(title)
    fig.colorbar(im, ax=ax, label="z-score")
    _save(fig, out_path)
    return fig


def compound_ranking_barplot(
    ranking: pd.DataFrame,
    score_col: str = "final_score",
    top_n: int = 15,
    out_path: Optional[str | Path] = None,
    title: str = "Top candidate compounds (synthetic)",
):
    """Horizontal bar plot of top-ranked compounds."""
    top = ranking.head(top_n).iloc[::-1]
    fig, ax = plt.subplots(figsize=(7, max(3, 0.35 * len(top))))
    ax.barh(top.index.astype(str), top[score_col], color="#27ae60")
    ax.set_xlabel(score_col)
    ax.set_title(title)
    _save(fig, out_path)
    return fig
