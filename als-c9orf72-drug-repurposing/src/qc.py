"""Quality-control metrics and simple outlier flags.

QC is inspected BEFORE differential expression. Nothing here mutates data;
it only reports, so decisions stay explicit and documented.
"""
from __future__ import annotations

from typing import Dict

import numpy as np
import pandas as pd


def sample_qc_table(expression: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    """Per-sample QC summary: library-ish size, detected genes, mean/median."""
    detected = (expression > 0).sum(axis=0)
    qc = pd.DataFrame(
        {
            "total_signal": expression.sum(axis=0),
            "n_detected": detected,
            "mean_expr": expression.mean(axis=0),
            "median_expr": expression.median(axis=0),
        }
    )
    qc = qc.join(metadata, how="left")
    return qc


def flag_outlier_samples(expression: pd.DataFrame, z_thresh: float = 3.0) -> pd.Series:
    """Flag samples whose mean expression is a z-score outlier across samples.

    Returns a boolean Series (True = flagged). Threshold documented via z_thresh.
    """
    sample_means = expression.mean(axis=0)
    z = (sample_means - sample_means.mean()) / (sample_means.std(ddof=0) or np.nan)
    return (z.abs() > z_thresh).fillna(False)


def qc_summary(expression: pd.DataFrame, metadata: pd.DataFrame) -> Dict[str, float]:
    """Compact dataset-level QC numbers for logging/reports."""
    return {
        "n_genes": int(expression.shape[0]),
        "n_samples": int(expression.shape[1]),
        "n_control": int((metadata.get("condition") == "control").sum())
        if "condition" in metadata else np.nan,
        "n_disease": int((metadata.get("condition") == "disease").sum())
        if "condition" in metadata else np.nan,
        "frac_zero": float((expression == 0).mean().mean()),
        "n_outlier_samples": int(flag_outlier_samples(expression).sum()),
    }
