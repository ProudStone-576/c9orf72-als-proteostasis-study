"""Evidence-aware candidate prioritization.

The final score is a transparent weighted sum of independent 0..1 components,
minus a risk penalty. Molecular reversal is kept SEPARATE from biological
evidence -- they are distinct inputs here. All weights live in
configs/scoring_weights.yaml.

final_score =
    0.30 * signature_reversal_score
  + 0.20 * replication_score
  + 0.15 * mechanism_relevance_score
  + 0.10 * cns_relevance_score
  + 0.10 * prior_neurodegeneration_evidence_score
  + 0.10 * safety_evidence_score
  + 0.05 * evidence_quality_score
  - risk_penalty
"""
from __future__ import annotations

from typing import Dict, List, Optional

import numpy as np
import pandas as pd

# Components that make up the positive weighted sum.
SCORE_COMPONENTS = [
    "signature_reversal_score",
    "replication_score",
    "mechanism_relevance_score",
    "cns_relevance_score",
    "prior_neurodegeneration_evidence_score",
    "safety_evidence_score",
    "evidence_quality_score",
]


def default_weights() -> Dict[str, float]:
    """Fallback weights matching the documented formula (sum to 1.0)."""
    return {
        "signature_reversal_score": 0.30,
        "replication_score": 0.20,
        "mechanism_relevance_score": 0.15,
        "cns_relevance_score": 0.10,
        "prior_neurodegeneration_evidence_score": 0.10,
        "safety_evidence_score": 0.10,
        "evidence_quality_score": 0.05,
    }


def _clip01(x: float) -> float:
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return np.nan
    return float(min(1.0, max(0.0, x)))


def compute_risk_penalty(
    row: Dict[str, float],
    guardrails: Optional[Dict] = None,
    penalty_cfg: Optional[Dict] = None,
) -> float:
    """Aggregate a 0..1 risk penalty from toxicity and missing-data signals.

    - toxicity_concern (0..1): supplied per compound (higher = worse).
    - missing-data: fraction of guardrail fields that are missing (NaN/None).
    """
    penalty_cfg = penalty_cfg or {"toxicity_component": 0.6, "missing_data_component": 0.4, "weight": 1.0}
    guardrails = guardrails or {}
    tox = row.get("toxicity_concern", 0.0)
    tox = 0.0 if tox is None or (isinstance(tox, float) and np.isnan(tox)) else float(tox)

    fields = guardrails.get("missing_data_fields", [])
    if fields:
        missing = sum(
            1 for f in fields
            if row.get(f) is None or (isinstance(row.get(f), float) and np.isnan(row.get(f)))
        )
        missing_frac = missing / len(fields)
    else:
        missing_frac = 0.0

    penalty = (
        penalty_cfg.get("toxicity_component", 0.6) * _clip01(tox)
        + penalty_cfg.get("missing_data_component", 0.4) * missing_frac
    )
    return float(penalty_cfg.get("weight", 1.0) * penalty)


def prioritize(
    candidates: pd.DataFrame,
    weights: Optional[Dict[str, float]] = None,
    scoring_cfg: Optional[Dict] = None,
) -> pd.DataFrame:
    """Compute final_score for each candidate compound.

    `candidates`: DataFrame indexed by compound_id, with columns for as many of
    SCORE_COMPONENTS as are available, plus optional `toxicity_concern` and
    `n_overlap`. Missing components are treated as 0 for the weighted sum but
    also add a missing-data penalty via the risk term (so absence is penalized,
    not silently ignored).

    Returns a copy with `risk_penalty` and `final_score`, sorted descending.
    """
    weights = weights or default_weights()
    scoring_cfg = scoring_cfg or {}
    guardrails = scoring_cfg.get("guardrails", {})
    penalty_cfg = scoring_cfg.get("risk_penalty", None)

    df = candidates.copy()

    # Optional overlap-based down-weighting of the reversal component.
    min_full = guardrails.get("min_overlap_for_full_credit")
    if min_full and "n_overlap" in df.columns and "signature_reversal_score" in df.columns:
        conf = (df["n_overlap"] / float(min_full)).clip(upper=1.0).fillna(0.0)
        # shrink reversal toward neutral 0.5 when overlap is thin
        df["signature_reversal_score"] = 0.5 + (df["signature_reversal_score"] - 0.5) * conf

    weighted = np.zeros(len(df), dtype=float)
    for comp, w in weights.items():
        col = df[comp] if comp in df.columns else pd.Series(np.nan, index=df.index)
        col01 = col.map(_clip01)
        weighted = weighted + w * col01.fillna(0.0).to_numpy()

    penalties = []
    for _, r in df.iterrows():
        penalties.append(compute_risk_penalty(r.to_dict(), guardrails, penalty_cfg))
    df["risk_penalty"] = penalties
    df["weighted_sum"] = weighted
    df["final_score"] = weighted - np.array(penalties)

    return df.sort_values("final_score", ascending=False)


def evidence_card(row: pd.Series) -> Dict[str, object]:
    """Produce a structured, non-clinical evidence card for one candidate."""
    return {
        "compound_id": row.name,
        "final_score": round(float(row.get("final_score", np.nan)), 4),
        "signature_reversal_score": row.get("signature_reversal_score"),
        "replication_score": row.get("replication_score"),
        "mechanism_relevance_score": row.get("mechanism_relevance_score"),
        "cns_relevance_score": row.get("cns_relevance_score"),
        "prior_neurodegeneration_evidence_score": row.get("prior_neurodegeneration_evidence_score"),
        "safety_evidence_score": row.get("safety_evidence_score"),
        "evidence_quality_score": row.get("evidence_quality_score"),
        "risk_penalty": round(float(row.get("risk_penalty", 0.0)), 4),
        "n_overlap": row.get("n_overlap"),
        "moa": row.get("moa", ""),
        "disclaimer": (
            "Computational hypothesis only. Requires experimental validation and "
            "clinical evaluation. Not a treatment recommendation."
        ),
    }
