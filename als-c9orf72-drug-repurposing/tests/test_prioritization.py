import numpy as np
import pandas as pd

from src import prioritization as prio


def _full_row(value=0.8):
    return {
        "signature_reversal_score": value,
        "replication_score": value,
        "mechanism_relevance_score": value,
        "cns_relevance_score": value,
        "prior_neurodegeneration_evidence_score": value,
        "safety_evidence_score": value,
        "evidence_quality_score": value,
        "toxicity_concern": 0.0,
        "n_overlap": 100,
    }


def test_weighted_sum_matches_formula():
    df = pd.DataFrame({"C1": _full_row(1.0)}).T
    ranked = prio.prioritize(df, weights=prio.default_weights(), scoring_cfg={})
    # all components = 1.0, weights sum to 1.0, no penalty -> final ~1.0
    assert abs(ranked.loc["C1", "weighted_sum"] - 1.0) < 1e-9
    assert abs(ranked.loc["C1", "final_score"] - 1.0) < 1e-9


def test_weights_are_configurable():
    df = pd.DataFrame({"C1": _full_row(1.0)}).T
    w = {k: 0.0 for k in prio.default_weights()}
    w["signature_reversal_score"] = 1.0
    ranked = prio.prioritize(df, weights=w, scoring_cfg={})
    assert abs(ranked.loc["C1", "weighted_sum"] - 1.0) < 1e-9


def test_toxicity_penalty_reduces_score():
    clean = pd.DataFrame({"C1": _full_row(0.8)}).T
    toxic_row = _full_row(0.8)
    toxic_row["toxicity_concern"] = 1.0
    toxic = pd.DataFrame({"C2": toxic_row}).T
    scoring = {"risk_penalty": {"toxicity_component": 0.6, "missing_data_component": 0.4, "weight": 1.0}}
    r_clean = prio.prioritize(clean, scoring_cfg=scoring)
    r_toxic = prio.prioritize(toxic, scoring_cfg=scoring)
    assert r_toxic.loc["C2", "final_score"] < r_clean.loc["C1", "final_score"]
    assert abs(r_toxic.loc["C2", "risk_penalty"] - 0.6) < 1e-9


def test_missing_data_adds_penalty():
    row = _full_row(0.8)
    del row["cns_relevance_score"]           # missing one guardrail field
    del row["safety_evidence_score"]
    df = pd.DataFrame({"C1": row}).T
    scoring = {
        "guardrails": {"missing_data_fields": [
            "cns_relevance_score", "safety_evidence_score",
            "prior_neurodegeneration_evidence_score",
        ]},
        "risk_penalty": {"toxicity_component": 0.6, "missing_data_component": 0.4, "weight": 1.0},
    }
    ranked = prio.prioritize(df, scoring_cfg=scoring)
    # 2 of 3 fields missing -> missing_frac 0.667 * 0.4 ~= 0.267
    assert ranked.loc["C1", "risk_penalty"] > 0.26
    assert ranked.loc["C1", "risk_penalty"] < 0.27


def test_ranking_is_sorted_descending():
    df = pd.DataFrame({
        "high": _full_row(0.9),
        "low": _full_row(0.2),
    }).T
    ranked = prio.prioritize(df, scoring_cfg={})
    assert list(ranked.index) == ["high", "low"]


def test_thin_overlap_shrinks_reversal_component():
    scoring = {"guardrails": {"min_overlap_for_full_credit": 100}}
    row = _full_row(1.0)
    row["n_overlap"] = 10                      # 10% confidence
    df = pd.DataFrame({"C1": row}).T
    ranked = prio.prioritize(df, scoring_cfg=scoring)
    # reversal shrunk toward 0.5: 0.5 + (1.0-0.5)*0.1 = 0.55
    assert abs(ranked.loc["C1", "signature_reversal_score"] - 0.55) < 1e-9


def test_evidence_card_has_disclaimer():
    df = pd.DataFrame({"C1": _full_row(0.8)}).T
    ranked = prio.prioritize(df, scoring_cfg={})
    card = prio.evidence_card(ranked.loc["C1"])
    assert "hypothesis" in card["disclaimer"].lower()
