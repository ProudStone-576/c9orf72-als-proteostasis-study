#!/usr/bin/env python
"""Prioritize the real LINCS reversal candidates through the scoring framework.

Populated from REAL analysis:
  - signature_reversal_score : normalized LINCS reproducibility (n reversing
    experiments + gene overlap).
  - mechanism_relevance_score: analyst-curated drug-class -> C9orf72 mechanism
    map (clearly flagged; verify before use).

Explicitly NOT populated (require manual curation from external sources; left
missing so the framework applies a missing-data penalty instead of fabricating):
  - cns_relevance_score, prior_neurodegeneration_evidence_score,
    safety_evidence_score, evidence_quality_score, replication_score.

HYPOTHESIS GENERATION ONLY. No efficacy or clinical claims.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np, pandas as pd

from src.config import Config
from src import prioritization as prio
from src import visualization as viz
from src.utils import minmax_scale

ROOT = Path(__file__).resolve().parent
TBL = ROOT/"reports"/"tables"
FIG = ROOT/"reports"/"figures"
FINAL = ROOT/"reports"/"final"

# Analyst-curated drug-class -> (C9orf72 mechanism, relevance 0..1). TRANSPARENT
# PRIORS for hypothesis triage, NOT database facts. Verify before any use.
MECHANISM_MAP = {
    # mTOR / PI3K inhibition -> autophagy induction (core C9orf72 deficit)
    "autophagy_mtor": (0.90, ["nvp-bez235", "ink-128", "osi-027", "torin-1",
                              "wye-125132", "ql-xii-47", "ku-0063794", "pp242",
                              "torin-2", "wye-354", "sirolimus", "rapamycin",
                              "everolimus", "temsirolimus", "az-8055", "gdc-0980"]),
    # HSP90 / HDAC -> protein homeostasis / proteostasis
    "proteostasis": (0.70, ["radicicol", "geldanamycin", "tanespimycin", "17-aag",
                            "alvespimycin", "vorinostat", "trichostatin-a",
                            "panobinostat", "entinostat", "nvp-auy922", "snx-2112"]),
    # BET bromodomain / transcriptional -> neuroinflammation / transcription
    "neuroinflammation_bet": (0.55, ["(+)-jq1", "jq1", "i-bet", "i-bet151",
                                     "pfi-1", "bi-2536", "gsk525762", "gsk-429286a"]),
}


def mech_lookup(drug: str):
    d = drug.lower().strip()
    for mech, (score, drugs) in MECHANISM_MAP.items():
        if d in drugs:
            return mech, score
    return "uncurated", np.nan


def main():
    cfg = Config.load()
    rev = pd.read_csv(TBL/"real_compound_reversal_lincs.csv")
    rev = rev[rev.n_sig_reversing > 0].copy()

    # Normalize reversal to 0..1 from reproducibility + overlap (equal blend).
    rep01 = minmax_scale(rev["n_sig_reversing"].to_numpy())
    ov01 = minmax_scale(rev["total_overlap"].to_numpy())
    rev["signature_reversal_score"] = np.round(0.6 * rep01 + 0.4 * ov01, 4)

    mm = rev["drug"].map(mech_lookup)
    rev["mechanism_class"] = [m[0] for m in mm]
    rev["mechanism_relevance_score"] = [m[1] for m in mm]

    cand = rev.set_index("drug")[[
        "signature_reversal_score", "mechanism_relevance_score",
        "mechanism_class", "n_sig_reversing", "total_overlap", "best_adjp"]].copy()
    cand["n_overlap"] = cand["total_overlap"]
    cand["moa"] = cand["mechanism_class"]
    # toxicity unknown -> 0 (do not fabricate); missing evidence dims stay absent.

    ranked = prio.prioritize(
        cand, weights=cfg.scoring_weights.get("weights"), scoring_cfg=cfg.scoring_weights)
    ranked.to_csv(TBL/"real_candidate_ranking.csv")

    viz.compound_ranking_barplot(
        ranked.head(15), score_col="weighted_sum",
        out_path=FIG/"real_candidate_ranking.png",
        title="C9-ALS LINCS reversal candidates (evidence score; hypothesis only)")

    cards = []
    for drug in ranked.head(10).index:
        row = ranked.loc[drug]
        cards.append({
            "compound": drug,
            "mechanism_class": row.get("mechanism_class", "uncurated"),
            "signature_reversal_score": round(float(row["signature_reversal_score"]), 3),
            "mechanism_relevance_score": (None if pd.isna(row["mechanism_relevance_score"])
                                          else round(float(row["mechanism_relevance_score"]), 3)),
            "n_reversing_experiments": int(row["n_sig_reversing"]),
            "gene_overlap": int(row["total_overlap"]),
            "best_adj_p": round(float(row["best_adjp"]), 4),
            "weighted_evidence_score": round(float(row["weighted_sum"]), 4),
            "risk_penalty_missing_data": round(float(row["risk_penalty"]), 4),
            "pending_manual_curation": [
                "cns_relevance", "prior_neurodegeneration_evidence",
                "safety_evidence", "evidence_quality", "cross-dataset replication"],
            "disclaimer": "Computational hypothesis only. Reversal != efficacy. "
                          "Requires experimental validation and clinical evaluation.",
        })
    (FINAL/"real_candidate_evidence_cards.json").write_text(json.dumps(cards, indent=2, default=str))

    print("TOP 10 candidates (evidence score = reversal + curated mechanism; hypothesis only):")
    show = ranked.head(10)[["signature_reversal_score", "mechanism_class",
                            "n_sig_reversing", "total_overlap", "weighted_sum"]]
    print(show.to_string())
    return ranked


if __name__ == "__main__":
    main()
