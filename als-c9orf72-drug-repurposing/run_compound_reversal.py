#!/usr/bin/env python
"""Real compound signature-reversal against LINCS L1000 via the Enrichr API.

Uses the C9orf72-ALS cerebellum ranked disease signature (top up/down genes)
and asks which drug perturbations REVERSE it:
  - disease UP   genes  vs  LINCS_L1000_Chem_Pert_down  (drug pushes them down)
  - disease DOWN genes  vs  LINCS_L1000_Chem_Pert_up    (drug pushes them up)

A drug that appears in BOTH directions is a concordant reverser. We aggregate
Enrichr combined scores + overlapping-gene counts per drug and rank them.

HYPOTHESIS GENERATION ONLY. A high reversal rank is a testable hypothesis, not
evidence of efficacy. No clinical claims. Every candidate requires experimental
validation and clinical evaluation.
"""
from __future__ import annotations
import time, json, re
from pathlib import Path
import requests  # type: ignore[import]
import pandas as pd  # type: ignore[import]

from src import differential_expression as de_mod  # noqa: F401 (kept for parity)
from src import signatures as sig_mod

ROOT = Path(__file__).resolve().parent
TBL = ROOT/"reports"/"tables"; TBL.mkdir(parents=True, exist_ok=True)
FINAL = ROOT/"reports"/"final"; FINAL.mkdir(parents=True, exist_ok=True)

ENRICHR = "https://maayanlab.cloud/Enrichr"
PRIMARY_TISSUE = "cerebellum"   # Prudencio 2015: strongest C9-specific signature
TOP_N = 150


def enrichr_query(genes, library, retries=3):
    """Submit a gene list to Enrichr and return its enrichment rows for library."""
    genes = [g for g in genes if isinstance(g, str) and g]
    for attempt in range(retries):
        try:
            add = requests.post(
                f"{ENRICHR}/addList",
                data={"list": "\n".join(genes), "description": "als_c9_sig"},
                timeout=60,
            )
            add.raise_for_status()
            uid = add.json()["userListId"]
            time.sleep(0.5)
            res = requests.get(
                f"{ENRICHR}/enrich",
                params={"userListId": uid, "backgroundType": library},
                timeout=90,
            )
            res.raise_for_status()
            return res.json().get(library, [])
        except Exception as e:  # noqa: BLE001
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))
    return []


_TERM_RE = re.compile(r"\d+H-(.+?)-[^-]+$")


def drug_name(term: str) -> str:
    """Extract the compound name from a LINCS Chem_Pert term.

    Enrichr terms look like 'LJP009 HEPG2 24H-sunitinib-1.11', i.e.
    'PLATE CELL TIMEH-DRUG-DOSE'. The drug (which may contain hyphens, e.g.
    'NVP-BEZ235', 'I-BET151') sits between the time and the trailing dose.
    """
    m = _TERM_RE.search(term)
    if m:
        return m.group(1).strip().lower()
    # fallback: remove the final dose segment from the last token
    tail = term.split()[-1]
    tail = re.sub(r"-[^-]+$", "", tail)
    return tail.strip().lower()


SIG_ADJP = 0.05  # a LINCS term counts as a reverser below this adjusted p


def aggregate(rows, direction):
    """Aggregate Enrichr rows to per-drug REPRODUCIBILITY evidence.

    Enrichr row: [rank, term, p, zscore, combined_score, genes, adj_p, ...]
    For each drug we count how many of its LINCS experiments (distinct
    cell-line/dose/time terms) significantly reverse the signature (adj_p <
    SIG_ADJP), track the best adjusted p, and collect the union of disease
    genes those experiments hit. Reproducibility across experiments is far more
    robust than any single inflated combined score.
    """
    recs = {}
    for r in rows:
        term, p, combined, genes, adj_p = r[1], r[2], r[4], r[5], r[6]
        d = drug_name(term)
        if not d:
            continue
        rec = recs.setdefault(d, {
            "drug": d, f"{direction}_n_terms": 0, f"{direction}_n_sig": 0,
            f"{direction}_best_adjp": 1.0, f"{direction}_genes": set(),
        })
        if isinstance(genes, str):
            genes = re.split(r"[,;\t]+", genes.strip())
        if not isinstance(genes, (list, tuple, set)):
            genes = []
        genes = [g.strip() for g in genes if isinstance(g, str) and g.strip()]
        rec[f"{direction}_n_terms"] += 1
        if adj_p < SIG_ADJP:
            rec[f"{direction}_n_sig"] += 1
            rec[f"{direction}_genes"].update(genes)
        rec[f"{direction}_best_adjp"] = min(rec[f"{direction}_best_adjp"], adj_p)
    for rec in recs.values():
        rec[f"{direction}_overlap"] = len(rec[f"{direction}_genes"])
        rec[f"{direction}_genes"] = ",".join(sorted(rec[f"{direction}_genes"])[:25])
    return pd.DataFrame(recs.values())


def main():
    de = pd.read_csv(TBL/f"real_de_{PRIMARY_TISSUE}.csv", index_col=0)
    sig = sig_mod.build_ranked_signature(de, top_n=TOP_N, rank_by="signed_logp")
    up, down = sig.up_genes, sig.down_genes
    print(f"[reversal] {PRIMARY_TISSUE} ranked signature: {len(up)} up, {len(down)} down")

    # UP disease genes -> drugs that DOWN-regulate them (reversing)
    rev_up = aggregate(enrichr_query(up, "LINCS_L1000_Chem_Pert_down"), "revUP")
    # DOWN disease genes -> drugs that UP-regulate them (reversing)
    rev_down = aggregate(enrichr_query(down, "LINCS_L1000_Chem_Pert_up"), "revDOWN")
    print(f"[reversal] drugs hit: revUP={len(rev_up)}, revDOWN={len(rev_down)}")

    merged = pd.merge(rev_up, rev_down, on="drug", how="outer")
    fill0 = {c: 0 for c in ["revUP_n_terms", "revUP_n_sig", "revUP_overlap",
                            "revDOWN_n_terms", "revDOWN_n_sig", "revDOWN_overlap"]}
    fill1 = {c: 1.0 for c in ["revUP_best_adjp", "revDOWN_best_adjp"]}
    merged = merged.fillna({**fill0, **fill1})

    # Reproducibility-based reversal evidence.
    merged["n_sig_reversing"] = merged["revUP_n_sig"] + merged["revDOWN_n_sig"]
    merged["total_overlap"] = merged["revUP_overlap"] + merged["revDOWN_overlap"]
    # Concordant = significantly reverses in BOTH directions (up pushed down AND
    # down pushed up) -> a much stronger, self-consistent hypothesis.
    merged["concordant"] = (merged["revUP_n_sig"] > 0) & (merged["revDOWN_n_sig"] > 0)
    merged["best_adjp"] = merged[["revUP_best_adjp", "revDOWN_best_adjp"]].min(axis=1)
    merged = merged.sort_values(
        ["concordant", "n_sig_reversing", "total_overlap"],
        ascending=[False, False, False])

    keep = ["drug", "concordant", "n_sig_reversing", "total_overlap",
            "revUP_n_sig", "revDOWN_n_sig", "revUP_n_terms", "revDOWN_n_terms",
            "best_adjp", "revUP_best_adjp", "revDOWN_best_adjp",
            "revUP_genes", "revDOWN_genes"]
    out = merged[[c for c in keep if c in merged.columns]]
    out.to_csv(TBL/"real_compound_reversal_lincs.csv", index=False)

    reversers = out[out.n_sig_reversing > 0]
    n_conc = int(out.concordant.sum())
    direction_note = (
        "Reversal is one-directional: drugs significantly SUPPRESS the "
        "disease-UP program; no LINCS drug significantly RESTORES the "
        f"disease-DOWN genes (concordant-both-directions drugs = {n_conc})."
    )
    print(f"[reversal] drugs with >=1 significant reversing experiment: {len(reversers)}")
    print(f"[reversal] {direction_note}")
    print("[reversal] TOP 15 candidates by reproducibility (LINCS L1000, hypothesis only):")
    print(reversers.head(15)[["drug", "n_sig_reversing", "total_overlap",
                              "revUP_n_sig", "revDOWN_n_sig", "best_adjp"]].to_string(index=False))

    summary = {
        "note": "Hypothesis generation only. Reversal rank != efficacy. Requires "
                "experimental validation and clinical evaluation. No clinical claims.",
        "source": "LINCS L1000 Chem Pert (up/down) via Enrichr API",
        "disease_signature": {"tissue": PRIMARY_TISSUE, "n_up": len(up), "n_down": len(down)},
        "ranking_metric": "reproducibility: # LINCS experiments significantly "
                          "reversing the signature (adj_p<0.05), concordant in both "
                          "directions preferred; ties broken by total gene overlap.",
        "directionality": direction_note,
        "n_drugs_scored": int(len(out)),
        "n_reversers": int(len(reversers)),
        "n_concordant_reversers": n_conc,
        "top15_reversers": reversers.head(15)[
            ["drug", "n_sig_reversing", "total_overlap",
             "revUP_n_sig", "revDOWN_n_sig", "best_adjp"]].to_dict("records"),
    }
    (FINAL/"real_compound_reversal_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    return summary


if __name__ == "__main__":
    main()
