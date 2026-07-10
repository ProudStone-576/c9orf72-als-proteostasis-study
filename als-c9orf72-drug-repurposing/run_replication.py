#!/usr/bin/env python
"""Independent replication: GSE233261 (iPSC-derived neurons, C9orf72 vs control).

Tests whether the discovery findings (GSE67196 postmortem brain) reproduce in an
independent lab, model system (iPSC neurons), and platform:
  1. Is C9orf72 itself down-regulated? (haploinsufficiency positive control)
  2. Does the disease log2FC profile rank-correlate with the discovery profile?
  3. Do the same LINCS reversal drug CLASSES (mTOR/autophagy, HSP90, BET) recur?

Small n (4 C9 vs 3 control) -> underpowered; this is a DIRECTIONAL qualitative
replication, not a powered confirmation. HYPOTHESIS GENERATION ONLY.
"""
from __future__ import annotations
import gzip, io, json, time
from pathlib import Path
import numpy as np, pandas as pd, requests

from src import differential_expression as de_mod
from src import signatures as sig_mod

ROOT = Path(__file__).resolve().parent
RAW = ROOT/"data"/"raw"; PROC = ROOT/"data"/"processed"; META = ROOT/"data"/"metadata"
TBL = ROOT/"reports"/"tables"; FINAL = ROOT/"reports"/"final"
for d in (RAW, PROC, META, TBL, FINAL):
    d.mkdir(parents=True, exist_ok=True)

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233261/"
ENRICHR = "https://maayanlab.cloud/Enrichr"
# Drug classes from the discovery hypothesis, to test for recurrence.
CLASS_DRUGS = {
    "mTOR_autophagy": {"nvp-bez235", "ink-128", "osi-027", "torin-1", "torin-2",
                       "wye-125132", "wye-354", "ql-xii-47", "ku-0063794", "pp242",
                       "sirolimus", "rapamycin", "everolimus", "temsirolimus",
                       "gdc-0980", "az-8055", "az8055"},
    "HSP90_proteostasis": {"radicicol", "geldanamycin", "tanespimycin", "17-aag",
                           "alvespimycin", "nvp-auy922", "snx-2112"},
    "BET_bromodomain": {"(+)-jq1", "jq1", "i-bet", "i-bet151", "pfi-1", "bi-2536",
                        "gsk525762"},
}


def load_counts_and_meta():
    dest = RAW/"GSE233261_counts.tsv.gz"
    if not dest.exists():
        dest.write_bytes(requests.get(BASE + "suppl/GSE233261_counts_table.tsv.gz", timeout=120).content)
    counts = pd.read_csv(dest, sep="\t").set_index("id")
    # metadata
    txt = gzip.decompress(requests.get(BASE + "matrix/GSE233261_series_matrix.txt.gz",
                                       timeout=90).content).decode("utf-8", "replace")
    rows = {}
    for line in txt.splitlines():
        if line.startswith("!Sample_title"):
            rows["title"] = [v.strip('"') for v in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            vals = [v.strip('"') for v in line.split("\t")[1:]]
            f = vals[0].split(":")[0].strip()
            rows[f] = [v.split(":", 1)[1].strip() if ":" in v else "" for v in vals]
    meta = pd.DataFrame(rows)
    meta["condition"] = meta["genotype"].map(
        lambda g: "disease" if "c9orf72" in g.lower() else "control")
    meta = meta.set_index("title")
    counts = counts[[c for c in meta.index if c in counts.columns]]
    return counts, meta.loc[counts.columns]


def map_ensembl_to_symbol(ensembl_ids):
    """Batch Ensembl gene id -> HGNC symbol via mygene.info (no package needed)."""
    ids = [e.split(".")[0] for e in ensembl_ids]
    mapping = {}
    for i in range(0, len(ids), 900):
        chunk = ids[i:i + 900]
        for attempt in range(3):
            try:
                r = requests.post("https://mygene.info/v3/query",
                                  data={"q": ",".join(chunk), "scopes": "ensembl.gene",
                                        "fields": "symbol", "species": "human"},
                                  timeout=90)
                r.raise_for_status()
                for hit in r.json():
                    q, sym = hit.get("query"), hit.get("symbol")
                    if sym and q not in mapping:
                        mapping[q] = sym
                break
            except Exception:
                time.sleep(2 * (attempt + 1))
    return mapping


def enrichr(genes, library):
    genes = [g for g in genes if isinstance(g, str) and g]
    add = requests.post(f"{ENRICHR}/addList",
                        files={"list": (None, "\n".join(genes)), "description": (None, "rep")},
                        timeout=60)
    add.raise_for_status()
    time.sleep(0.5)
    res = requests.get(f"{ENRICHR}/enrich",
                       params={"userListId": add.json()["userListId"], "backgroundType": library},
                       timeout=90)
    res.raise_for_status()
    return res.json().get(library, [])


def drug_name(term):
    import re
    m = re.search(r"\d+H-(.+?)-[0-9.]+$", term)
    return (m.group(1) if m else term.split()[-1]).strip().lower()


def main():
    counts, meta = load_counts_and_meta()
    print(f"[rep] {counts.shape[1]} samples: "
          f"{(meta.condition=='disease').sum()} C9 vs {(meta.condition=='control').sum()} control")

    # Ensembl -> symbol
    sym = map_ensembl_to_symbol(list(counts.index))
    counts.index = [e.split(".")[0] for e in counts.index]
    counts = counts.groupby(counts.index).sum()
    counts = counts.loc[counts.index.isin(sym.keys())]
    counts.index = [sym[e] for e in counts.index]
    counts = counts.groupby(counts.index).sum()
    print(f"[rep] mapped to {counts.shape[0]} gene symbols")

    # normalize
    lib = counts.sum(axis=0)
    cpm = counts.divide(lib, axis=1) * 1e6
    logcpm = np.log2(cpm + 1.0)
    logcpm = logcpm.loc[(cpm > 1).mean(axis=1) >= 0.30]
    logcpm.to_parquet(PROC/"GSE233261_logcpm.parquet")
    meta.to_csv(META/"GSE233261_sample_metadata.csv")

    # DE
    de = de_mod.differential_expression(logcpm, meta, test="t_test", multiple_testing="fdr_bh")
    de.to_csv(TBL/"replication_de_GSE233261.csv")

    # (1) C9orf72 direction
    c9 = de.loc["C9orf72"] if "C9orf72" in de.index else None
    c9_info = None if c9 is None else {
        "log2fc": round(float(c9.log2fc), 3), "pvalue": round(float(c9.pvalue), 5),
        "cohens_d": round(float(c9.cohens_d), 2), "down_as_expected": bool(c9.log2fc < 0)}

    # (2) rank correlation vs discovery signatures
    corr = {}
    disc_ranked_dirs = {}
    for tissue in ["cerebellum", "frontal_cortex"]:
        d = pd.read_csv(TBL/f"real_de_{tissue}.csv", index_col=0)
        corr[tissue] = sig_mod.rank_correlation(de, d, "spearman")
        disc_sig = sig_mod.build_ranked_signature(d, top_n=150, rank_by="signed_logp")
        disc_ranked_dirs[tissue] = sig_mod.direction_agreement(d, de, disc_sig.genes)

    # (3) LINCS reversal recurrence
    rep_sig = sig_mod.build_ranked_signature(de, top_n=150, rank_by="signed_logp")
    rev_terms = enrichr(rep_sig.up_genes, "LINCS_L1000_Chem_Pert_down")
    drug_nsig = {}
    for r in rev_terms:
        if r[6] < 0.05:  # adj p
            d = drug_name(r[1])
            drug_nsig[d] = drug_nsig.get(d, 0) + 1
    rep_reversers = pd.Series(drug_nsig).sort_values(ascending=False)
    rep_reversers.to_csv(TBL/"replication_reversers_GSE233261.csv", header=["n_sig_reversing"])

    class_recurrence = {}
    for cls, drugs in CLASS_DRUGS.items():
        hits = {d: int(rep_reversers.get(d, 0)) for d in drugs if rep_reversers.get(d, 0) > 0}
        class_recurrence[cls] = {"n_drugs_recurring": len(hits), "hits": hits}

    summary = {
        "replication_dataset": "GSE233261 (iPSC-derived neurons, C9orf72 vs control)",
        "design": "4 C9orf72 vs 3 control (independent lab/model/platform)",
        "caveat": "Very small n -> directional qualitative replication only, "
                  "underpowered. Hypothesis generation only; no clinical claims.",
        "1_c9orf72_positive_control": c9_info,
        "2_rank_correlation_vs_discovery": {k: round(float(v), 3) for k, v in corr.items()},
        "2b_direction_agreement_on_discovery_signature": {
            k: (None if v is None or (isinstance(v, float) and np.isnan(v)) else round(float(v), 3))
            for k, v in disc_ranked_dirs.items()},
        "3_lincs_class_recurrence": class_recurrence,
        "n_replication_reversers": int((rep_reversers > 0).sum()),
        "top_replication_reversers": rep_reversers.head(15).to_dict(),
    }
    (FINAL/"replication_summary.json").write_text(json.dumps(summary, indent=2, default=str))

    print("\n=== REPLICATION FINDINGS (GSE233261) ===")
    print("C9orf72 positive control:", c9_info)
    print("Rank corr vs discovery:", summary["2_rank_correlation_vs_discovery"])
    print("Direction agreement on discovery signature:", summary["2b_direction_agreement_on_discovery_signature"])
    print("LINCS class recurrence:")
    for cls, r in class_recurrence.items():
        print(f"  {cls}: {r['n_drugs_recurring']} drugs recur -> {r['hits']}")
    return summary


if __name__ == "__main__":
    main()
