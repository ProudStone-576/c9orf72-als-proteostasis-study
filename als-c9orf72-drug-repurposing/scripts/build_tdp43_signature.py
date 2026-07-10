#!/usr/bin/env python
"""Step 1: derive a CAUSAL TDP-43 loss-of-function (TDP-LOF) signature.

Source: GSE296714 - TDP-43 knockdown vs control in human i3-cortical neurons
(6 vs 6). This is a causal reference for TDP-43 loss (not a disease correlation).

Output: reports/tables/tdp43_lof_signature.csv  (gene, direction, log2fc, padj)
Sanity checks printed: TARDBP down in KD; known TDP-43-repressed targets behave.
"""
from __future__ import annotations
import sys, time
from pathlib import Path
import numpy as np, pandas as pd, requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src import differential_expression as de_mod

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT/"data"/"raw"; TBL = ROOT/"reports"/"tables"; TBL.mkdir(parents=True, exist_ok=True)
TOP_N = 200


def map_ensembl(ids):
    ids = [e.split(".")[0] for e in ids]
    out = {}
    for i in range(0, len(ids), 800):
        chunk = ids[i:i+800]
        for _ in range(3):
            try:
                r = requests.post("https://mygene.info/v3/query",
                                  data={"q": ",".join(chunk), "scopes": "ensembl.gene",
                                        "fields": "symbol", "species": "human"}, timeout=90)
                r.raise_for_status()
                for h in r.json():
                    if h.get("symbol") and h.get("query") not in out:
                        out[h["query"]] = h["symbol"]
                break
            except Exception:
                time.sleep(2)
    return out


KD_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE296nnn/GSE296714/suppl/"
          "GSE296714_gene_counts.humphrey_i3_cortical.csv.gz")


def main():
    kd_path = RAW/"GSE296714_kd_counts.csv.gz"
    if not kd_path.exists():
        RAW.mkdir(parents=True, exist_ok=True)
        print(f"[get ] {KD_URL}")
        kd_path.write_bytes(requests.get(KD_URL, timeout=180).content)
    kd = pd.read_csv(kd_path, index_col=0)
    meta = pd.DataFrame({"condition": ["control"]*6 + ["disease"]*6}, index=kd.columns)

    # normalize
    lib = kd.sum(0); cpm = kd.divide(lib, axis=1)*1e6
    logcpm = np.log2(cpm+1.0); logcpm = logcpm.loc[(cpm>1).mean(1) >= 0.3]

    de = de_mod.differential_expression(logcpm, meta, test="t_test", multiple_testing="fdr_bh")

    # strip Ensembl version, then map ensembl -> symbol
    de.index = [e.split(".")[0] for e in de.index]
    de = de[~de.index.duplicated(keep="first")]
    m = map_ensembl(list(de.index))
    de = de.loc[de.index.isin(m)]
    de.index = [m[e] for e in de.index]
    de = de[~de.index.duplicated(keep="first")]

    # signature: significant by padj, else top-N by signed evidence
    sig = de[(de.padj < 0.05) & (de.log2fc.abs() >= 0.585)]
    print(f"TDP-KD DE: {int((de.padj<0.05).sum())} genes padj<0.05; "
          f"{len(sig)} with |log2fc|>=0.585")
    d = de.copy()
    d["_r"] = np.sign(d.log2fc) * -np.log10(d.pvalue.clip(lower=1e-300))
    up = d.sort_values("_r", ascending=False).head(TOP_N)
    down = d.sort_values("_r", ascending=True).head(TOP_N)
    down = down.loc[~down.index.isin(up.index)]

    out = pd.concat([
        pd.DataFrame({"gene": up.index, "direction": "up_on_TDP_loss",
                      "log2fc": up.log2fc.values, "padj": up.padj.values}),
        pd.DataFrame({"gene": down.index, "direction": "down_on_TDP_loss",
                      "log2fc": down.log2fc.values, "padj": down.padj.values}),
    ])
    out.to_csv(TBL/"tdp43_lof_signature.csv", index=False)

    # ---- sanity checks ----
    def show(g):
        if g in de.index:
            r = de.loc[g]
            return f"{g}: log2fc={r.log2fc:+.2f} padj={r.padj:.1e}"
        return f"{g}: (not measured)"
    print("SANITY (expected on TDP-43 loss):")
    print("  TARDBP should be DOWN (knockdown):", show("TARDBP"))
    for g in ["STMN2", "UNC13A", "ELAVL3", "RANBP1", "AGRN", "POLDIP3"]:
        print("  ", show(g), "(TDP-43-repressed target -> expected DOWN as total mRNA falls)")
    print(f"Signature: {len(up)} up_on_TDP_loss, {len(down)} down_on_TDP_loss")
    print("STMN2 in down set:", "STMN2" in set(down.index),
          "| UNC13A in down set:", "UNC13A" in set(down.index))
    return out


if __name__ == "__main__":
    main()
