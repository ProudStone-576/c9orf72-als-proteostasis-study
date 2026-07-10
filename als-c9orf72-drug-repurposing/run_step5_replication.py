#!/usr/bin/env python
"""Step 5: independent, cell-type-resolved replication of the LOCKED modules.

Cohort: GSE219278 - FACS-sorted cortical NEURONS / OLIGODENDROCYTE-LINEAGE /
OTHER-GLIA, C9-ALS vs Control, motor + frontal cortex (donor-level = pseudobulk
by donor x cell type). The gene modules are LOCKED at v0.1.0 (DATA_PROVENANCE.md)
and are NOT edited after seeing results.

Tests, per cell type (regions pooled, region as covariate where used):
  - proteostasis module: elevated in C9-ALS vs Control? neuron-specific?
  - TDP-43 LOF program: elevated? (expected: not the C9-selective axis)
  - dissociation: proteostasis vs TDP-LOF correlation within neurons.

HYPOTHESIS GENERATION ONLY. Association, not causality. No clinical claims.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np, pandas as pd, requests
from scipy import stats

ROOT = Path(__file__).resolve().parent
RAW = ROOT/"data"/"raw"; TBL = ROOT/"reports"/"tables"; FINAL = ROOT/"reports"/"final"; FIG = ROOT/"reports"/"figures"
for d in (RAW, TBL, FINAL, FIG):
    d.mkdir(parents=True, exist_ok=True)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE219nnn/GSE219278/suppl/"
       "GSE219278_allSamples_rsem_genes_results_counts_annotated.tsv.gz")

# LOCKED modules (v0.1.0). Do not edit.
PROT = ["HSPB1", "DNAJB1", "SERPINH1", "CRYAB", "BAG3", "DDIT3",
        "PPP1R15A", "DEDD2", "TGIF1", "HSPA1A", "HSPA1B", "HSPH1"]


def zmean(expr, genes):
    g = [x for x in genes if x in expr.index]
    s = expr.loc[g]
    z = s.sub(s.mean(1), axis=0).div(s.std(1, ddof=0).replace(0, np.nan), axis=0)
    return z.fillna(0).mean(0), len(g)


def main():
    path = RAW/"GSE219278_counts.tsv.gz"
    if not path.exists():
        path.write_bytes(requests.get(URL, timeout=300).content)
    df = pd.read_csv(path, sep="\t").drop(columns=["gene_ID", "gene_type"]).set_index("gene_name")
    df = df[~df.index.duplicated(keep="first")]
    cols = pd.DataFrame([c.split("_") for c in df.columns],
                        columns=["disease", "donor", "region", "celltype"], index=df.columns)
    counts = df.apply(pd.to_numeric, errors="coerce").fillna(0)
    lib = counts.sum(0); cpm = counts.divide(lib, axis=1) * 1e6; logcpm = np.log2(cpm + 1)

    tdp = pd.read_csv(TBL/"tdp43_lof_signature.csv")
    up = list(tdp[tdp.direction == "up_on_TDP_loss"].gene)
    dn = list(tdp[tdp.direction == "down_on_TDP_loss"].gene)

    out = {"cohort": "GSE219278 sorted (pseudobulk by donor x cell type)",
           "locked_modules": "proteostasis + TDP-LOF (v0.1.0, not edited)",
           "caveat": "n=6/6 per cell type/region. Association, not causality."}
    fig, ax = plt.subplots(figsize=(9, 4.6))
    labels, prot_deltas, tdp_deltas = [], [], []

    for ct in ["Neurons", "OligoLineage", "OtherGlia"]:
        sel = cols[(cols.celltype == ct) & (cols.disease.isin(["C9ALS", "Control"]))].index
        sub = logcpm[sel]
        keep = (cpm[sel] > 1).mean(1) >= 0.3
        sub = sub.loc[keep]
        prot, npg = zmean(sub, PROT)
        tdpscore = (zmean(sub, up)[0] - zmean(sub, dn)[0])
        dis = cols.loc[sel, "disease"]
        a = (dis == "C9ALS").values; b = (dis == "Control").values
        def mw(score):
            return round(float(stats.mannwhitneyu(score[a], score[b], alternative="greater").pvalue), 4)
        r_diss, p_diss = stats.spearmanr(prot.values, tdpscore.values)
        out[ct] = {
            "n_c9als": int(a.sum()), "n_control": int(b.sum()), "module_genes_present": npg,
            "proteostasis": {"mean_c9als": round(float(prot[a].mean()), 3),
                             "mean_control": round(float(prot[b].mean()), 3),
                             "delta": round(float(prot[a].mean() - prot[b].mean()), 3),
                             "p_c9_gt_control": mw(prot)},
            "TDP_LOF": {"mean_c9als": round(float(tdpscore[a].mean()), 3),
                        "mean_control": round(float(tdpscore[b].mean()), 3),
                        "delta": round(float(tdpscore[a].mean() - tdpscore[b].mean()), 3),
                        "p_c9_gt_control": mw(tdpscore)},
            "proteostasis_vs_TDPLOF_rho": round(float(r_diss), 3),
        }
        labels.append(ct); prot_deltas.append(out[ct]["proteostasis"]["delta"])
        tdp_deltas.append(out[ct]["TDP_LOF"]["delta"])

    y = np.arange(len(labels)); h = 0.38
    ax.barh(y - h/2, prot_deltas, h, label="proteostasis module", color="#B23A48")
    ax.barh(y + h/2, tdp_deltas, h, label="TDP-43 LOF program", color="#6b7280")
    ax.set_yticks(y); ax.set_yticklabels(labels); ax.axvline(0, c="k", lw=0.6)
    ax.set_xlabel("C9-ALS minus Control (module z, sorted pseudobulk)")
    ax.set_title("Step-5 replication (GSE219278): locked modules by sorted cell type")
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout(); fig.savefig(FIG/"step5_replication_locked_modules.png", dpi=150); plt.close(fig)

    (FINAL/"step5_replication.json").write_text(json.dumps(out, indent=2, default=str))
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    main()
