#!/usr/bin/env python
"""External validation of the C9-specific PROTEOSTASIS module in independent
C9orf72 cohorts.

Validation sets (independent of the GSE67196 discovery cohort):
  A) GSE275765 - iPSC i3Neurons, 39 C9-ALS vs 39 Healthy across 3+3 donor lines.
     Tests: is the proteostasis module elevated in C9 neurons vs healthy?
  B) GSE302295 - ISOGENIC microglia: C9orf72-HRE patient line vs its isogenic
     corrected control (same genetic background). Tests CAUSALITY: does the
     repeat itself, on an identical background, drive the module?

Each analysis includes a SANITY CHECK: C9orf72 expression must be lower in the
C9/HRE group (independent confirmation the group labels are correct) before the
module result is trusted.

HYPOTHESIS GENERATION ONLY. No clinical claims.
"""
from __future__ import annotations
import gzip, io, json, time, re
from pathlib import Path
import numpy as np, pandas as pd, requests
from scipy import stats

ROOT = Path(__file__).resolve().parent
RAW = ROOT/"data"/"raw"; TBL = ROOT/"reports"/"tables"; FIG = ROOT/"reports"/"figures"; FINAL = ROOT/"reports"/"final"
for d in (RAW, TBL, FIG, FINAL):
    d.mkdir(parents=True, exist_ok=True)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# The validated C9-specific proteostasis module (from KEY_FINDING.md).
MODULE = ["HSPB1", "DNAJB1", "SERPINH1", "CRYAB", "BAG3", "DDIT3",
          "PPP1R15A", "DEDD2", "TGIF1", "HSPA1A", "HSPA1B", "HSPH1"]


def map_ensembl(ensembl_ids):
    ids = [e.split(".")[0] for e in ensembl_ids]
    out = {}
    for i in range(0, len(ids), 900):
        chunk = ids[i:i + 900]
        for attempt in range(3):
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
                time.sleep(2 * (attempt + 1))
    return out


def to_symbols(counts):
    counts = counts.copy()
    counts.index = [e.split(".")[0] for e in counts.index]
    counts = counts.groupby(counts.index).sum()
    m = map_ensembl(list(counts.index))
    counts = counts.loc[counts.index.isin(m)]
    counts.index = [m[e] for e in counts.index]
    return counts.groupby(counts.index).sum()


def logcpm_norm(counts):
    lib = counts.sum(axis=0)
    cpm = counts.divide(lib, axis=1) * 1e6
    lc = np.log2(cpm + 1.0)
    return lc.loc[(cpm > 1).mean(axis=1) >= 0.30]


def module_z(logexpr):
    present = [g for g in MODULE if g in logexpr.index]
    sub = logexpr.loc[present]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1, ddof=0).replace(0, np.nan), axis=0)
    return z.fillna(0).mean(axis=0), present


def test_groups(score, labels, disease_label, control_label):
    dis = score[labels == disease_label].values
    ctl = score[labels == control_label].values
    p = stats.mannwhitneyu(dis, ctl, alternative="greater").pvalue
    return {"mean_disease": round(float(dis.mean()), 3),
            "mean_control": round(float(ctl.mean()), 3),
            "n_disease": int(len(dis)), "n_control": int(len(ctl)),
            "p_greater": round(float(p), 5)}


# --------------------------------------------------------------------------- #
def validate_275765():
    path = RAW/"GSE275765_KCL.txt.gz"
    if not path.exists():
        path.write_bytes(requests.get(
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE275nnn/GSE275765/suppl/"
            "GSE275765_LTG_KCL_featurecounts.txt.gz", timeout=180).content)
    df = pd.read_csv(path, sep="\t")
    df = df.drop(columns=[c for c in ["Length"] if c in df.columns]).set_index("GeneID")
    # column genotype from prefix: C9_* vs WT_*
    labels = pd.Series({c: ("C9" if c.upper().startswith("C9") else
                            ("Healthy" if c.upper().startswith(("WT", "HC", "HEALTHY")) else "other"))
                        for c in df.columns})
    df = df[labels[labels.isin(["C9", "Healthy"])].index]
    labels = labels[df.columns]
    counts = to_symbols(df)
    logexpr = logcpm_norm(counts)

    # SANITY: C9orf72 lower in C9?
    sanity = None
    if "C9orf72" in logexpr.index:
        c9v = logexpr.loc["C9orf72"]
        sanity = {"c9_mean": round(float(c9v[labels == "C9"].mean()), 3),
                  "healthy_mean": round(float(c9v[labels == "Healthy"].mean()), 3),
                  "lower_in_c9": bool(c9v[labels == "C9"].mean() < c9v[labels == "Healthy"].mean())}

    score, present = module_z(logexpr)
    res = test_groups(score, labels, "C9", "Healthy")
    res["module_genes_present"] = present
    res["sanity_C9orf72"] = sanity
    return score, labels, res


def validate_302295():
    path = RAW/"GSE302295_norm.txt.gz"
    if not path.exists():
        path.write_bytes(requests.get(
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE302nnn/GSE302295/suppl/"
            "GSE302295_normalized_counts.txt.gz", timeout=180).content)
    # space-delimited
    df = pd.read_csv(path, sep=r"\s+", engine="python").set_index("gene")
    # genotype order from series matrix (assume column order matches Sample_N)
    txt = gzip.decompress(requests.get(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE302nnn/GSE302295/matrix/"
        "GSE302295_series_matrix.txt.gz", timeout=90).content).decode("utf-8", "replace")
    geno = []
    for line in txt.splitlines():
        if line.startswith("!Sample_characteristics_ch1"):
            vals = [v.strip('"') for v in line.split("\t")[1:]]
            if vals[0].lower().startswith("genotype"):
                geno = [v.split(":", 1)[1].strip() for v in vals]
    if len(geno) != df.shape[1]:
        return None, None, {"error": f"metadata/columns mismatch {len(geno)} vs {df.shape[1]}"}
    labels = pd.Series(geno, index=df.columns)
    # HRE patient line vs its isogenic control
    def norm(g):
        gl = g.lower()
        if "hre" in gl and "patient" in gl:
            return "HRE"
        if "isogenic control" in gl:
            return "isogenic_control"
        return "other"
    labels = labels.map(norm)
    keep = labels[labels.isin(["HRE", "isogenic_control"])].index
    df = df[keep]; labels = labels[keep]

    # already normalized -> log2 transform for scoring
    logexpr = np.log2(df.clip(lower=0) + 1.0)
    # map ensembl -> symbol
    logexpr = logexpr.copy()
    logexpr.index = [e.split(".")[0] for e in logexpr.index]
    m = map_ensembl(list(logexpr.index))
    logexpr = logexpr.loc[logexpr.index.isin(m)]
    logexpr.index = [m[e] for e in logexpr.index]
    logexpr = logexpr.groupby(logexpr.index).mean()

    sanity = None
    if "C9orf72" in logexpr.index:
        c9v = logexpr.loc["C9orf72"]
        sanity = {"hre_mean": round(float(c9v[labels == "HRE"].mean()), 3),
                  "isoctrl_mean": round(float(c9v[labels == "isogenic_control"].mean()), 3)}
    score, present = module_z(logexpr)
    res = test_groups(score, labels, "HRE", "isogenic_control")
    res["module_genes_present"] = present
    res["sanity_C9orf72"] = sanity
    return score, labels, res


def main():
    out = {"note": "External validation of the C9-specific proteostasis module. "
                   "Hypothesis generation only; no clinical claims."}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    s1, l1, r1 = validate_275765()
    out["GSE275765_iPSC_neurons_C9_vs_Healthy"] = r1
    print("=== GSE275765 (i3Neurons, C9 vs Healthy) ===")
    print(json.dumps(r1, indent=1))
    if s1 is not None:
        data = [s1[l1 == "Healthy"].values, s1[l1 == "C9"].values]
        axes[0].boxplot(data, labels=["Healthy", "C9-ALS"])
        for i, d in enumerate(data):
            axes[0].scatter(np.random.normal(i + 1, 0.05, len(d)), d, s=14, alpha=0.6)
        axes[0].set_title("GSE275765 iPSC neurons"); axes[0].set_ylabel("proteostasis module z")

    try:
        s2, l2, r2 = validate_302295()
        out["GSE302295_isogenic_microglia_HRE_vs_corrected"] = r2
        print("=== GSE302295 (isogenic microglia, HRE vs corrected) ===")
        print(json.dumps(r2, indent=1))
        if s2 is not None:
            data = [s2[l2 == "isogenic_control"].values, s2[l2 == "HRE"].values]
            axes[1].boxplot(data, labels=["isogenic ctrl", "C9-HRE"])
            for i, d in enumerate(data):
                axes[1].scatter(np.random.normal(i + 1, 0.05, len(d)), d, s=14, alpha=0.6)
            axes[1].set_title("GSE302295 isogenic microglia"); axes[1].set_ylabel("proteostasis module z")
    except Exception as e:
        out["GSE302295_isogenic_microglia_HRE_vs_corrected"] = {"error": str(e)[:200]}
        print("GSE302295 error:", str(e)[:200])

    fig.tight_layout(); fig.savefig(FIG/"module_external_validation.png", dpi=150); plt.close(fig)
    (FINAL/"module_validation_external.json").write_text(json.dumps(out, indent=2, default=str))
    print("\nsaved reports/final/module_validation_external.json + figure")
    return out


if __name__ == "__main__":
    main()
