#!/usr/bin/env python
"""Central discovery test: is the C9-selective molecular state the same axis as
canonical TDP-43 loss-of-function, or dissociable from it?

Compares two per-sample programs in GSE67196 (C9-ALS / sporadic ALS / control,
cerebellum + frontal cortex):
  - PROTEOSTASIS module (chaperone + UPR + ISR)
  - TDP-43 loss-of-function (TDP-LOF) score, defined CAUSALLY from i3-neuron
    TDP-43 knockdown (GSE296714).

Key tests:
  (A) genotype specificity: is each program C9-specific (C9 > sporadic ALS)?
  (B) independence: are the two programs correlated, or distinct axes?

HYPOTHESIS GENERATION ONLY. Association, not causality. No clinical claims.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
PROC = ROOT/"data"/"processed"; META = ROOT/"data"/"metadata"
TBL = ROOT/"reports"/"tables"; FIG = ROOT/"reports"/"figures"; FINAL = ROOT/"reports"/"final"

PROT = ["HSPB1", "DNAJB1", "SERPINH1", "CRYAB", "BAG3", "DDIT3",
        "PPP1R15A", "DEDD2", "TGIF1", "HSPA1A", "HSPA1B", "HSPH1"]


def zmean(expr, genes):
    g = [x for x in genes if x in expr.index]
    s = expr.loc[g]
    z = s.sub(s.mean(1), axis=0).div(s.std(1, ddof=0).replace(0, np.nan), axis=0)
    return z.fillna(0).mean(0)


def main():
    logcpm = pd.read_parquet(PROC/"GSE67196_logcpm.parquet")
    meta = pd.read_csv(META/"GSE67196_sample_metadata.csv").rename(columns={"index": "count_col"}).set_index("count_col")
    sig = pd.read_csv(TBL/"tdp43_lof_signature.csv")
    up = list(sig[sig.direction == "up_on_TDP_loss"].gene)
    dn = list(sig[sig.direction == "down_on_TDP_loss"].gene)

    out = {"note": "Dissociation of the C9-selective proteostasis state from the "
                   "causal TDP-43 loss-of-function program. Hypothesis only."}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    for ax, t in zip(axes, ["cerebellum", "frontal_cortex"]):
        m = meta[meta.tissue == t]; expr = logcpm[m.index]
        prot = zmean(expr, PROT); tdp = zmean(expr, up) - zmean(expr, dn); g = m.genotype

        def gt(a_lab, b_lab, score):
            a = score[(g == a_lab).values]; b = score[(g == b_lab).values]
            return round(float(stats.mannwhitneyu(a, b, alternative="greater").pvalue), 4)

        r, p = stats.spearmanr(prot.values, tdp.values)
        out[t] = {
            "proteostasis_C9_gt_sALS_p": gt("c9ALS", "sALS", prot),
            "proteostasis_C9_gt_control_p": gt("c9ALS", "control", prot),
            "TDPLOF_C9_gt_sALS_p": gt("c9ALS", "sALS", tdp),
            "TDPLOF_sALS_gt_control_p": gt("sALS", "control", tdp),
            "proteostasis_means": {k: round(float(prot[(g == k).values].mean()), 2)
                                   for k in ["control", "sALS", "c9ALS"]},
            "TDPLOF_means": {k: round(float(tdp[(g == k).values].mean()), 2)
                             for k in ["control", "sALS", "c9ALS"]},
            "proteostasis_vs_TDPLOF_rho": round(float(r), 3),
            "proteostasis_vs_TDPLOF_p": round(float(p), 4),
        }
        colors = {"control": "#888", "sALS": "#3498db", "c9ALS": "#c0392b"}
        for gg in ["control", "sALS", "c9ALS"]:
            s = (g == gg).values
            ax.scatter(tdp[s], prot[s], c=colors[gg], s=48, label=gg, alpha=0.85, edgecolor="white", linewidth=0.5)
        ax.set_xlabel("TDP-43 loss-of-function score (causal, KD-defined)")
        ax.set_ylabel("proteostasis-stress module z")
        ax.set_title(f"{t}\nprot: C9>sALS p={out[t]['proteostasis_C9_gt_sALS_p']}  |  "
                     f"TDP-LOF: C9>sALS p={out[t]['TDPLOF_C9_gt_sALS_p']}")
        ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(FIG/"c9_dissociation_proteostasis_vs_tdp43.png", dpi=150); plt.close(fig)
    (FINAL/"c9_dissociation.json").write_text(json.dumps(out, indent=2, default=str))
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    main()
