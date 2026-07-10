#!/usr/bin/env python
"""Deep characterization of the C9-specific proteostasis signature (GSE67196).

Beyond "it exists", this quantifies three mechanistic/translational properties:
  1. DOSE DEPENDENCE  - does the module scale with C9orf72 expression level,
     even within C9 patients? (links phenotype to haploinsufficiency dosage)
  2. BRANCH BALANCE   - adaptive chaperone arm vs maladaptive PERK-CHOP-GADD34
     integrated-stress-response arm, per group.
  3. PATIENT HETEROGENEITY - do C9 patients split into proteostasis-high vs -low
     molecular subgroups?

HYPOTHESIS GENERATION ONLY. No clinical claims.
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
FIG = ROOT/"reports"/"figures"; FINAL = ROOT/"reports"/"final"; TBL = ROOT/"reports"/"tables"
for d in (FIG, FINAL, TBL):
    d.mkdir(parents=True, exist_ok=True)

CHAPERONE = ["HSPB1", "DNAJB1", "SERPINH1", "CRYAB", "BAG3", "HSPA1A", "HSPA1B", "HSPH1"]
ISR = ["DDIT3", "PPP1R15A", "DEDD2", "TGIF1"]
FULL = CHAPERONE + ISR


def zmod(expr, genes):
    g = [x for x in genes if x in expr.index]
    s = expr.loc[g]
    z = s.sub(s.mean(1), axis=0).div(s.std(1, ddof=0).replace(0, np.nan), axis=0)
    return z.fillna(0).mean(0)


def main():
    logcpm = pd.read_parquet(PROC/"GSE67196_logcpm.parquet")
    meta = pd.read_csv(META/"GSE67196_sample_metadata.csv").rename(columns={"index": "count_col"}).set_index("count_col")
    out = {"note": "Deep characterization of the C9-specific proteostasis module. "
                   "Hypothesis generation only; no clinical claims."}

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    tissue_for_fig = "cerebellum"

    for t in ["cerebellum", "frontal_cortex"]:
        m = meta[meta.tissue == t]
        expr = logcpm[m.index]
        full = zmod(expr, FULL); chap = zmod(expr, CHAPERONE); isr = zmod(expr, ISR)
        c9 = expr.loc["C9orf72"]
        is_c9 = (m.genotype == "c9ALS").values

        r_all, p_all = stats.spearmanr(full.values, c9.values)
        r_c9, p_c9 = stats.spearmanr(full[is_c9].values, c9[is_c9].values)
        branches = {g: {"chaperone": round(float(chap[(m.genotype == g).values].mean()), 3),
                        "isr_maladaptive": round(float(isr[(m.genotype == g).values].mean()), 3)}
                    for g in ["control", "sALS", "c9ALS"]}
        c9_vals = sorted([float(x) for x in full[is_c9].values], reverse=True)
        # simple high/low split at 0.5 SD above control mean
        thr = 0.5
        high = [v for v in c9_vals if v >= thr]; low = [v for v in c9_vals if v < thr]
        out[t] = {
            "module_vs_C9orf72_all_samples": {"rho": round(float(r_all), 3), "p": round(float(p_all), 5)},
            "module_vs_C9orf72_within_C9_only": {"rho": round(float(r_c9), 3), "p": round(float(p_c9), 4),
                                                 "n_c9": int(is_c9.sum())},
            "branch_balance_by_group": branches,
            "c9_patient_module_scores": [round(v, 2) for v in c9_vals],
            "c9_proteostasis_high_n": len(high), "c9_proteostasis_low_n": len(low),
        }

        if t == tissue_for_fig:
            # (a) dose scatter
            ax = axes[0]
            colors = {"control": "#888", "sALS": "#3498db", "c9ALS": "#c0392b"}
            for g in ["control", "sALS", "c9ALS"]:
                sel = (m.genotype == g).values
                ax.scatter(c9[sel], full[sel], s=40, c=colors[g], label=g, alpha=0.85)
            ax.set_xlabel("C9orf72 expression (log2 CPM)")
            ax.set_ylabel("proteostasis module z")
            ax.set_title(f"Dose dependence ({t})\nall: rho={r_all:.2f} p={p_all:.1e}")
            ax.legend(frameon=False, fontsize=8)
            # (b) branch bars
            ax = axes[1]
            groups = ["control", "sALS", "c9ALS"]
            x = np.arange(len(groups)); w = 0.38
            ax.bar(x - w/2, [branches[g]["chaperone"] for g in groups], w, label="chaperone (adaptive)", color="#27ae60")
            ax.bar(x + w/2, [branches[g]["isr_maladaptive"] for g in groups], w, label="ISR CHOP/GADD34 (maladaptive)", color="#e67e22")
            ax.set_xticks(x); ax.set_xticklabels(groups); ax.axhline(0, c="k", lw=0.5)
            ax.set_ylabel("branch z-score"); ax.set_title(f"Adaptive vs maladaptive arms ({t})")
            ax.legend(frameon=False, fontsize=8)
            # (c) C9 heterogeneity
            ax = axes[2]
            ax.bar(range(len(c9_vals)), c9_vals, color=["#c0392b" if v >= thr else "#f1948a" for v in c9_vals])
            ax.axhline(thr, ls="--", c="k", lw=0.7)
            ax.set_xlabel("C9-ALS patients (sorted)"); ax.set_ylabel("proteostasis module z")
            ax.set_title(f"C9 patient heterogeneity ({t})\nhigh={len(high)} low={len(low)}")

    fig.tight_layout(); fig.savefig(FIG/"c9_proteostasis_deep.png", dpi=150); plt.close(fig)
    (FINAL/"c9_proteostasis_deep.json").write_text(json.dumps(out, indent=2, default=str))
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    main()
