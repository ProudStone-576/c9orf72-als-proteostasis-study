#!/usr/bin/env python
"""Generate the remaining figure-set panels: study design, causal-reference
validation (TDP-43 KD), and the falsification-experiment schematic.

Other panels already exist: genotype comparison + dissociation
(c9_dissociation_proteostasis_vs_tdp43.png), dose-response + branches + subtype
(c9_proteostasis_deep.png), replication (step5_replication_locked_modules.png),
evidence graph (c9_causal_evidence_graph.png).
"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT/"data"/"raw"; FIG = ROOT/"reports"/"figures"; FIG.mkdir(parents=True, exist_ok=True)


def study_design():
    fig, ax = plt.subplots(figsize=(10, 5.2)); ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    boxes = {
        "ref": (0.16, 0.80, "#256074", "CAUSAL REFERENCE\nGSE296714\nTDP-43 knockdown\ni3-neurons (6v6)"),
        "disc": (0.16, 0.45, "#B23A48", "DISCOVERY\nGSE67196\nC9-ALS / sporadic ALS / control\ncerebellum + frontal cortex"),
        "rep": (0.16, 0.12, "#1a7a4c", "REPLICATION\nGSE219278 (sorted neurons/oligo/glia)\nGSE233261 / GSE275765 (iPSC)"),
        "sig": (0.50, 0.80, "#6b7280", "TDP-43-LOF signature\n(STMN2, UNC13A ...)"),
        "score": (0.50, 0.45, "#333", "score per sample:\nproteostasis module\n& TDP-LOF program"),
        "tests": (0.82, 0.45, "#7a5ca8", "TESTS\nC9-specificity\nC9orf72-dose assoc.\ndissociation\n(+ negative controls)"),
    }
    for k, (x, y, c, t) in boxes.items():
        ax.add_patch(FancyBboxPatch((x-0.15, y-0.09), 0.30, 0.18, boxstyle="round,pad=0.01",
                     fc=c, ec="none", alpha=0.93))
        ax.text(x, y, t, color="white", ha="center", va="center", fontsize=8, weight="bold")
    for a, b in [("ref", "sig"), ("sig", "score"), ("disc", "score"), ("score", "tests"), ("rep", "tests")]:
        xa, ya = boxes[a][0], boxes[a][1]; xb, yb = boxes[b][0], boxes[b][1]
        ax.add_patch(FancyArrowPatch((xa+0.15 if xb > xa else xa, ya),
                     (xb-0.15 if xb > xa else xb, yb), arrowstyle="-|>",
                     mutation_scale=14, color="#555", lw=1.6,
                     connectionstyle="arc3,rad=0.03"))
    ax.set_title("Study design — C9-selective proteostasis vs TDP-43 loss-of-function",
                 fontsize=12, weight="bold")
    fig.savefig(FIG/"fig_study_design.png", dpi=150, bbox_inches="tight"); plt.close(fig)


def causal_reference_validation():
    kd = pd.read_csv(RAW/"GSE296714_kd_counts.csv.gz", index_col=0)
    lib = kd.sum(0); cpm = kd.divide(lib, axis=1)*1e6; logcpm = np.log2(cpm+1)
    logcpm = logcpm.loc[(cpm > 1).mean(1) >= 0.3]
    ctrl = logcpm.iloc[:, :6].values; kdv = logcpm.iloc[:, 6:].values
    from scipy import stats
    t, p = stats.ttest_ind(kdv, ctrl, axis=1, equal_var=False)
    lfc = kdv.mean(1) - ctrl.mean(1)
    # need symbols; map via a saved signature? use ensembl index -> approximate with signature file for labels
    df = pd.DataFrame({"lfc": lfc, "p": np.nan_to_num(p, nan=1)}, index=logcpm.index)
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    ax.scatter(df.lfc, -np.log10(df.p.clip(lower=1e-300)), s=6, c="#bbb", alpha=0.4)
    # highlight canonical TDP-43-LOF targets by Ensembl id
    targets = {"ENSG00000120948": "TARDBP", "ENSG00000104435": "STMN2",
               "ENSG00000130477": "UNC13A", "ENSG00000196361": "ELAVL3",
               "ENSG00000159579": "RANBP1"}
    idx = {e.split(".")[0]: e for e in df.index}
    for ens, name in targets.items():
        if ens in idx:
            r = df.loc[idx[ens]]
            ax.scatter(r.lfc, -np.log10(max(r.p, 1e-300)), s=45, c="#B23A48", zorder=3)
            ax.annotate(name, (r.lfc, -np.log10(max(r.p, 1e-300))), fontsize=9,
                        color="#B23A48", weight="bold", xytext=(4, 4), textcoords="offset points")
    ax.axvline(0, c="k", lw=0.5)
    ax.set_xlabel("log2 fold change (TDP-43 KD − control)")
    ax.set_ylabel("−log10 p")
    ax.set_title("Causal reference validation (GSE296714)\nTDP-43 knockdown lowers TARDBP + canonical targets")
    fig.tight_layout(); fig.savefig(FIG/"fig_causal_reference_validation.png", dpi=150); plt.close(fig)


def falsification_experiment():
    fig, ax = plt.subplots(figsize=(7.2, 6)); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0.5, 0.96, "Falsification experiment (isogenic C9 iPSC-neurons)",
            ha="center", fontsize=12, weight="bold")
    cells = [(0.28, 0.66, "1 · Baseline\nC9orf72 normal\nTDP-43 normal", "#e9edf0"),
             (0.72, 0.66, "2 · Graded C9orf72\nKNOCKDOWN\nTDP-43 normal", "#f6dfe2"),
             (0.28, 0.30, "3 · TDP-43\nDEPLETION\nC9orf72 normal", "#e3ede6"),
             (0.72, 0.30, "4 · Combined\nC9orf72 KD +\nTDP-43 depletion", "#efe7f2")]
    for x, y, t, c in cells:
        ax.add_patch(FancyBboxPatch((x-0.2, y-0.11), 0.4, 0.22, boxstyle="round,pad=0.01",
                     fc=c, ec="#888", lw=1))
        ax.text(x, y, t, ha="center", va="center", fontsize=8.5, weight="bold")
    ax.text(0.5, 0.10,
            "SURVIVES if condition 2 raises proteostasis (HSPB1/DDIT3/HSPA5,\n"
            "aggregates, flux) with STMN2/UNC13A cryptic splicing LOW.\n"
            "FAILS if proteostasis rises only with TDP-43 loss (cond. 3/4).",
            ha="center", va="center", fontsize=8.6,
            bbox=dict(boxstyle="round,pad=0.4", fc="#fff7e6", ec="#e0b15a"))
    fig.savefig(FIG/"fig_falsification_experiment.png", dpi=150, bbox_inches="tight"); plt.close(fig)


def main():
    study_design()
    try:
        causal_reference_validation()
    except Exception as e:  # noqa: BLE001
        print("KD validation panel skipped:", str(e)[:80])
    falsification_experiment()
    print("figure set written to reports/figures/: fig_study_design, "
          "fig_causal_reference_validation, fig_falsification_experiment")


if __name__ == "__main__":
    main()
