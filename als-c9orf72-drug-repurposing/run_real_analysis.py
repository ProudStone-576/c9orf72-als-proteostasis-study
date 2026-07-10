#!/usr/bin/env python
"""Real-data analysis driver for GSE67196 (Prudencio et al. 2015).

C9orf72 ALS (c9ALS) vs healthy control, in two brain tissues:
  - frontal cortex  (primary contrast)
  - cerebellum      (independent replication tissue)

Runs QC -> differential expression -> disease signature -> cross-tissue
replication -> mechanism gene-set enrichment, using the reusable src modules.
Outputs go to reports/. HYPOTHESIS GENERATION ONLY. No clinical claims.

Prereq: run scratchpad prep (already done) to create
  data/processed/GSE67196_logcpm.parquet
  data/metadata/GSE67196_sample_metadata.csv
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np, pandas as pd

from src.config import Config
from src import differential_expression as de_mod
from src import signatures as sig_mod
from src import pathways as pw
from src import visualization as viz
from src.utils import set_seed

ROOT = Path(__file__).resolve().parent
PROC = ROOT/"data"/"processed"
META = ROOT/"data"/"metadata"
FIG = ROOT/"reports"/"figures"; FIG.mkdir(parents=True, exist_ok=True)
TBL = ROOT/"reports"/"tables"; TBL.mkdir(parents=True, exist_ok=True)
FINAL = ROOT/"reports"/"final"; FINAL.mkdir(parents=True, exist_ok=True)

DATASET = "GSE67196 (Prudencio et al., Nat Neurosci 2015)"


def run():
    cfg = Config.load(); set_seed(cfg.seed)
    logcpm = pd.read_parquet(PROC/"GSE67196_logcpm.parquet")
    meta = pd.read_csv(META/"GSE67196_sample_metadata.csv")
    meta = meta.rename(columns={"index": "count_col"}).set_index("count_col")

    de_cfg = cfg.project["differential_expression"]
    padj_t, lfc_t = de_cfg["padj_threshold"], de_cfg["log2fc_threshold"]
    results = {}
    de_tables, sigs, ranked_sigs = {}, {}, {}

    for tissue in ["frontal_cortex", "cerebellum"]:
        sub_meta = meta[(meta.tissue == tissue) & (meta.genotype.isin(["c9ALS", "control"]))].copy()
        sub_meta["condition"] = sub_meta.genotype.map({"c9ALS": "disease", "control": "control"})
        expr = logcpm[sub_meta.index]

        # DE: Welch t-test on log2CPM (more power at small n); report effect size.
        de = de_mod.differential_expression(
            expr, sub_meta, test="t_test", multiple_testing="fdr_bh")
        de.to_csv(TBL/f"real_de_{tissue}.csv")
        de_tables[tissue] = de

        # Statistical signature (FDR-filtered) — may be empty at small n.
        sig = sig_mod.build_signature(de, padj_t, lfc_t, top_n=de_cfg["signature_top_n"])
        sigs[tissue] = sig
        # Ranked signature (CMap/LINCS-style, no FDR cutoff) — used for reversal.
        rsig = sig_mod.build_ranked_signature(de, top_n=150, rank_by="signed_logp")
        ranked_sigs[tissue] = rsig

        # figures
        viz.volcano_plot(de, padj_t, lfc_t, FIG/f"real_volcano_{tissue}.png",
                         title=f"C9-ALS vs control — {tissue} ({DATASET})")
        viz.pca_plot(expr, sub_meta, "condition", FIG/f"real_pca_{tissue}.png",
                     title=f"PCA {tissue} (C9-ALS vs control)")
        viz.signature_heatmap(expr, sig.genes[:60], sub_meta, "condition",
                              out_path=FIG/f"real_heatmap_{tissue}.png",
                              title=f"C9-ALS signature — {tissue}")

        n_sig = int(((de.padj < padj_t) & (de.log2fc.abs() >= lfc_t)).sum())
        results[tissue] = {
            "n_c9als": int((sub_meta.condition == "disease").sum()),
            "n_control": int((sub_meta.condition == "control").sum()),
            "n_genes_tested": int(de.shape[0]),
            "n_significant": n_sig,
            "n_up": len(sig.up_genes), "n_down": len(sig.down_genes),
            "top_up": sig.up_genes[:15], "top_down": sig.down_genes[:15],
        }

    # ---- replication across tissues ----
    rep = sig_mod.replication_report(
        de_tables["frontal_cortex"], de_tables["cerebellum"],
        sigs["frontal_cortex"], sigs["cerebellum"])
    consensus = sig_mod.consensus_signature(
        [de_tables["frontal_cortex"], de_tables["cerebellum"]],
        padj_t, lfc_t, min_datasets=2)
    consensus.to_frame().to_csv(TBL/"real_consensus_signature.csv", index=False)

    # Ranked consensus = genes ranked in the SAME direction in BOTH tissues.
    rc_up = sorted(set(ranked_sigs["frontal_cortex"].up_genes)
                   & set(ranked_sigs["cerebellum"].up_genes))
    rc_down = sorted(set(ranked_sigs["frontal_cortex"].down_genes)
                     & set(ranked_sigs["cerebellum"].down_genes))
    ranked_consensus = sig_mod.DiseaseSignature(up_genes=rc_up, down_genes=rc_down)
    pd.DataFrame({"gene": rc_up + rc_down,
                  "direction": ["up"] * len(rc_up) + ["down"] * len(rc_down)}
                 ).to_csv(TBL/"real_ranked_consensus_signature.csv", index=False)
    # Export plain gene-symbol lists for the compound-reversal (Enrichr/LINCS) step.
    (TBL/"real_signature_up.txt").write_text("\n".join(rc_up))
    (TBL/"real_signature_down.txt").write_text("\n".join(rc_down))

    # ---- mechanism gene-set enrichment (consensus up+down) ----
    mech = cfg.mechanism_genes()
    background = list(logcpm.index)
    # Enrich the ranked-consensus genes (FDR-consensus is empty at this n).
    enr = pw.hypergeometric_enrichment(ranked_consensus.genes, mech, background)
    enr.to_csv(TBL/"real_mechanism_enrichment.csv", index=False)

    summary = {
        "dataset": DATASET,
        "note": "Computational hypothesis generation only. Requires experimental "
                "validation and clinical evaluation. No clinical claims.",
        "contrasts": results,
        "replication_fcx_vs_cerebellum": {k: (round(v, 4) if isinstance(v, float) else v)
                                          for k, v in rep.items()},
        "fdr_consensus_signature": {"n_up": len(consensus.up_genes),
                                    "n_down": len(consensus.down_genes),
                                    "note": "empty at FDR<0.05 given small n (underpowered)"},
        "ranked_consensus_signature": {
            "n_up": len(rc_up), "n_down": len(rc_down),
            "up": rc_up, "down": rc_down,
            "note": "top-150/tissue by signed -log10p, intersected across tissues, "
                    "same direction. Rank-based (CMap/LINCS style), NOT FDR-significant.",
            "c9orf72_in_signature": ("C9orf72" in rc_down or "C9orf72" in rc_up),
        },
        "mechanism_enrichment_top": enr.head(10).to_dict("records"),
    }
    (FINAL/"real_analysis_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps({
        "fdr_significant_fcx": results["frontal_cortex"]["n_significant"],
        "fdr_significant_cbl": results["cerebellum"]["n_significant"],
        "replication_rank_corr": summary["replication_fcx_vs_cerebellum"]["rank_correlation"],
        "ranked_consensus": {"up": len(rc_up), "down": len(rc_down),
                             "C9orf72_present": ("C9orf72" in rc_up + rc_down)},
        "mechanism_enrichment_top3": enr.head(3)[["gene_set", "overlap", "fold_enrichment", "pvalue"]]
            .to_dict("records") if not enr.empty else [],
    }, indent=2, default=str))
    return summary


if __name__ == "__main__":
    run()
