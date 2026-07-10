"""End-to-end synthetic demo pipeline.

Runs the WHOLE method on labelled-synthetic data so the mechanics can be
verified without downloading any real patient data. Every output is written to
reports/ and clearly marked synthetic.

Steps: generate -> QC -> DE (two cohorts) -> signatures -> replication ->
consensus -> pathway enrichment -> synthetic compounds -> reversal ->
prioritization -> figures + tables + JSON report.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict

import numpy as np
import pandas as pd

from . import (
    compounds as cmp,
    data_access as da,
    differential_expression as de_mod,
    pathways as pw,
    prioritization as prio,
    qc as qc_mod,
    signatures as sig_mod,
    visualization as viz,
)
from .config import Config
from .utils import set_seed, log_versions, ensure_dir, minmax_scale


SYNTHETIC_BANNER = (
    "SYNTHETIC DATA — for pipeline demonstration only. Not real patients. "
    "No biological or clinical conclusions may be drawn."
)


def _mechanism_relevance_for_compounds(
    compounds, core_targets: list[str], seed: int
) -> Dict[str, float]:
    """Assign a synthetic mechanism-relevance score per compound.

    Reversers get a modest boost; a couple of compounds are annotated as hitting
    core C9orf72 targets. Purely synthetic placeholder evidence.
    """
    rng = np.random.default_rng(seed)
    out = {}
    for i, c in enumerate(compounds):
        base = rng.uniform(0.1, 0.5)
        if c.moa == "synthetic_reverser":
            base = min(1.0, base + 0.3)
        out[c.compound_id] = round(float(base), 3)
    return out


def run_synthetic_demo(config: Config | None = None, verbose: bool = True) -> Dict:
    """Run the synthetic end-to-end pipeline; return a summary dict."""
    config = config or Config.load()
    seed = config.seed
    set_seed(seed)

    demo = config.project.get("synthetic_demo", {})
    de_cfg = config.project.get("differential_expression", {})
    cmp_cfg = config.project.get("compounds", {})
    scoring_cfg = config.scoring_weights

    fig_dir = ensure_dir(config.path("reports_figures"))
    tbl_dir = ensure_dir(config.path("reports_tables"))
    final_dir = ensure_dir(config.path("reports_final"))
    log_versions(out_path=config.repo_root / config.project["reproducibility"]["versions_log_path"])

    def say(msg: str) -> None:
        if verbose:
            print(msg)

    say(f"[demo] {SYNTHETIC_BANNER}")

    # 1. Generate two synthetic cohorts ------------------------------------
    ds1 = da.make_synthetic_expression(
        n_genes=demo.get("n_genes", 2000),
        n_disease=demo.get("n_disease_samples", 20),
        n_control=demo.get("n_control_samples", 20),
        n_signature_genes=demo.get("n_signature_genes", 150),
        effect_size=demo.get("effect_size", 1.5),
        noise_sd=demo.get("noise_sd", 1.0),
        seed=seed,
    )
    ds2 = da.make_second_synthetic_cohort(ds1, seed=seed + 5)

    # 2. QC ----------------------------------------------------------------
    qc1 = qc_mod.qc_summary(ds1.expression, ds1.sample_metadata)
    say(f"[qc] cohort1: {qc1}")
    viz.pca_plot(ds1.expression, ds1.sample_metadata,
                 out_path=fig_dir / "synthetic_pca_cohort1.png",
                 title="PCA cohort1 (synthetic)")

    # 3. Differential expression on both cohorts ---------------------------
    de1 = de_mod.differential_expression(
        ds1.expression, ds1.sample_metadata,
        test=de_cfg.get("test", "mann_whitney"),
        multiple_testing=de_cfg.get("multiple_testing", "fdr_bh"),
    )
    de2 = de_mod.differential_expression(
        ds2.expression, ds2.sample_metadata,
        test=de_cfg.get("test", "mann_whitney"),
        multiple_testing=de_cfg.get("multiple_testing", "fdr_bh"),
    )
    de1.to_csv(tbl_dir / "synthetic_de_cohort1.csv")
    de2.to_csv(tbl_dir / "synthetic_de_cohort2.csv")
    viz.volcano_plot(de1, out_path=fig_dir / "synthetic_volcano_cohort1.png",
                     title="Volcano cohort1 (synthetic)")
    viz.ma_plot(de1, out_path=fig_dir / "synthetic_ma_cohort1.png",
                title="MA cohort1 (synthetic)")

    # 4. Signatures --------------------------------------------------------
    padj_t = de_cfg.get("padj_threshold", 0.05)
    lfc_t = de_cfg.get("log2fc_threshold", 1.0)
    top_n = de_cfg.get("signature_top_n", 200)
    sig1 = sig_mod.build_signature(de1, padj_t, lfc_t, top_n)
    sig2 = sig_mod.build_signature(de2, padj_t, lfc_t, top_n)
    say(f"[signature] cohort1: {len(sig1.up_genes)} up, {len(sig1.down_genes)} down")

    # Recovery of the injected ground truth (sanity check, synthetic only).
    true_up = set(ds1.true_up_genes)
    recovered_up = len(set(sig1.up_genes) & true_up)
    say(f"[signature] recovered {recovered_up}/{len(true_up)} true up-genes")

    # 5. Replication + consensus ------------------------------------------
    rep = sig_mod.replication_report(de1, de2, sig1, sig2)
    say(f"[replication] {rep}")
    consensus = sig_mod.consensus_signature(
        [de1, de2], padj_t, lfc_t, min_datasets=config.project["replication"]["min_datasets"]
    )
    say(f"[consensus] {len(consensus.up_genes)} up, {len(consensus.down_genes)} down")
    consensus.to_frame().to_csv(tbl_dir / "synthetic_consensus_signature.csv", index=False)
    viz.signature_heatmap(ds1.expression, consensus.genes[:60], ds1.sample_metadata,
                          out_path=fig_dir / "synthetic_signature_heatmap.png",
                          title="Consensus signature heatmap (synthetic)")

    # 6. Pathway enrichment (synthetic mechanism sets) ---------------------
    mech_genes = config.mechanism_genes()
    # Map synthetic signature genes onto mechanism sets is not meaningful
    # (synthetic gene names differ), so we demo the enrichment API on the
    # mechanism gene universe itself and record that it runs.
    background = list(ds1.expression.index)
    enr = pw.hypergeometric_enrichment(consensus.genes, mech_genes, background)
    enr.to_csv(tbl_dir / "synthetic_pathway_enrichment.csv", index=False)

    # 7. Synthetic compound library + reversal -----------------------------
    compounds = cmp.make_synthetic_compounds(
        consensus if consensus.genes else sig1,
        gene_universe=list(ds1.expression.index),
        n_compounds=demo.get("n_compounds", 40),
        n_reversing=demo.get("n_reversing_compounds", 5),
        seed=seed,
    )
    reversal = cmp.score_compound_library(
        consensus if consensus.genes else sig1,
        compounds,
        min_overlap=cmp_cfg.get("min_signature_overlap", 10),
    )
    reversal.to_csv(tbl_dir / "synthetic_reversal_scores.csv")
    say(f"[reversal] top compound: {reversal.index[0]} "
        f"(score={reversal.iloc[0]['reversal_score']:.3f})")

    # 8. Assemble candidates with SEPARATE synthetic biological evidence ----
    rng = np.random.default_rng(seed)
    core_targets = config.gene_sets.get("core_c9orf72_targets", [])
    mech_rel = _mechanism_relevance_for_compounds(compounds, core_targets, seed)

    candidates = reversal.copy()
    candidates = candidates.rename(columns={"reversal_score": "signature_reversal_score"})
    n = len(candidates)
    # Synthetic, clearly-fake biological evidence components (0..1).
    candidates["replication_score"] = np.round(rng.uniform(0.3, 0.9, n), 3)
    candidates["mechanism_relevance_score"] = [mech_rel[i] for i in candidates.index]
    candidates["cns_relevance_score"] = np.round(rng.uniform(0.2, 0.9, n), 3)
    candidates["prior_neurodegeneration_evidence_score"] = np.round(rng.uniform(0.0, 0.8, n), 3)
    candidates["safety_evidence_score"] = np.round(rng.uniform(0.3, 0.95, n), 3)
    candidates["evidence_quality_score"] = np.round(rng.uniform(0.2, 0.8, n), 3)
    candidates["toxicity_concern"] = np.round(rng.uniform(0.0, 0.5, n), 3)
    candidates["moa"] = [c.moa for c in compounds]  # aligned by construction order
    # Realign moa to index safely:
    moa_map = {c.compound_id: c.moa for c in compounds}
    candidates["moa"] = [moa_map.get(i, "") for i in candidates.index]

    # 9. Prioritize --------------------------------------------------------
    ranked = prio.prioritize(
        candidates,
        weights=scoring_cfg.get("weights"),
        scoring_cfg=scoring_cfg,
    )
    ranked.to_csv(tbl_dir / "synthetic_candidate_ranking.csv")
    viz.compound_ranking_barplot(ranked, out_path=fig_dir / "synthetic_candidate_ranking.png")
    say(f"[prioritize] top candidate: {ranked.index[0]} "
        f"(final_score={ranked.iloc[0]['final_score']:.3f})")

    # Evidence cards for the top 5.
    cards = [prio.evidence_card(ranked.iloc[i]) for i in range(min(5, len(ranked)))]

    # 10. JSON summary report ---------------------------------------------
    summary = {
        "SYNTHETIC": True,
        "banner": SYNTHETIC_BANNER,
        "seed": seed,
        "qc_cohort1": qc1,
        "signature_cohort1": {"n_up": len(sig1.up_genes), "n_down": len(sig1.down_genes)},
        "recovered_true_up": recovered_up,
        "replication": rep,
        "consensus": {"n_up": len(consensus.up_genes), "n_down": len(consensus.down_genes)},
        "top_reversal_compound": reversal.index[0],
        "top_candidate": ranked.index[0],
        "top5_cards": cards,
    }
    with (final_dir / "synthetic_demo_report.json").open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, default=str)

    say("[demo] wrote figures to reports/figures, tables to reports/tables, "
        "report to reports/final/synthetic_demo_report.json")
    return summary


if __name__ == "__main__":
    run_synthetic_demo()
