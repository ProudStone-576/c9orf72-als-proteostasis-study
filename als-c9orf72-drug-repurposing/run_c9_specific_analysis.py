#!/usr/bin/env python
"""C9orf72-SPECIFIC signature discovery (novel angle).

Most ALS repurposing treats ALS as one disease. GSE67196 uniquely contains
c9ALS + sporadic ALS (sALS) + control in TWO brain regions (cerebellum,
frontal cortex). That lets us subtract two confounds that normally dominate:
  (a) shared/generic ALS biology (present in sALS too), and
  (b) generic postmortem-brain signal (present in all groups).

We define the C9-SPECIFIC axis per gene as:
    delta = log2FC(c9ALS vs control)  -  log2FC(sALS vs control)
i.e. the disease effect that is UNIQUE to the C9orf72 genotype beyond sporadic
ALS. We then keep genes whose C9-specific delta is:
  - large in magnitude,
  - confirmed in direction by the direct c9ALS-vs-sALS contrast, and
  - REPLICATED in the same direction across BOTH tissues.

Outputs a core C9-specific signature, quantifies how specific it is (C9 vs sALS
effect correlation), enriches it against C9 mechanism sets, and re-runs LINCS
reversal on this refined signature.

HYPOTHESIS GENERATION ONLY. No clinical claims. Small n -> directional.
"""
from __future__ import annotations
import json, time, re
from pathlib import Path
import numpy as np, pandas as pd, requests
from scipy import stats

from src import differential_expression as de_mod
from src import signatures as sig_mod
from src import pathways as pw
from src import visualization as viz
from src.config import Config

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
PROC = ROOT/"data"/"processed"; META = ROOT/"data"/"metadata"
TBL = ROOT/"reports"/"tables"; FIG = ROOT/"reports"/"figures"; FINAL = ROOT/"reports"/"final"
for d in (TBL, FIG, FINAL):
    d.mkdir(parents=True, exist_ok=True)

ENRICHR = "https://maayanlab.cloud/Enrichr"
TISSUES = ["cerebellum", "frontal_cortex"]
DELTA_THRESHOLD = 0.75     # min |C9-specific delta| (log2) to call a gene C9-specific
SALS_CEILING = 0.5         # sALS effect must be modest for "specific"
TOP_N_REVERSAL = 150


def contrasts_for_tissue(logcpm, meta, tissue):
    """Return DE tables for c9-vs-ctrl, sALS-vs-ctrl, c9-vs-sALS in one tissue."""
    m = meta[meta.tissue == tissue].copy()
    out = {}
    specs = {
        "c9_vs_ctrl": ("c9ALS", "control"),
        "sals_vs_ctrl": ("sALS", "control"),
        "c9_vs_sals": ("c9ALS", "sALS"),
    }
    for name, (dis, ctrl) in specs.items():
        sub = m[m.genotype.isin([dis, ctrl])].copy()
        sub["condition"] = sub.genotype.map({dis: "disease", ctrl: "control"})
        expr = logcpm[sub.index]
        out[name] = de_mod.differential_expression(
            expr, sub, test="t_test", multiple_testing="fdr_bh")
    return out


def main():
    cfg = Config.load()
    logcpm = pd.read_parquet(PROC/"GSE67196_logcpm.parquet")
    meta = pd.read_csv(META/"GSE67196_sample_metadata.csv").rename(columns={"index": "count_col"})
    meta = meta.set_index("count_col")

    per_tissue = {t: contrasts_for_tissue(logcpm, meta, t) for t in TISSUES}

    # Build a per-gene table of C9 effect, sALS effect, and C9-specific delta.
    frames = {}
    for t in TISSUES:
        c9 = per_tissue[t]["c9_vs_ctrl"]
        sals = per_tissue[t]["sals_vs_ctrl"]
        c9s = per_tissue[t]["c9_vs_sals"]
        shared = c9.index.intersection(sals.index).intersection(c9s.index)
        df = pd.DataFrame({
            "c9_effect": c9.loc[shared, "log2fc"],
            "c9_p": c9.loc[shared, "pvalue"],
            "sals_effect": sals.loc[shared, "log2fc"],
            "c9_vs_sals_effect": c9s.loc[shared, "log2fc"],
            "c9_vs_sals_p": c9s.loc[shared, "pvalue"],
        })
        df["c9_specific_delta"] = df["c9_effect"] - df["sals_effect"]
        frames[t] = df

    # How correlated are C9 and sporadic-ALS effects? (shared ALS biology test)
    c9_sals_corr = {}
    for t in TISSUES:
        d = frames[t]
        r, _ = stats.spearmanr(d["c9_effect"], d["sals_effect"])
        c9_sals_corr[t] = round(float(r), 3)

    # C9-specific gene call per tissue.
    def call_specific(df):
        cond = (
            (df["c9_specific_delta"].abs() >= DELTA_THRESHOLD)
            & (df["sals_effect"].abs() <= SALS_CEILING)
            & (np.sign(df["c9_specific_delta"]) == np.sign(df["c9_vs_sals_effect"]))
            & (df["c9_vs_sals_p"] < 0.05)
        )
        return df[cond].copy()

    spec = {t: call_specific(frames[t]) for t in TISSUES}

    # Cross-tissue replication: same-direction C9-specific delta in BOTH tissues.
    common = spec["cerebellum"].index.intersection(spec["frontal_cortex"].index)
    core_rows = []
    for g in common:
        d_cbl = frames["cerebellum"].loc[g, "c9_specific_delta"]
        d_fcx = frames["frontal_cortex"].loc[g, "c9_specific_delta"]
        if np.sign(d_cbl) == np.sign(d_fcx):
            core_rows.append({
                "gene": g, "delta_cerebellum": round(d_cbl, 3),
                "delta_frontal_cortex": round(d_fcx, 3),
                "c9_effect_cbl": round(frames["cerebellum"].loc[g, "c9_effect"], 3),
                "sals_effect_cbl": round(frames["cerebellum"].loc[g, "sals_effect"], 3),
                "direction": "up_in_C9" if d_cbl > 0 else "down_in_C9",
            })
    core = pd.DataFrame(core_rows).sort_values("delta_cerebellum", key=abs, ascending=False) \
        if core_rows else pd.DataFrame(columns=["gene", "direction"])
    core.to_csv(TBL/"c9_specific_core_signature.csv", index=False)

    # Also a broader per-tissue union (for reversal power), cerebellum-anchored.
    cbl_spec = spec["cerebellum"]
    up_genes = list(cbl_spec[cbl_spec.c9_specific_delta > 0].index)
    down_genes = list(cbl_spec[cbl_spec.c9_specific_delta < 0].index)

    # Mechanism enrichment on the C9-specific cerebellum set.
    mech = cfg.mechanism_genes()
    background = list(logcpm.index)
    enr = pw.hypergeometric_enrichment(up_genes + down_genes, mech, background)
    enr.to_csv(TBL/"c9_specific_mechanism_enrichment.csv", index=False)

    # GO/pathway via Enrichr (real, network) for a richer functional read.
    def enrichr(genes, lib):
        genes = [g for g in genes if isinstance(g, str) and g]
        if len(genes) < 5:
            return []
        try:
            a = requests.post(f"{ENRICHR}/addList",
                              files={"list": (None, "\n".join(genes)),
                                     "description": (None, "c9spec")}, timeout=60)
            a.raise_for_status(); time.sleep(0.5)
            r = requests.get(f"{ENRICHR}/enrich",
                             params={"userListId": a.json()["userListId"], "backgroundType": lib}, timeout=90)
            r.raise_for_status()
            return r.json().get(lib, [])
        except Exception:
            return []

    go_rows = enrichr(up_genes + down_genes, "GO_Biological_Process_2021")
    go = pd.DataFrame([{"term": r[1], "pvalue": r[2], "adj_p": r[6],
                        "overlap": len(r[5]), "genes": ",".join(r[5][:15])} for r in go_rows[:25]])
    if not go.empty:
        go.to_csv(TBL/"c9_specific_GO_enrichment.csv", index=False)

    # ---- specificity scatter figures ----
    for t in TISSUES:
        d = frames[t]
        fig, ax = plt.subplots(figsize=(6, 6))
        ax.scatter(d["sals_effect"], d["c9_effect"], s=5, c="#bbbbbb", alpha=0.4, label="all genes")
        sg = spec[t]
        ax.scatter(sg["sals_effect"], sg["c9_effect"], s=14, c="#c0392b", label="C9-specific")
        lim = np.nanpercentile(np.abs(np.r_[d["sals_effect"], d["c9_effect"]]), 99)
        ax.plot([-lim, lim], [-lim, lim], "k--", lw=0.8, label="shared-ALS diagonal")
        ax.axhline(0, c="k", lw=0.4); ax.axvline(0, c="k", lw=0.4)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        ax.set_xlabel("sporadic ALS effect (log2FC vs control)")
        ax.set_ylabel("C9-ALS effect (log2FC vs control)")
        ax.set_title(f"C9-specific vs shared-ALS effects — {t}")
        ax.legend(frameon=False, fontsize=8)
        fig.savefig(FIG/f"c9_specificity_scatter_{t}.png", dpi=150, bbox_inches="tight")
        plt.close(fig)

    # ---- LINCS reversal on the C9-SPECIFIC cerebellum signature ----
    def lincs_reversers(genes, lib):
        rows = enrichr(genes, lib)
        nsig = {}
        for r in rows:
            if r[6] < 0.05:
                m = re.search(r"\d+H-(.+?)-[^-]+$", r[1])
                d = (m.group(1) if m else r[1].split()[-1]).strip().lower()
                nsig[d] = nsig.get(d, 0) + 1
        return pd.Series(nsig)

    rev_up = lincs_reversers(up_genes, "LINCS_L1000_Chem_Pert_down")   # push C9-up down
    rev_down = lincs_reversers(down_genes, "LINCS_L1000_Chem_Pert_up")  # push C9-down up
    rev = pd.concat([rev_up.rename("revUP"), rev_down.rename("revDOWN")], axis=1).fillna(0)
    rev["n_sig_reversing"] = rev.revUP + rev.revDOWN
    rev["concordant"] = (rev.revUP > 0) & (rev.revDOWN > 0)
    rev = rev.sort_values(["concordant", "n_sig_reversing"], ascending=False)
    rev.to_csv(TBL/"c9_specific_reversers_lincs.csv")

    # ---- VALIDATION: is the proteostasis module C9-SELECTIVE across groups? ----
    module = ["HSPB1", "DNAJB1", "SERPINH1", "CRYAB", "BAG3", "DDIT3",
              "PPP1R15A", "DEDD2", "TGIF1", "HSPA1A", "HSPA1B", "HSPH1"]
    present = [g for g in module if g in logcpm.index]

    def module_score(expr):
        sub = expr.loc[present]
        z = sub.sub(sub.mean(axis=1), axis=0).div(
            sub.std(axis=1, ddof=0).replace(0, np.nan), axis=0)
        return z.fillna(0).mean(axis=0)

    module_validation = {"module_genes": present}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for ax, t in zip(axes, TISSUES):
        m = meta[meta.tissue == t]
        sc = module_score(logcpm[m.index])
        grp = {g: sc[m.index[m.genotype == g]].values for g in ["control", "sALS", "c9ALS"]}
        p_c9_sals = stats.mannwhitneyu(grp["c9ALS"], grp["sALS"], alternative="greater").pvalue
        p_c9_ctrl = stats.mannwhitneyu(grp["c9ALS"], grp["control"], alternative="greater").pvalue
        p_sals_ctrl = stats.mannwhitneyu(grp["sALS"], grp["control"], alternative="greater").pvalue
        module_validation[t] = {
            "mean_c9": round(float(grp["c9ALS"].mean()), 3),
            "mean_sALS": round(float(grp["sALS"].mean()), 3),
            "mean_control": round(float(grp["control"].mean()), 3),
            "p_c9_vs_sALS": round(float(p_c9_sals), 4),
            "p_c9_vs_control": round(float(p_c9_ctrl), 4),
            "p_sALS_vs_control": round(float(p_sals_ctrl), 4),
        }
        data = [grp["control"], grp["sALS"], grp["c9ALS"]]
        ax.boxplot(data, labels=["control", "sALS", "c9ALS"])
        for i, d in enumerate(data):
            ax.scatter(np.random.normal(i + 1, 0.05, len(d)), d, s=18, alpha=0.7)
        ax.set_title(f"{t}: proteostasis module (C9-specific)")
        ax.set_ylabel("module z-score")
    fig.tight_layout()
    fig.savefig(FIG/"c9_proteostasis_module_by_group.png", dpi=150)
    plt.close(fig)

    summary = {
        "angle": "C9orf72-SPECIFIC signature = C9-ALS effect minus sporadic-ALS "
                 "effect, cross-tissue replicated. Removes shared-ALS + generic "
                 "postmortem signal to expose genotype-specific biology.",
        "caveat": "Small n per group (c9=8, sALS=10, ctrl=8-9/tissue). Directional, "
                  "underpowered; hypothesis generation only. No clinical claims.",
        "c9_vs_sals_effect_correlation": c9_sals_corr,
        "n_c9_specific_per_tissue": {t: int(len(spec[t])) for t in TISSUES},
        "core_cross_tissue_n": int(len(core)),
        "core_signature": core.head(40).to_dict("records"),
        "cerebellum_c9_specific": {"n_up": len(up_genes), "n_down": len(down_genes)},
        "mechanism_enrichment_top": enr.head(6).to_dict("records") if not enr.empty else [],
        "GO_top": go.head(10).to_dict("records") if not go.empty else [],
        "proteostasis_module_validation": module_validation,
        "lincs_reversal_on_c9_specific": {
            "n_reversers": int((rev.n_sig_reversing > 0).sum()),
            "n_concordant": int(rev.concordant.sum()),
            "top15": rev.head(15).reset_index().rename(columns={"index": "drug"}).to_dict("records"),
        },
    }
    (FINAL/"c9_specific_findings.json").write_text(json.dumps(summary, indent=2, default=str))

    print("=== C9-SPECIFIC ANALYSIS ===")
    print("C9 vs sporadic-ALS effect correlation (shared biology):", c9_sals_corr)
    print("N C9-specific genes per tissue:", {t: len(spec[t]) for t in TISSUES})
    print(f"Cross-tissue CORE C9-specific genes: {len(core)}")
    if len(core):
        print(core.head(25).to_string(index=False))
    print("\nMechanism enrichment (top):")
    if not enr.empty:
        print(enr.head(6)[["gene_set", "overlap", "fold_enrichment", "pvalue", "padj"]].to_string(index=False))
    print("\nGO BP (top):")
    if not go.empty:
        print(go.head(8)[["term", "overlap", "adj_p"]].to_string(index=False))
    print("\nLINCS reversal on C9-SPECIFIC signature:")
    print(f"  reversers={int((rev.n_sig_reversing>0).sum())}, concordant={int(rev.concordant.sum())}")
    if (rev.n_sig_reversing > 0).any():
        print(rev.head(15).to_string())
    return summary


if __name__ == "__main__":
    main()
