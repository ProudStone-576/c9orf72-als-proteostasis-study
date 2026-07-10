#!/usr/bin/env python
"""C9orf72 -> TDP-43 loss-of-function coupling: discovery + independent,
cell-type-resolved replication. (Track 4: the C9->TDP-43 bridge.)

Evidence chain:
  1. CAUSAL reference : TDP-43 knockdown i3-neuron signature (GSE296714).
  2. DISCOVERY        : GSE67196 (C9 / sporadic ALS / control; cerebellum +
     frontal cortex) - C9-specificity, C9orf72-dose coupling, region, controls.
  3. REPLICATION      : GSE219278 (FACS-sorted neurons / oligo / glia; C9-ALS vs
     control; motor + frontal cortex) - cell-type localization + replication.

Pre-registered in PREREGISTRATION.md. HYPOTHESIS GENERATION ONLY; no clinical
claims; does not establish causality.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np, pandas as pd, requests
from scipy import stats

GSE219278_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE219nnn/GSE219278/suppl/"
                 "GSE219278_allSamples_rsem_genes_results_counts_annotated.tsv.gz")


def _ensure(path, url):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        print(f"[get ] {url}")
        path.write_bytes(requests.get(url, timeout=300).content)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
RAW = ROOT/"data"/"raw"; PROC = ROOT/"data"/"processed"; META = ROOT/"data"/"metadata"
TBL = ROOT/"reports"/"tables"; FIG = ROOT/"reports"/"figures"; FINAL = ROOT/"reports"/"final"
for d in (TBL, FIG, FINAL):
    d.mkdir(parents=True, exist_ok=True)

NEURON_MARKERS = ["RBFOX3", "SYT1", "SNAP25", "NEFL", "MAP2", "GAP43", "SYP", "ENO2"]
RNG = np.random.default_rng(42)


def load_signature():
    s = pd.read_csv(TBL/"tdp43_lof_signature.csv")
    up = list(s[s.direction == "up_on_TDP_loss"].gene)
    down = list(s[s.direction == "down_on_TDP_loss"].gene)
    return up, down


def directional_score(logexpr, up, down):
    """mean z(up) - mean z(down), z-scored within THIS submatrix (genes x samples)."""
    def zmean(genes):
        g = [x for x in genes if x in logexpr.index]
        if not g:
            return pd.Series(0.0, index=logexpr.columns), 0
        sub = logexpr.loc[g]
        z = sub.sub(sub.mean(1), axis=0).div(sub.std(1, ddof=0).replace(0, np.nan), axis=0)
        return z.fillna(0).mean(0), len(g)
    zu, nu = zmean(up); zd, nd = zmean(down)
    return zu - zd, nu, nd


def partial_spearman(x, y, z):
    """Spearman partial correlation of x,y controlling for z (rank-residual method)."""
    xr, yr, zr = (stats.rankdata(v) for v in (x, y, z))
    zr = np.c_[np.ones_like(zr), zr]
    bx = np.linalg.lstsq(zr, xr, rcond=None)[0]; rx = xr - zr @ bx
    by = np.linalg.lstsq(zr, yr, rcond=None)[0]; ry = yr - zr @ by
    r, p = stats.pearsonr(rx, ry)
    return float(r), float(p)


# --------------------------------------------------------------------------- #
def discovery_gse67196(up, down):
    logcpm = pd.read_parquet(PROC/"GSE67196_logcpm.parquet")
    meta = pd.read_csv(META/"GSE67196_sample_metadata.csv").rename(columns={"index": "count_col"}).set_index("count_col")
    res = {}
    scores_by_tissue = {}
    for tissue in ["cerebellum", "frontal_cortex"]:
        m = meta[meta.tissue == tissue]
        expr = logcpm[m.index]
        tdp, nu, nd = directional_score(expr, up, down)
        neur, _, _ = directional_score(expr, NEURON_MARKERS, [])  # neuronal fraction proxy
        c9 = expr.loc["C9orf72"]
        g = m.genotype
        scores_by_tissue[tissue] = pd.DataFrame({"tdp": tdp, "c9orf72": c9, "neuron": neur, "genotype": g})

        def mw(a, b):
            return round(float(stats.mannwhitneyu(a, b, alternative="greater").pvalue), 4)
        tdp_c9 = tdp[(g == "c9ALS").values]; tdp_s = tdp[(g == "sALS").values]; tdp_ctl = tdp[(g == "control").values]

        # H1: C9-specificity of TDP-LOF elevation
        h1 = {"mean_c9": round(float(tdp_c9.mean()), 3), "mean_sALS": round(float(tdp_s.mean()), 3),
              "mean_control": round(float(tdp_ctl.mean()), 3),
              "p_c9_gt_control": mw(tdp_c9, tdp_ctl), "p_c9_gt_sALS": mw(tdp_c9, tdp_s),
              "p_sALS_gt_control": mw(tdp_s, tdp_ctl)}

        # H2: dose coupling (all samples + within C9 + within sporadic negative control)
        r_all, p_all = stats.spearmanr(tdp.values, c9.values)
        c9mask = (g == "c9ALS").values; smask = (g == "sALS").values
        r_c9, p_c9 = stats.spearmanr(tdp[c9mask].values, c9[c9mask].values)
        r_s, p_s = stats.spearmanr(tdp[smask].values, c9[smask].values)
        # composition-adjusted (partial, controlling neuronal fraction)
        pr, pp = partial_spearman(tdp.values, c9.values, neur.values)

        # permutation null: random gene sets same size -> coupling rho distribution
        allgenes = list(expr.index)
        null = []
        for _ in range(500):
            ru = RNG.choice(allgenes, size=len(up), replace=False)
            rd = RNG.choice(allgenes, size=len(down), replace=False)
            rs, _, _ = directional_score(expr, list(ru), list(rd))
            null.append(stats.spearmanr(rs.values, c9.values)[0])
        null = np.array(null)
        emp_p = float((np.sum(np.abs(null) >= abs(r_all)) + 1) / (len(null) + 1))

        h2 = {"rho_all": round(float(r_all), 3), "p_all": round(float(p_all), 5),
              "rho_within_c9": round(float(r_c9), 3), "p_within_c9": round(float(p_c9), 4),
              "rho_within_sALS_negctrl": round(float(r_s), 3), "p_within_sALS": round(float(p_s), 4),
              "partial_rho_adj_neuronfrac": round(pr, 3), "partial_p": round(pp, 5),
              "permutation_null_mean": round(float(null.mean()), 3),
              "permutation_p_vs_random_sets": round(emp_p, 4)}
        res[tissue] = {"n": {k: int((g == k).sum()) for k in ["c9ALS", "sALS", "control"]},
                       "sig_genes_used": {"up": nu, "down": nd},
                       "H1_C9_specificity": h1, "H2_dose_coupling": h2}
    return res, scores_by_tissue


# --------------------------------------------------------------------------- #
def replication_gse219278(up, down):
    _ensure(RAW/"GSE219278_counts.tsv.gz", GSE219278_URL)
    df = pd.read_csv(RAW/"GSE219278_counts.tsv.gz", sep="\t")
    df = df.drop(columns=[c for c in ["gene_ID", "gene_type"] if c in df.columns])
    df = df.set_index("gene_name")
    df = df[~df.index.duplicated(keep="first")]
    cols = pd.DataFrame([c.split("_") for c in df.columns],
                        columns=["disease", "donor", "region", "celltype"], index=df.columns)
    # normalize (CPM+log2) on full matrix
    counts = df.apply(pd.to_numeric, errors="coerce").fillna(0)
    lib = counts.sum(0); cpm = counts.divide(lib, axis=1) * 1e6
    logcpm = np.log2(cpm + 1.0)

    out = {}
    for celltype in ["Neurons", "OligoLineage", "OtherGlia"]:
        for region in ["MotorCortex", "FrontalCortex"]:
            sel = cols[(cols.celltype == celltype) & (cols.region == region)
                       & (cols.disease.isin(["C9ALS", "Control"]))].index
            if len(sel) < 6:
                continue
            sub = logcpm[sel]
            keep = (cpm[sel] > 1).mean(1) >= 0.3
            sub = sub.loc[keep]
            tdp, nu, nd = directional_score(sub, up, down)
            dis = cols.loc[sel, "disease"]
            a = tdp[(dis == "C9ALS").values]; b = tdp[(dis == "Control").values]
            p = float(stats.mannwhitneyu(a, b, alternative="greater").pvalue)
            c9 = sub.loc["C9orf72"] if "C9orf72" in sub.index else None
            r_c9 = None
            if c9 is not None:
                r_c9 = round(float(stats.spearmanr(tdp.values, c9.values)[0]), 3)
            out[f"{celltype}_{region}"] = {
                "n_c9als": int((dis == "C9ALS").sum()), "n_control": int((dis == "Control").sum()),
                "mean_c9als": round(float(a.mean()), 3), "mean_control": round(float(b.mean()), 3),
                "p_c9_gt_control": round(p, 4),
                "effect_delta": round(float(a.mean() - b.mean()), 3),
                "rho_tdp_vs_c9orf72": r_c9,
                "sig_genes_used": {"up": nu, "down": nd}}
    return out


def main():
    up, down = load_signature()
    print(f"TDP-LOF signature: {len(up)} up_on_loss, {len(down)} down_on_loss")

    disc, scores = discovery_gse67196(up, down)
    rep = replication_gse219278(up, down)

    summary = {
        "claim_track": "C9orf72 -> TDP-43 loss-of-function coupling (Track 4)",
        "causal_reference": "GSE296714 TDP-43 KD i3-neurons",
        "discovery_GSE67196": disc,
        "replication_GSE219278_sorted": rep,
        "caveat": "Discovery + one independent replication. Association, not "
                  "causality. Hypothesis generation only; no clinical claims.",
    }
    (FINAL/"c9_tdp43_discovery.json").write_text(json.dumps(summary, indent=2, default=str))

    # ---- figures ----
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    colors = {"control": "#888", "sALS": "#3498db", "c9ALS": "#c0392b"}
    sc = scores["frontal_cortex"]
    for gname in ["control", "sALS", "c9ALS"]:
        s = sc[sc.genotype == gname]
        axes[0].scatter(s.c9orf72, s.tdp, c=colors[gname], s=45, label=gname, alpha=0.85)
    axes[0].set_xlabel("C9orf72 expression (log2 CPM)"); axes[0].set_ylabel("TDP-43-LOF score")
    r = disc["frontal_cortex"]["H2_dose_coupling"]["rho_all"]
    axes[0].set_title(f"Dose coupling — frontal cortex\nrho={r}")
    axes[0].legend(frameon=False, fontsize=8)
    # group box (cerebellum + cortex)
    for ax, tissue in zip([axes[1], axes[2]], ["cerebellum", "frontal_cortex"]):
        s = scores[tissue]
        data = [s[s.genotype == g].tdp.values for g in ["control", "sALS", "c9ALS"]]
        ax.boxplot(data, labels=["control", "sALS", "c9ALS"])
        for i, d in enumerate(data):
            ax.scatter(np.random.normal(i+1, 0.05, len(d)), d, s=16, alpha=0.6)
        ax.axhline(0, c="k", lw=0.4)
        ax.set_ylabel("TDP-43-LOF score"); ax.set_title(f"TDP-43-LOF by group — {tissue}")
    fig.tight_layout(); fig.savefig(FIG/"c9_tdp43_discovery.png", dpi=150); plt.close(fig)

    # replication figure (sorted cell types)
    if rep:
        fig, ax = plt.subplots(figsize=(9, 4.5))
        keys = list(rep.keys())
        deltas = [rep[k]["effect_delta"] for k in keys]
        cols_ = ["#c0392b" if k.startswith("Neurons") else "#7f8c8d" for k in keys]
        ax.barh(keys, deltas, color=cols_)
        ax.axvline(0, c="k", lw=0.6)
        ax.set_xlabel("TDP-43-LOF: C9-ALS minus Control (sorted populations)")
        ax.set_title("Cell-type-resolved replication (GSE219278)")
        fig.tight_layout(); fig.savefig(FIG/"c9_tdp43_replication_celltype.png", dpi=150); plt.close(fig)

    print("\n=== DISCOVERY (GSE67196) ===")
    for t in ["cerebellum", "frontal_cortex"]:
        print(t, json.dumps(disc[t], indent=1))
    print("\n=== REPLICATION (GSE219278 sorted) ===")
    for k, v in rep.items():
        print(f"  {k}: delta={v['effect_delta']} p={v['p_c9_gt_control']} "
              f"(C9={v['mean_c9als']} vs Ctl={v['mean_control']}, n={v['n_c9als']}/{v['n_control']})")
    return summary


if __name__ == "__main__":
    main()
