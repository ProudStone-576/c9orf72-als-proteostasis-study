import numpy as np
import pandas as pd

from src import signatures as sig_mod


def _de_table(up_genes, down_genes, n_null=50):
    rows = {}
    for g in up_genes:
        rows[g] = {"log2fc": 2.0, "padj": 0.001}
    for g in down_genes:
        rows[g] = {"log2fc": -2.0, "padj": 0.001}
    for i in range(n_null):
        rows[f"null_{i}"] = {"log2fc": 0.05, "padj": 0.9}
    return pd.DataFrame(rows).T


def test_build_signature_directions():
    de = _de_table(["u1", "u2"], ["d1", "d2", "d3"])
    sig = sig_mod.build_signature(de, padj_threshold=0.05, log2fc_threshold=1.0)
    assert set(sig.up_genes) == {"u1", "u2"}
    assert set(sig.down_genes) == {"d1", "d2", "d3"}
    assert "null_0" not in sig.genes


def test_build_signature_top_n_limits():
    de = _de_table([f"u{i}" for i in range(10)], [])
    sig = sig_mod.build_signature(de, 0.05, 1.0, top_n=3)
    assert len(sig.up_genes) == 3


def test_direction_agreement_perfect_and_conflict():
    de_a = _de_table(["u1", "u2"], ["d1"])
    de_b = _de_table(["u1", "u2"], ["d1"])
    genes = ["u1", "u2", "d1"]
    assert sig_mod.direction_agreement(de_a, de_b, genes) == 1.0

    de_c = _de_table(["d1"], ["u1", "u2"])  # signs flipped
    assert sig_mod.direction_agreement(de_a, de_c, genes) == 0.0


def test_signature_overlap_counts():
    sa = sig_mod.DiseaseSignature(up_genes=["a", "b"], down_genes=["c"])
    sb = sig_mod.DiseaseSignature(up_genes=["a"], down_genes=["c", "d"])
    ov = sig_mod.signature_overlap(sa, sb)
    assert ov["up_up"] == 1
    assert ov["down_down"] == 1
    assert ov["concordant"] == 2
    assert ov["discordant"] == 0


def test_consensus_requires_min_datasets():
    de1 = _de_table(["u1", "u2"], ["d1"])
    de2 = _de_table(["u1"], ["d1"])       # u2 significant in only one dataset
    consensus = sig_mod.consensus_signature([de1, de2], 0.05, 1.0, min_datasets=2)
    assert "u1" in consensus.up_genes
    assert "d1" in consensus.down_genes
    assert "u2" not in consensus.genes    # not replicated


def test_consensus_drops_direction_conflict():
    de1 = _de_table(["g"], [])            # up in ds1
    de2 = _de_table([], ["g"])            # down in ds2
    consensus = sig_mod.consensus_signature([de1, de2], 0.05, 1.0, min_datasets=1)
    assert "g" not in consensus.genes     # conflicting direction dropped


def test_build_ranked_signature_no_fdr_cutoff():
    # Even with all padj non-significant, ranked signature still returns genes.
    de = pd.DataFrame({
        "log2fc": [3.0, 2.0, -3.0, -2.0, 0.1],
        "pvalue": [1e-6, 1e-4, 1e-6, 1e-4, 0.9],
        "padj":   [0.5, 0.6, 0.5, 0.6, 0.99],  # nothing significant
        "stat":   [5, 4, -5, -4, 0.1],
    }, index=["u1", "u2", "d1", "d2", "n"])
    sig = sig_mod.build_ranked_signature(de, top_n=2, rank_by="signed_logp")
    assert set(sig.up_genes) == {"u1", "u2"}
    assert set(sig.down_genes) == {"d1", "d2"}
    # up and down must be disjoint
    assert not (set(sig.up_genes) & set(sig.down_genes))


def test_rank_correlation_positive():
    de_a = _de_table(["u1", "u2"], ["d1", "d2"])
    de_b = _de_table(["u1", "u2"], ["d1", "d2"])
    r = sig_mod.rank_correlation(de_a, de_b)
    assert r > 0.9
