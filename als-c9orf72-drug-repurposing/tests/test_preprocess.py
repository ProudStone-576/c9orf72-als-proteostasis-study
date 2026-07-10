import numpy as np
import pandas as pd

from src import preprocess


def _toy():
    return pd.DataFrame(
        {
            "s1": [10, 0, 5, 0],
            "s2": [12, 0, 6, 1],
            "s3": [11, 0, 5, 0],
            "s4": [9, 2, 7, 0],
        },
        index=["g_expr", "g_zero", "g_mid", "g_rare"],
    )


def test_filter_low_expression_drops_zero_gene():
    expr = _toy()
    filt = preprocess.filter_low_expression(expr, min_value=1.0, min_fraction_samples=0.5)
    assert "g_zero" not in filt.index          # never above threshold
    assert "g_expr" in filt.index               # always above threshold
    assert "g_rare" not in filt.index           # above in <50% samples


def test_standardize_genes_zero_mean_unit_var():
    expr = _toy().loc[["g_expr", "g_mid"]]
    z = preprocess.standardize_genes(expr)
    assert np.allclose(z.mean(axis=1), 0.0, atol=1e-9)
    # population std == 1 for non-constant rows
    assert np.allclose(z.std(axis=1, ddof=0), 1.0, atol=1e-9)


def test_standardize_constant_gene_is_zero():
    expr = pd.DataFrame({"s1": [5, 5], "s2": [5, 5]}, index=["c", "c2"])
    z = preprocess.standardize_genes(expr)
    assert np.allclose(z.to_numpy(), 0.0)


def test_align_datasets_shared_genes_only():
    a = pd.DataFrame({"s1": [1, 2, 3]}, index=["g1", "g2", "g3"])
    b = pd.DataFrame({"s1": [4, 5, 6]}, index=["g2", "g3", "g4"])
    aa, bb = preprocess.align_datasets(a, b)
    assert list(aa.index) == list(bb.index)
    assert set(aa.index) == {"g2", "g3"}


def test_log2_transform_monotonic():
    expr = pd.DataFrame({"s1": [0, 1, 3]}, index=["g1", "g2", "g3"])
    out = preprocess.log2_transform(expr, pseudocount=1.0)
    assert out.loc["g1", "s1"] == 0.0
    assert out.loc["g2", "s1"] == 1.0
