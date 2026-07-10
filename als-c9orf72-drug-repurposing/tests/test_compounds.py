import numpy as np

from src import compounds as cmp
from src.signatures import DiseaseSignature


def _disease():
    return DiseaseSignature(
        up_genes=[f"U{i}" for i in range(20)],
        down_genes=[f"D{i}" for i in range(20)],
        scores={**{f"U{i}": 2.0 for i in range(20)}, **{f"D{i}": -2.0 for i in range(20)}},
    )


def _perfect_reverser(disease):
    scores = {g: -2.0 for g in disease.up_genes}
    scores.update({g: 2.0 for g in disease.down_genes})
    return cmp.CompoundSignature("REVERSER", scores, IS_SYNTHETIC=True)


def _aggravator(disease):
    scores = {g: 2.0 for g in disease.up_genes}
    scores.update({g: -2.0 for g in disease.down_genes})
    return cmp.CompoundSignature("AGGRAVATOR", scores, IS_SYNTHETIC=True)


def test_overlap_reversal_perfect():
    d = _disease()
    ov = cmp.overlap_reversal(d, _perfect_reverser(d))
    assert ov["overlap_reversal"] == 1.0
    assert ov["reversing_overlap"] == 40
    assert ov["aggravating_overlap"] == 0


def test_overlap_reversal_aggravator_negative():
    d = _disease()
    ov = cmp.overlap_reversal(d, _aggravator(d))
    assert ov["overlap_reversal"] == -1.0


def test_reversal_score_reverser_beats_aggravator():
    d = _disease()
    r_rev = cmp.reversal_score(d, _perfect_reverser(d), min_overlap=10)
    r_agg = cmp.reversal_score(d, _aggravator(d), min_overlap=10)
    assert r_rev["reversal_score"] > 0.5
    assert r_agg["reversal_score"] < 0.5
    assert r_rev["reversal_score"] > r_agg["reversal_score"]


def test_reversal_score_thin_overlap_shrinks_to_neutral():
    d = _disease()
    # only 2 genes overlap -> confidence 2/10, score pulled toward 0.5
    thin = cmp.CompoundSignature("THIN", {"U0": -2.0, "D0": 2.0}, IS_SYNTHETIC=True)
    r = cmp.reversal_score(d, thin, min_overlap=10)
    assert r["confidence"] == 0.2
    assert abs(r["reversal_score"] - 0.5) < abs(r["reversal_score_raw"] - 0.5)


def test_score_library_ranks_reverser_first():
    d = _disease()
    lib = cmp.make_synthetic_compounds(
        d, gene_universe=[f"G{i}" for i in range(500)],
        n_compounds=20, n_reversing=3, seed=1,
    )
    table = cmp.score_compound_library(d, lib, min_overlap=10)
    # a synthetic reverser should top the ranking
    assert table.iloc[0]["reversal_score"] > 0.5


def test_synthetic_compounds_flagged():
    d = _disease()
    lib = cmp.make_synthetic_compounds(d, [f"G{i}" for i in range(200)], n_compounds=5, n_reversing=1, seed=0)
    assert all(c.IS_SYNTHETIC for c in lib)
