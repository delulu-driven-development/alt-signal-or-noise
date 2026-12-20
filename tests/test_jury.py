import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from src.paired_ap import ap_function
from src.ml_v2.protocol import SEEDS, get_amplicon_folds
from src.jury import read


def test_missing_coverage_is_not_stable():
    d = read("final/locus_master")
    for c in ["cons", "cons_or_pot", "med5"]:
        assert d[c].isna().equals(d.primary_rank.isna())
    assert d.unstable_ml.isna().equals(d.noise_tumor.isna())


def test_cluster_bootstrap_ties_and_missing_groups():
    y = np.array([1, 0, 1, 0])
    score = np.array([1., 1., 2., 3.])
    w = np.array([2, 1, 2, 0])
    assert np.isclose(ap_function(y, score)(w), average_precision_score(y, score, sample_weight=w))


def test_amplicon_isolation():
    d = read("ml/cv_predictions")
    assert d.hp_id_ml.is_unique and d.amplicon_id.notna().all()
    for seed in SEEDS:
        fold = pd.Series(get_amplicon_folds(d.amplicon_id, seed))
        assert fold.nunique() == 5
        assert fold.groupby(d.amplicon_id).nunique().max() == 1
