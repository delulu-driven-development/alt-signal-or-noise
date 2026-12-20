"""Regression checks on the public interface of the strand model."""

import numpy as np
import pandas as pd
import pytest

from src.ml.baseline import build_target
from src.ml.predict import NoiseModel, risk
from src.ml.train import CONFIGS, amplicon_folds, grouped_oof
from src.shared.common import load_catalog, load_config, rel

ML = rel("results/ml")


def test_groups_and_training_isolation(monkeypatch):
    units = pd.read_table(ML / "strand_features.tsv")
    folds = amplicon_folds(units.amplicon_id, 0)
    assert set(folds.values()) == set(range(5))
    assert units.groupby("hp_id").amplicon_id.nunique().eq(1).all()
    assert folds == amplicon_folds(units.amplicon_id.iloc[::-1], 0)

    # Check actual fit/predict partitions, including per-observation training rows.
    class Spy:
        def __init__(self, *args):
            pass

        def fit(self, train, obs):
            self.amps = set(train.amplicon_id)
            assert set(obs.hp_id) <= set(train.hp_id)
            return self

        def predict_logit(self, test):
            assert self.amps.isdisjoint(test.amplicon_id)
            return np.zeros(len(test))

    monkeypatch.setattr("src.ml.train.StrandNoiseModel", Spy)
    obs = units[["hp_id"]].assign(group="tumor")
    pred = grouped_oof(units, obs, CONFIGS["compact"], seeds=[0])
    assert len(pred) == len(units)
    assert pred.pred.eq(0.5).all()


def test_predictions_and_features():
    model = NoiseModel.load()
    assert model.meta["features"] == CONFIGS["compact"]["features"]
    assert not set(model.meta["features"]) & {
        "obs_tumor",
        "obs_blood",
        "n_blood",
        "n_tumor",
        "hp_id",
        "amplicon_id",
    }
    cv = pd.read_table(ML / "cv_predictions.tsv")
    cfg = load_config()
    catalog = load_catalog(cfg)
    target = build_target(cfg, catalog)
    assert len(catalog) == 1393
    assert cv.hp_id.is_unique
    assert set(cv.hp_id) == set(target.loc[target.noise_tumor.notna(), "hp_id"])
    assert set(catalog.hp_id) - set(cv.hp_id) == {"PDGFRA_chr4_55141051_C3"}
    np.testing.assert_allclose(cv.pred_final, (cv.pred_fwd + cv.pred_rev) / 2)
    assert cv.pred_final.between(0, 1).all()
    stability = pd.read_table(ML / "split_stability.tsv")
    assert set(stability.seed).isdisjoint(model.meta["cv_seeds"])
    assert stability.groupby("seed").model.nunique().eq(2).all()


def test_saved_model_reproduces_panel():
    model = NoiseModel.load()
    features = pd.read_table(ML / "strand_features.tsv")
    actual = model.summarize(
        model.predict_strands(features[features.length >= 3]),
        ["chrom", "start", "end", "amplicon_id"],
    )
    expected = pd.read_table(ML / "panel_predictions.tsv")
    assert len(actual) == len(expected) == 1393
    for col in ["pred_fwd", "pred_rev", "pred_noise_raw", "pred_noise"]:
        np.testing.assert_allclose(
            actual[col], expected.sort_values(["chrom", "start"])[col]
        )
    with pytest.raises(ValueError, match="feature order"):
        NoiseModel(
            model.booster, dict(model.meta, features=model.meta["features"][::-1])
        )


def test_screening_boundaries():
    assert [risk(x) for x in (0, 0.02, 0.05, 0.15)] == [
        "Low predicted risk",
        "Moderate predicted risk",
        "High predicted risk",
        "Very high predicted risk",
    ]
    assert NoiseModel.load().predict_sequence("ACGTACGT").empty


def test_review_budget_invariant_to_order_of_ties():
    from src.ml.short_runs import budget
    import numpy as np
    for truth in [[1, 0, 1, 0], [0, 1, 1, 0]]:
        np.testing.assert_allclose(budget([5, 5, 4, 3], truth), [.5, 1, 2, 2])


def test_short_run_review():
    from src.ml.short_runs import ML
    from sklearn.metrics import average_precision_score
    import pandas as pd
    import pytest
    short = pd.read_table(ML / "short_oof.tsv")
    assert short.hp_id.is_unique and short.length.between(3, 5).all()
    assert short.positive.eq(short.noise_tumor.ge(.05)).all()
    scores = pd.read_table(ML / "short_metrics.tsv").query("scope == 'short'")
    for row in scores.itertuples():
        assert row.AP == pytest.approx(average_precision_score(short.positive, short[row.model]))
        assert 0 <= row.top40 <= row.top100 <= row.top200 <= row.positives
