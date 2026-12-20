"""Baseline homopolymer-level noise model (first version): length + LightGBM on the symmetric context.

Kept as a reference point in the ablation (train.py); the new model works separately for each strand.
"""

import lightgbm as lgb
import numpy as np
import pandas as pd

from src.ml.features import CATEGORICAL, FEATURES
from src.shared.common import rel

EPS = 1e-3
UNSTABLE = 0.05  # an "unreliable" homopolymer for panel design: ≥ 5% of reads with a wrong length
SEEDS = (0, 1, 2)
LGB_PARAMS = {
    "n_jobs": 1,
    "n_estimators": 300,
    "learning_rate": 0.03,
    "num_leaves": 6,
    "min_child_samples": 15,
    "subsample": 0.8,
    "subsample_freq": 1,
    "colsample_bytree": 0.8,
    "reg_lambda": 1.0,
    "verbose": -1,
}


def as_model_frame(df: pd.DataFrame) -> pd.DataFrame:
    x = df[FEATURES].copy()
    for c in CATEGORICAL:
        x[c] = pd.Categorical(x[c], categories=[0, 1, 2, 3, 4])
    return x


def build_target(cfg: dict, cat: pd.DataFrame) -> pd.DataFrame:
    main_dir = rel(cfg["outputs"]["main_dir"])
    m = pd.read_csv(main_dir / "hp_metrics.tsv", sep="\t")
    v = pd.read_csv(main_dir / "variants_classified.tsv", sep="\t", low_memory=False)
    real = v[v["class"].isin(["somatic", "germline_het", "germline_hom", "uncertain"])][["sample", "hp_id"]]
    m = m.merge(real.drop_duplicates().assign(real=True), on=["sample", "hp_id"], how="left")
    m = m[m.real.isna() & (m.depth >= cfg["cohort"]["min_depth"])].copy()
    m["frac"] = 1 - m.n_0 / m.depth
    t = m.groupby(["hp_id", "group"]).frac.agg(["median", "size"]).unstack()
    t.columns = [f"{a}_{b}" for a, b in t.columns]
    t = t.rename(columns={"median_tumor": "noise_tumor", "median_blood": "noise_blood",
                          "size_tumor": "n_tumor", "size_blood": "n_blood"}).reset_index()
    return cat[["hp_id"]].merge(t, on="hp_id", how="left")


class HybridNoiseModel:
    """logit(noise) = a + b·length + LightGBM(context) on the residuals."""

    def __init__(self, seed: int = 0):
        self.seed = seed

    def fit(self, df: pd.DataFrame, y: np.ndarray) -> "HybridNoiseModel":
        self.b, self.a = np.polyfit(df.length.to_numpy(float), y, 1)
        self.gbm = lgb.LGBMRegressor(random_state=self.seed, **LGB_PARAMS)
        self.gbm.fit(as_model_frame(df), y - self.linear(df), categorical_feature=CATEGORICAL)
        return self

    def linear(self, df: pd.DataFrame) -> np.ndarray:
        return self.a + self.b * df.length.to_numpy(float)

    def predict(self, df: pd.DataFrame) -> np.ndarray:
        return self.linear(df) + self.gbm.predict(as_model_frame(df))
