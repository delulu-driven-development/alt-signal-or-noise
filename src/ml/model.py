"""Feature ordering and categorical encoding shared by training and inference."""

import pandas as pd

from src.ml.features import STRAND_CATEGORICAL


def frame(df: pd.DataFrame, features: list[str]) -> pd.DataFrame:
    x = df[features].copy()
    for c in features:
        if c in STRAND_CATEGORICAL:
            x[c] = pd.Categorical(x[c], categories=[0, 1, 2, 3, 4])
    return x
