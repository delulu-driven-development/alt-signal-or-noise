"""E78: inner out-of-fold scores and independent outer predictions."""

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from src.ml_v2.protocol import get_amplicon_folds


def stack_fold(groups, target, outer, predict, seed, inner_count=3):
    """Only outer training groups may contribute labels to fitting or weighting."""
    train = ~outer
    if set(groups[train]) & set(groups[outer]):
        raise ValueError("Outer amplicon overlap")
    inner = np.full(len(groups), -1)
    inner[train] = get_amplicon_folds(groups[train], seed, inner_count)
    matrix = np.full((len(groups), 5), np.nan)
    for i in range(inner_count):
        hold = inner == i
        fit = train & ~hold
        if not hold.any() or set(groups[fit]) & set(groups[hold]):
            raise ValueError("Invalid inner amplicon split")
        matrix[hold] = predict(fit, hold, seed * 10 + i)
    x, y = matrix[train], target[train]
    if not np.isfinite(x).all():
        raise ValueError("Incomplete inner predictions")

    def objective(w):
        return np.mean((x @ w - y) ** 2) + 0.01 * np.sum((w - 0.2) ** 2)

    result = minimize(
        objective,
        np.full(5, 0.2),
        method="SLSQP",
        bounds=[(0, 1)] * 5,
        constraints={"type": "eq", "fun": lambda w: w.sum() - 1},
    )
    if not result.success:
        raise ValueError(result.message)
    return expit(predict(train, outer, seed) @ result.x), result.x
