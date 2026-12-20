"""Descriptive tail areas for paired bootstrap contrasts."""
import numpy as np


def sign_tail(draws):
    """Two-sided sign tail, ties conservative, with finite-simulation correction.

    This describes conditional bootstrap uncertainty, not a calibrated null test.
    """
    x = np.asarray(draws, dtype=float)
    if x.ndim != 1 or not x.size or not np.isfinite(x).all():
        raise ValueError("Expected finite one-dimensional bootstrap contrasts")
    smaller = min(np.count_nonzero(x <= 0), np.count_nonzero(x >= 0))
    return min(1.0, 2 * (1 + smaller) / (1 + x.size))
