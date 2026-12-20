"""Conditional paired bootstrap on fixed predictions clustered by amplicon."""

from pathlib import Path
import numpy as np
import pandas as pd


def ap_function(y, score):
    order = np.argsort(-score, kind="stable")
    ends = np.r_[np.flatnonzero(np.diff(score[order])), len(order) - 1]

    def ap(weight):
        w = weight[order]
        tp = np.cumsum(w * y[order])[ends]
        n = np.cumsum(w)[ends]
        return np.dot(np.diff(np.r_[0, tp]), tp / np.maximum(n, 1)) / tp[-1]

    return ap


def run():
    d = pd.read_table("results/ml/cv_predictions.tsv").set_index("hp_id_ml")
    for model in ["E61", "E82"]:
        (path,) = Path("results/ml_v2/oof").glob(model + "*.tsv")
        d[model] = pd.read_table(path).set_index("hp_id_ml").score
    rows = []
    for subset, data in [("all", d), ("short", d[d.length <= 5])]:
        y = (data.noise_tumor >= 0.05).to_numpy()
        groups, ids = pd.factorize(data.amplicon_id)
        rng = np.random.default_rng(2026)
        a, b = [ap_function(y, data[m].to_numpy()) for m in ["E61", "E82"]]
        delta = []
        for _ in range(5000):
            w = np.bincount(rng.integers(len(ids), size=len(ids)), minlength=len(ids))[
                groups
            ]
            if w @ y:
                delta.append(a(w) - b(w))
        ones = np.ones(len(data))
        rows.append(
            [
                subset,
                len(ids),
                len(delta),
                a(ones) - b(ones),
                *np.quantile(delta, [0.025, 0.975]),
            ]
        )
    out = pd.DataFrame(
        rows, columns=["subset", "groups", "valid", "E61_minus_E82", "lower", "upper"]
    )
    print(out)
    out.to_csv("results/final/paired_ap.tsv", sep="\t", index=False)


if __name__ == "__main__":
    run()
