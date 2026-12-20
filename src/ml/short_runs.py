"""Exploratory short-run risk ranking. Scores are not calibrated probabilities."""
import numpy as np
import pandas as pd
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.metrics import average_precision_score

from src.ml.train import amplicon_folds
from src.shared.inputs import root

ML = root / "results/ml"


def budget(score, truth):
    """Expected cumulative hits with uniform ordering within ties."""
    d = pd.DataFrame({"score": np.asarray(score), "hit": np.asarray(truth)})
    if d.isna().any().any():
        raise ValueError("All loci need a score and outcome")
    g = d.groupby("score", sort=True).hit.agg(["mean", "size"]).iloc[::-1]
    return np.repeat(g["mean"].to_numpy(), g["size"].to_numpy()).cumsum()


def residual_score(train, test, features, seed):
    # Fold-local prior for length and GC vs AT. Shrink small groups by 10 pseudo-loci.
    y = train.noise_tumor.ge(.05).astype(float)
    g = y.groupby(train.group).agg(["sum", "size"])
    prior = (g["sum"] + 10*y.mean()) / (g["size"] + 10)
    baseline = train.group.map(prior)
    model = ExtraTreesRegressor(n_estimators=200, min_samples_leaf=6,
                                max_features=.6, random_state=seed, n_jobs=2)
    model.fit(train[features], y - baseline)
    return test.group.map(prior).fillna(y.mean()) + model.predict(test[features])


def main():
    cv = pd.read_table(ML / "cv_predictions.tsv")
    strands = pd.read_table(ML / "strand_features.tsv")
    features = "length is_gc gc_10 gc_25 up_run2 dn_run2 up_hp_dist up_hp_len dn_hp_dist dn_hp_len amp_len amp_gc pos_in_read dist_to_read_end".split()
    feat = strands.query("strand == 'fwd'").set_index("hp_id")[features].copy()
    # Both flanks, categorical rather than ordered bases.
    for side in ["up", "dn"]:
        for i in range(1, 4):
            col = side + str(i)
            bases = strands.query("strand == 'fwd'").set_index("hp_id")[col]
            feat = feat.join(pd.get_dummies(bases, prefix=col, dtype=int))
    d = cv[cv.length.between(3, 5)].join(feat.drop(columns="length"), on="hp_id_ml", validate="1:1")
    d["group"] = 2*d.length + d.is_gc
    pred = []
    for seed in range(3):
        folds = d.amplicon_id.map(amplicon_folds(strands.amplicon_id, seed))
        score = pd.Series(np.nan, index=d.index)
        for k in range(5):
            test = folds.eq(k)
            score.loc[test] = residual_score(d[~test], d[test], list(feat), seed)
        pred.append(score)
    d["residual"] = pd.concat(pred, axis=1).mean(axis=1, skipna=False)
    d["positive"] = d.noise_tumor >= .05
    d["miss"] = d.noise_tumor - d.pred_compact
    d.sort_values("miss", ascending=False)[["hp_id", "amplicon_id", "length", "noise_tumor",
        "pred_compact", "pred_hp_level", "residual", "positive"]].to_csv(ML / "short_oof.tsv", sep="\t", index=False)
    rows, curves = [], []
    for name, data in [("short", d), ("all", cv)]:
        y = data.noise_tumor.ge(.05)
        for col in ["length", "pred_hp_level", "pred_compact"] + (["residual"] if name == "short" else []):
            hits = budget(data[col], y)
            rows.append([name, col, len(y), y.sum(), average_precision_score(y, data[col]),
                         hits[39], hits[99], hits[199], hits[99]/y.sum()])
            curves.append(pd.DataFrame(dict(scope=name, model=col, budget=np.arange(1,len(y)+1), hits=hits)))
    pd.DataFrame(rows, columns="scope model n positives AP top40 top100 top200 recall100".split()).to_csv(
        ML / "short_metrics.tsv", sep="\t", index=False)
    pd.concat(curves).to_csv(ML / "budget.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
