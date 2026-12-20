"""Grouped panel-design benchmarks and a separate pilot-depth experiment."""

import json
from pathlib import Path

import numpy as np
import optuna
import pandas as pd
from catboost import CatBoostRegressor
from scipy.special import expit, logit
from scipy.stats import spearmanr
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import ElasticNet
from sklearn.metrics import (
    auc,
    average_precision_score,
    precision_recall_curve,
    roc_auc_score,
)
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

from src.ml.features import STRAND_CATEGORICAL
from src.ml.train import CONFIGS, StrandNoiseModel, amplicon_folds
from src.shared.common import load_config

OUT = Path(__file__).resolve().parents[2] / "results/ml"
COMPACT = CONFIGS["compact"]
EXTRA = ["entropy", "up_repeat", "dn_repeat", "gc_gap", "up_pair", "dn_pair", "mirror"]
optuna.logging.set_verbosity(optuna.logging.WARNING)


def context(x):
    """Fixed five-base flanks in read direction. Ignore padding when estimating GC."""
    x = x.copy()
    up, dn = [
        x[[f"{side}{i}" for i in range(1, 6)]].to_numpy() for side in ("up", "dn")
    ]
    flanks = np.hstack([up, dn])
    freq = np.stack([(flanks == k).sum(1) for k in range(4)], axis=1)
    freq = freq / np.maximum(freq.sum(1, keepdims=True), 1)
    x["entropy"] = -(freq * np.log2(np.maximum(freq, 1e-12))).sum(1)
    for a, key in [(up, "up"), (dn, "dn")]:
        x[key + "_repeat"] = ((a[:, 1:] == a[:, :-1]) & (a[:, 1:] < 4)).sum(1)
        x[key + "_pair"] = 5 * a[:, 0] + a[:, 1]

    def gc(a):
        return np.isin(a, [1, 2]).sum(1) / np.maximum((a < 4).sum(1), 1)

    x["gc_gap"] = gc(up) - gc(dn)
    x["mirror"] = ((up == dn) & (up < 4)).sum(1)
    return x


def predict(train, test, kind, seed, params=None):
    cols = COMPACT["features"].copy()
    if kind == "depth":
        cols += ["pilot_depth", "pilot_share"]
    if kind in ("cat", "extra", "elastic", "context"):
        cols += EXTRA
    if kind in ("compact", "context", "depth", "tuned", "specialist"):
        model = StrandNoiseModel(cols, "median", seed, params or COMPACT["params"])
        return expit(model.fit(train, None).predict_logit(test))
    y = logit(train.obs_tumor.clip(0.001, 0.999))
    slope, offset = np.polyfit(train.length, y, 1)
    residual = y - (slope * train.length + offset)
    cats = [c for c in cols if c in STRAND_CATEGORICAL or c.endswith("_pair")]
    a, b = train[cols], test[cols]
    if kind == "cat":
        model = CatBoostRegressor(
            iterations=160,
            depth=4,
            learning_rate=0.04,
            random_seed=seed,
            cat_features=cats,
            thread_count=1,
            allow_writing_files=False,
            verbose=False,
        )
    else:
        a = pd.get_dummies(a, columns=cats, dtype=float)
        b = pd.get_dummies(b, columns=cats, dtype=float).reindex(
            columns=a.columns, fill_value=0
        )
        if kind == "extra":
            model = ExtraTreesRegressor(
                n_estimators=100, min_samples_leaf=8, random_state=seed, n_jobs=1
            )
        else:
            scale = StandardScaler().fit(a)
            a, b = scale.transform(a), scale.transform(b)
            model = ElasticNet(alpha=0.07, l1_ratio=0.2, max_iter=5000)
    model.fit(a, residual)
    return expit(model.predict(b) + slope * test.length.to_numpy() + offset)


def inner_search(train, seed):
    """Select tree complexity and a CatBoost blend using inner OOF predictions only."""
    folds = list(
        GroupKFold(3, shuffle=True, random_state=seed).split(
            train, groups=train.amplicon_id
        )
    )
    cat = np.zeros(len(train))
    for a, b in folds:
        cat[b] = predict(train.iloc[a], train.iloc[b], "cat", seed)

    def score(trial):
        params = {
            "num_leaves": trial.suggest_int("num_leaves", 3, 8),
            "min_child_samples": trial.suggest_int("min_child_samples", 15, 60),
            "n_estimators": trial.suggest_int("n_estimators", 100, 350, step=50),
        }
        blend = trial.suggest_float("cat_weight", 0, 1, step=0.25)
        pred = np.zeros(len(train))
        for a, b in folds:
            pred[b] = predict(train.iloc[a], train.iloc[b], "tuned", seed, params)
        return spearmanr(pred * (1 - blend) + blend * cat, train.obs_tumor).statistic

    study = optuna.create_study(
        direction="maximize",
        sampler=optuna.samplers.TPESampler(seed=seed, n_startup_trials=4),
    )
    study.optimize(score, n_trials=8)
    best = study.best_params.copy()
    return best.pop("cat_weight"), best


def nested(units, all_amps):
    rows = []
    for seed in range(3):
        folds = units.amplicon_id.map(amplicon_folds(all_amps, seed))
        for k in range(5):
            train = units[folds != k].dropna(subset=["obs_tumor"])
            test = units[folds == k]
            if set(train.amplicon_id) & set(test.amplicon_id):
                raise ValueError("Amplicon leakage")
            weight, params = inner_search(train, seed * 5 + k)
            predictions = {
                name: predict(train, test, name, seed)
                for name in ["compact", "context", "cat", "extra", "elastic"]
            }
            predictions["tuned"] = predict(train, test, "tuned", seed, params)
            predictions["ensemble"] = (
                weight * predictions["cat"] + (1 - weight) * predictions["tuned"]
            )
            specialized = predictions["compact"].copy()
            mask = test.length.eq(3)
            # The offset is constant within a single length.
            if mask.any():
                m = StrandNoiseModel(
                    COMPACT["features"], "median", seed, COMPACT["params"]
                )
                from lightgbm import LGBMRegressor

                from src.ml.train import MEDIAN_PARAMS, frame

                three = train[train.length == 3]
                reg = LGBMRegressor(
                    **(MEDIAN_PARAMS | m.params), random_state=seed, n_jobs=1
                )
                reg.fit(
                    frame(three, m.features),
                    logit(three.obs_tumor.clip(0.001, 0.999)),
                    categorical_feature=m.cat,
                )
                specialized[mask] = expit(reg.predict(frame(test[mask], m.features)))
            predictions["three_mer"] = specialized
            for name, p in predictions.items():
                rows.append(
                    test[
                        ["hp_id", "strand", "amplicon_id", "length", "obs_tumor"]
                    ].assign(
                        model=name,
                        seed=seed,
                        fold=k,
                        pred=p,
                        cat_weight=weight if name == "ensemble" else np.nan,
                    )
                )
            print("Completed outer split", seed, k, flush=True)
    return pd.concat(rows, ignore_index=True)


def pilot(units):
    """Use disjoint tumor samples for pilot depth and response. No cohort-wide label filters."""
    reads = pd.read_table(OUT.parent / "alignment" / "hp_metrics_ml.tsv")
    reads = reads[reads.group == "tumor"]
    names = np.random.default_rng(42).permutation(sorted(reads["sample"].unique()))
    pilot = reads[reads["sample"].isin(names[: len(names) // 2])]
    target = reads[~reads["sample"].isin(pilot["sample"])]
    if set(pilot["sample"]) & set(target["sample"]):
        raise ValueError("Pilot samples leaked into target")
    parts = []
    for strand in ("fwd", "rev"):
        depth = "depth_" + strand
        d = pilot.groupby("hp_id")[depth].median()
        share = (
            (pilot[depth] / (pilot.depth.replace(0, np.nan)))
            .groupby(pilot.hp_id)
            .median()
        )
        usable = target[target[depth] >= 20]
        rate = (1 - usable["n_0_" + strand] / usable[depth]).groupby(usable.hp_id)
        x = units[units.strand == strand].copy()
        x["pilot_depth"] = x.hp_id.map(d)
        x["pilot_share"] = x.hp_id.map(share)
        x["obs_tumor"] = x.hp_id.map(rate.median().where(rate.size() >= 10))
        parts.append(x.dropna(subset=["pilot_depth", "pilot_share", "obs_tumor"]))
    x = pd.concat(parts)
    rows = []
    for seed in range(3):
        fold = x.amplicon_id.map(amplicon_folds(units.amplicon_id, seed))
        for kind in ("compact", "depth"):
            pred = np.full(len(x), np.nan)
            for k in range(5):
                pred[fold == k] = predict(x[fold != k], x[fold == k], kind, seed)
            rows.append(
                {
                    "seed": seed,
                    "model": kind,
                    "units": len(x),
                    "rho": spearmanr(pred, x.obs_tumor).statistic,
                    "mae": np.mean(abs(pred - x.obs_tumor)),
                    "pilot_n": pilot["sample"].nunique(),
                    "target_n": target["sample"].nunique(),
                }
            )
    model = StrandNoiseModel(
        COMPACT["features"] + ["pilot_depth", "pilot_share"],
        "median",
        0,
        COMPACT["params"],
    ).fit(x, None)
    folder = OUT / "pilot"
    folder.mkdir(exist_ok=True)
    model.gbm.booster_.save_model(str(folder / "noise_model.txt"))
    meta = {
        "intercept": model.a,
        "slope_per_bp": model.b,
        "features": model.features,
        "model": "depth",
        **{k: json.loads((OUT / "model_meta.json").read_text())[k] for k in ("flow_order", "min_length")},
    }
    (folder / "model_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    x[["chrom", "start", "end", "strand", "pilot_depth", "pilot_share"]].to_csv(
        folder / "depths.tsv", sep="\t", index=False
    )
    return pd.DataFrame(rows)


def summarize(oof, truth):
    records = []
    curves = []
    for (model, seed), s in oof.groupby(["model", "seed"]):
        paired = truth.join(
            s.groupby("hp_id").pred.mean(), on="hp_id_ml", validate="1:1"
        )
        if paired.pred.isna().any():
            raise ValueError("Incomplete held-out predictions")
        short = paired[paired.length <= 5]
        y = short.noise_tumor >= 0.05
        v = s[s.hp_id.isin(truth.hp_id_ml)].dropna(subset=["obs_tumor"])
        f = v[v.length == 3]
        precision, recall, _ = precision_recall_curve(y, short.pred)
        records.append(
            {
                "pr_auc": auc(recall, precision),
                "model": model,
                "seed": seed,
                "n": len(paired),
                "strand_rho": spearmanr(v.pred, v.obs_tumor).statistic,
                "strand_3mer": spearmanr(f.pred, f.obs_tumor).statistic,
                "mae": abs(paired.pred - paired.noise_tumor).mean(),
                "auroc": roc_auc_score(y, short.pred),
                "average_precision": average_precision_score(y, short.pred),
            }
        )
        curves.append(
            paired[["hp_id_ml", "noise_tumor", "pred"]].assign(model=model, seed=seed)
        )
    avg = (
        pd.concat(curves)
        .groupby(["model", "hp_id_ml"])[["pred", "noise_tumor"]]
        .mean()
        .reset_index()
    )
    avg["bin"] = pd.cut(
        avg.pred, [0, 0.01, 0.02, 0.05, 0.10, 0.20, 0.50, 1], include_lowest=True
    )
    curve = (
        avg.groupby(["model", "bin"], observed=True)
        .agg(
            n=("pred", "size"),
            predicted=("pred", "mean"),
            observed=("noise_tumor", "mean"),
        )
        .reset_index()
    )
    return pd.DataFrame(records), curve


def bootstrap(panel, repeats=500):
    """Cluster resampling of fixed OOF predictions. No refitting inside the interval."""
    rng = np.random.default_rng(584)
    groups = list(panel.groupby("amplicon_id").indices.values())
    rows = []
    for _ in range(repeats):
        f = panel.iloc[
            np.concatenate(
                [groups[k] for k in rng.integers(len(groups), size=len(groups))]
            )
        ]
        h = f[f.length <= 5]
        y = h.noise_tumor >= 0.05
        if y.nunique() < 2:
            continue
        for name in ["compact", "ensemble", "tuned"]:
            precision, recall, _ = precision_recall_curve(y, h[name])
            rows.append(
                {
                    "model": name,
                    "pr_auc": auc(recall, precision),
                    "mae": abs(f.noise_tumor - f[name]).mean(),
                    "auroc": roc_auc_score(y, h[name]),
                    "average_precision": average_precision_score(y, h[name]),
                }
            )
    return (
        pd.DataFrame(rows)
        .groupby("model")
        .quantile([0.025, 0.975])
        .rename_axis(["model", "quantile"])
        .reset_index()
    )


if __name__ == "__main__":
    features = pd.read_table(OUT / "strand_features.tsv")
    x = context(features[features.length >= load_config()["homopolymers"]["min_length"]])
    truth = pd.read_table(OUT / "cv_predictions.tsv")[
        ["hp_id_ml", "length", "noise_tumor"]
    ]
    oof = nested(x, features.amplicon_id)
    results, curve = summarize(oof, truth)
    oof[oof.model == "ensemble"][
        ["seed", "fold", "cat_weight"]
    ].drop_duplicates().to_csv(OUT / "inner_weights.tsv", sep="\t", index=False)
    pred = oof.groupby(["model", "hp_id"]).pred.mean().unstack("model")
    panel = truth.join(pred, on="hp_id_ml").join(
        x.groupby("hp_id").amplicon_id.first(), on="hp_id_ml"
    )
    panel.to_csv(OUT / "nested_predictions.tsv", sep="\t", index=False)
    bootstrap(panel).to_csv(OUT / "metric_intervals.tsv", sep="\t", index=False)
    results.to_csv(OUT / "nested_metrics.tsv", sep="\t", index=False)
    curve.to_csv(OUT / "calibration.tsv", sep="\t", index=False)
    pilot(x[x.hp_id.isin(truth.hp_id_ml)]).to_csv(
        OUT / "pilot_depth.tsv", sep="\t", index=False
    )
