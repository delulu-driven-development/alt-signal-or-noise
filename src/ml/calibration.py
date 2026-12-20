"""Calibrate panel-level noise predictions with nested, amplicon-grouped validation.

    python -m src.ml.calibration

The compact model is trained on per-strand medians, but risk classes are read from the
locus-level noise (the tumor-cohort median of all wrong-length reads). The mean of the two
strand predictions can underestimate it,
so "reliable" runs can exceed the 2% threshold.

Validation: for every repeat (seeds 0–2) and outer fold (whole amplicons held out), an inner
amplicon-grouped CV inside the training part gives out-of-fold predictions; each calibrator is
fitted on those only and then applied to the untouched outer fold.

  none          raw mean of the two strand predictions
  linear        obs = a + b · pred
  logit_linear  logit(obs) = a + b · logit(pred)
  isotonic      monotone step function (pred → obs)

Metrics on outer folds: MAE, expected calibration error (ECE, bins 0–1–2–5–10–20–50–100%),
Spearman, and the false-safe rate at 2% and 5%: among loci predicted below the threshold,
the share whose observed noise is at or above it.

Outputs (results/ml/): calibration_metrics.tsv, calibration_check.tsv, calibrator.json,
results/figures/ml/ml_calibration.png.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit, logit
from scipy.stats import spearmanr
from sklearn.isotonic import IsotonicRegression

from src.ml.baseline import EPS, SEEDS
from src.shared.common import min_hp_length
from src.ml.train import CONFIGS, StrandNoiseModel, amplicon_folds
from src.shared.common import load_config

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ml"
C = CONFIGS["compact"]
METHODS = ["none", "linear", "logit_linear", "isotonic"]
BINS = [0, 0.01, 0.02, 0.05, 0.10, 0.20, 0.50, 1.0]
THRESHOLDS = (0.02, 0.05)


def fit_calibrator(method, pred, obs):
    pred, obs = np.asarray(pred, float), np.asarray(obs, float)
    if method == "none":
        return {"method": "none"}
    if method == "linear":
        b, a = np.polyfit(pred, obs, 1)
        return {"method": method, "a": a, "b": b}
    if method == "logit_linear":
        b, a = np.polyfit(logit(np.clip(pred, EPS, 1 - EPS)), logit(np.clip(obs, EPS, 1 - EPS)), 1)
        return {"method": method, "a": a, "b": b}
    iso = IsotonicRegression(y_min=EPS, y_max=1 - EPS, out_of_bounds="clip").fit(pred, obs)
    return {"method": method, "x": iso.X_thresholds_.tolist(), "y": iso.y_thresholds_.tolist()}


def apply_calibrator(params, pred):
    pred = np.asarray(pred, float)
    m = params["method"]
    if m == "none":
        out = pred
    elif m == "linear":
        out = params["a"] + params["b"] * pred
    elif m == "logit_linear":
        out = expit(params["a"] + params["b"] * logit(np.clip(pred, EPS, 1 - EPS)))
    else:
        out = np.interp(pred, params["x"], params["y"])
    return np.clip(out, EPS, 1 - EPS)


def locus_predictions(train, test, seed):
    model = StrandNoiseModel(C["features"], C["loss"], seed, C.get("params")).fit(
        train[train["length"] >= C["min_len"]], None
    )
    p = test.assign(pred=expit(model.predict_logit(test)))
    return p.groupby("hp_id").pred.mean()


def nested(units, truth):
    obs = truth.set_index("hp_id_ml").noise_tumor
    rows = []
    for seed in SEEDS:
        outer = units.amplicon_id.map(amplicon_folds(units.amplicon_id, seed)).to_numpy()
        for k in range(5):
            train, test = units[outer != k], units[outer == k]
            inner = train.amplicon_id.map(amplicon_folds(train.amplicon_id, seed + 100)).to_numpy()
            parts = [
                locus_predictions(train[inner != j], train[inner == j], seed) for j in range(5)
            ]
            inner_pred = pd.concat(parts)
            inner_pred = inner_pred[inner_pred.index.isin(obs.index)]
            cal = {m: fit_calibrator(m, inner_pred, obs[inner_pred.index]) for m in METHODS}
            outer_pred = locus_predictions(train, test, seed)
            outer_pred = outer_pred[outer_pred.index.isin(obs.index)]
            for m in METHODS:
                rows.append(pd.DataFrame({
                    "seed": seed, "fold": k, "method": m, "hp_id_ml": outer_pred.index,
                    "pred": apply_calibrator(cal[m], outer_pred.to_numpy()),
                    "obs": obs[outer_pred.index].to_numpy(),
                }))
    return pd.concat(rows, ignore_index=True)


def score(d):
    b = pd.cut(d.pred, BINS, include_lowest=True)
    g = d.groupby(b, observed=True)
    ece = (g.size() * (g.pred.mean() - g.obs.mean()).abs()).sum() / len(d)
    out = {"mae": (d.pred - d.obs).abs().mean(), "ece": ece, "spearman": spearmanr(d.pred, d.obs).statistic}
    for t in THRESHOLDS:
        safe = d.pred < t
        out[f"false_safe_{int(t * 100)}pct"] = (d.obs[safe] >= t).mean() if safe.any() else np.nan
        out[f"predicted_safe_{int(t * 100)}pct"] = safe.mean()
        out[f"missed_unstable_{int(t * 100)}pct"] = (d.pred[d.obs >= t] < t).mean()
    return pd.Series(out)


def figure(check, chosen):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6.4, 6), layout="constrained")
    lo = 3e-3
    ax.plot([lo, 1], [lo, 1], ls="--", color="#c3c2b7", lw=1)
    for method, color, label in (("none", "#c3c2b7", "uncalibrated"), (chosen, "#2a78d6", f"calibrated ({chosen})")):
        c = check[check.method == method]
        ax.plot(c.predicted, c.observed, marker="o", color=color, label=label, lw=2)
        for r in c.itertuples():
            ax.annotate(str(r.n), (r.predicted, r.observed), xytext=(5, -10), textcoords="offset points",
                        fontsize=7.5, color="#52514e")
    for t in THRESHOLDS:
        ax.axvline(t, color="#e1e0d9", lw=1)
    ax.set(xscale="log", yscale="log", xlim=(lo, 1), ylim=(lo, 1), xlabel="Predicted locus noise (outer folds)",
           ylabel="Observed locus noise (tumor median)")
    ax.set_title("Calibration of the panel-design noise model", loc="left", fontweight="bold")
    ax.legend(loc="upper left", frameon=False)
    folder = ROOT / "results/figures/ml"
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / "ml_calibration.png", dpi=170)
    plt.close(fig)


def main():
    units = pd.read_table(OUT / "strand_features.tsv")
    units = units[units["length"] >= min_hp_length()].reset_index(drop=True)
    truth = pd.read_table(OUT / "cv_predictions.tsv")[["hp_id_ml", "noise_tumor", "pred_final"]]
    d = nested(units, truth)
    per_seed = d.groupby(["method", "seed"]).apply(score, include_groups=False).reset_index()
    metrics = per_seed.groupby("method").mean(numeric_only=True).drop(columns="seed").reset_index()
    metrics = metrics.set_index("method").loc[METHODS].reset_index()
    chosen = metrics.sort_values(["ece", "mae"]).method.iloc[0]
    metrics["chosen"] = metrics.method.eq(chosen)
    metrics.to_csv(OUT / "calibration_metrics.tsv", sep="\t", index=False)

    avg = d.groupby(["method", "hp_id_ml"])[["pred", "obs"]].mean().reset_index()
    check = (
        avg.assign(bin=pd.cut(avg.pred, BINS, include_lowest=True))
        .groupby(["method", "bin"], observed=True)
        .agg(n=("pred", "size"), predicted=("pred", "mean"), observed=("obs", "mean"))
        .reset_index()
    )
    check.to_csv(OUT / "calibration_check.tsv", sep="\t", index=False)

    # Final calibrator: fitted on the out-of-fold predictions of the whole panel.
    params = fit_calibrator(chosen, truth.pred_final, truth.noise_tumor)
    params["fitted_on"] = "out-of-fold locus predictions (cv_predictions.tsv, seeds 0-2)"
    (OUT / "calibrator.json").write_text(json.dumps(params, indent=2) + "\n")
    figure(check, chosen)
    print(metrics.round(4).to_string(index=False))
    print(f"Chosen calibrator: {chosen}")


if __name__ == "__main__":
    main()
