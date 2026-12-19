"""Export the bonus plots from aggregate model results."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import PercentFormatter
from scipy.stats import spearmanr

from src.shared.figures import blue as BLUE
from src.shared.figures import ink as INK
from src.shared.figures import orange as ORANGE
from src.shared.figures import style

ROOT = Path(__file__).resolve().parents[2]
SURFACE, INK_2, AXIS, GRID, NEUTRAL = (
    "white",
    "#40566b",
    "#96a7b6",
    "#e1e9ef",
    "#c5d3de",
)


def subtitle(ax, text):
    ax.text(0, 1.01, text, transform=ax.transAxes, fontsize=9, color=INK_2, va="bottom")


def pct_auto(ax, axis="y"):
    (ax.yaxis if axis == "y" else ax.xaxis).set_major_formatter(
        PercentFormatter(1, decimals=1)
    )


def ml_style():
    style()
    plt.rcParams.update(
        {
            "axes.titlepad": 26,
            "axes.titlesize": 12,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
        }
    )


# --- ML ------------------------------------------------------------------------
ML = ROOT / "results" / "ml"
MODEL_NAMES = {
    "compact": "Compact strand model",
    "hp_level": "v1: homopolymer level, symmetric context",
    "strand_bases": "Per strand, read-direction bases",
    "+position": "  + position in read",
    "+flows": "  + simulated Ion flows",
    "+short_runs": "  + 2–3 bp runs in training",
    "binomial": "  per-observation binomial loss",
    "binomial+blood": "  + blood cohort",
}
FEATURE_NAMES = {
    "base": "run base (read direction)",
    "length": "run length",
    "is_gc": "run is G/C",
    "up_hp_dist": "distance to previous run ≥ 3",
    "up_hp_len": "length of previous run",
    "dn_hp_dist": "distance to next run ≥ 3",
    "dn_hp_len": "length of next run",
    "gc_10": "GC ±10 bp",
    "gc_25": "GC ±25 bp",
    "amp_gc": "amplicon GC",
    "amp_len": "amplicon length",
    "up_run2": "2 equal bases before",
    "dn_run2": "2 equal bases after",
    "pos_in_read": "distance from read start",
    "dist_to_read_end": "distance to read end",
    "flow_index": "flow number",
    "flow_gap_before": "empty flows before",
    "flow_gap_after": "empty flows after",
    **{f"up{i}": f"base {i} before run" for i in range(1, 6)},
    **{f"dn{i}": f"base {i} after run" for i in range(1, 6)},
}
CATEGORICAL_FEATURES = {
    "base",
    *(f"up{i}" for i in range(1, 6)),
    *(f"dn{i}" for i in range(1, 6)),
}


def load_ml() -> dict[str, pd.DataFrame]:
    data = {
        "metrics": pd.read_csv(ML / "cv_metrics.tsv", sep="\t"),
        "cv": pd.read_csv(ML / "cv_predictions.tsv", sep="\t"),
        "importance": pd.read_csv(ML / "feature_importance.tsv", sep="\t"),
        "shap": pd.read_csv(ML / "shap_values.tsv", sep="\t"),
        "features": pd.read_csv(ML / "strand_features.tsv", sep="\t"),
        "meta": json.loads((ML / "model_meta.json").read_text()),
    }

    feats, cv = data["features"], data["cv"]
    # Suppress sparse strand medians in displays while keeping the original benchmark.
    for strand in ("fwd", "rev"):
        counts = feats.loc[feats.strand == strand].set_index("hp_id").n_tumor
        cv.loc[cv.hp_id_ml.map(counts).fillna(0) < 10, "obs_" + strand] = np.nan
    return data


def fig_ml_models(met: pd.DataFrame, final: str) -> plt.Figure:
    panels = [
        ("spearman_strand_4mer", "Per-strand noise,\nwithin 4-mers (ρ)"),
        ("spearman_4mer", "Homopolymer noise,\nwithin 4-mers (ρ)"),
        ("auroc_unstable_4_5", "AUROC: noise ≥ 5%\namong 4–5-mers"),
        ("spearman_blood", "Rank correlation with\nblood run (transfer)"),
    ]
    met = met.set_index("model").loc[[m for m in MODEL_NAMES if m in set(met.model)]]
    fig, axes = plt.subplots(1, 4, figsize=(14, 4.6), sharey=True)
    y = np.arange(len(met))[::-1]
    for ax, (col, title) in zip(axes, panels):
        colors = [BLUE if m == final else NEUTRAL for m in met.index]
        ax.barh(
            y,
            met[col],
            xerr=met[f"{col}_sd"],
            height=0.62,
            color=colors,
            edgecolor=SURFACE,
            linewidth=2,
            error_kw={"elinewidth": 1, "ecolor": INK_2, "capsize": 0},
        )
        for yi, v, sd in zip(y, met[col], met[f"{col}_sd"]):
            ax.text(
                max(v, 0) + sd + 0.02,
                yi,
                f"{v:.2f}",
                va="center",
                fontsize=8.5,
                color=INK_2,
            )
        ax.set_title(title, fontsize=10)
        lo = 0.5 if col.startswith("auroc") else 0
        ax.set_xlim(
            min(lo, met[col].min() - 0.05),
            1.0 if lo else max(0.75, met[col].max() + 0.15),
        )
        ax.axvline(lo, color=AXIS, lw=1)
        ax.grid(axis="y", visible=False)
    axes[0].set_yticks(y, [MODEL_NAMES[m] for m in met.index])
    fig.suptitle(
        "Ablation: what improves the noise model",
        x=0.01,
        ha="left",
        fontsize=13,
        fontweight="bold",
        y=1.1,
    )
    fig.text(
        0.01,
        1.0,
        "Same grouped CV by amplicon, 3 repeats (bar = mean, line = SD). Blue = final model. "
        "All folds hold out complete amplicons.",
        fontsize=9,
        color=INK_2,
    )
    fig.tight_layout()
    return fig


def fig_ml_cv_scatter(cv: pd.DataFrame) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(6.2, 6))
    lo = 3e-3
    obs, pred = cv.noise_tumor.clip(lower=lo), cv.pred_final.clip(lower=lo)
    ax.plot([lo, 1], [lo, 1], color=AXIS, lw=1, ls="--")
    ax.scatter(pred, obs, s=18, color=BLUE, alpha=0.7, edgecolor="none", clip_on=False)
    for L in (2.0, 0.5):
        ax.fill_between(
            [lo, 1],
            [lo / L, 1 / L],
            [lo * L, 1 * L],
            color=GRID,
            alpha=0.35 if L == 2 else 0,
            lw=0,
        )
    ratio = np.log(obs / pred)
    outliers = cv.loc[ratio.nlargest(3).index].sort_values(
        "noise_tumor", ascending=False
    )
    for i, r in enumerate(outliers.itertuples()):
        ax.annotate(
            f"{r.gene} {r.hp_id.split('_')[-1]}",
            (max(r.pred_final, lo), max(r.noise_tumor, lo)),
            xytext=(0.38, 0.87 - 0.07 * i),
            textcoords="axes fraction",
            arrowprops={"arrowstyle": "-", "color": INK_2, "lw": 0.6},
            fontsize=8,
            color=INK_2,
            va="top",
        )
    longest = cv[cv.length >= 13]
    if len(longest):
        names = ", ".join(
            f"{r.gene} {r.hp_id.split('_')[-1]}" for r in longest.itertuples()
        )
        ax.annotate(
            names,
            (longest.pred_final.min(), longest.noise_tumor.min()),
            xytext=(-8, -6),
            textcoords="offset points",
            fontsize=8,
            color=INK_2,
            ha="right",
            va="top",
        )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, 1)
    ax.set_ylim(lo, 1)
    ax.set_aspect("equal")
    pct_auto(ax, "x")
    pct_auto(ax, "y")
    ax.set_xlabel(
        "Predicted noise, mean of strands (out-of-fold, never saw this amplicon)"
    )
    ax.set_ylabel("Observed noise, tumor cohort median")
    within2 = cv.noise_tumor.between(cv.pred_final / 2, 2 * cv.pred_final).mean()
    ax.set_title("Predicted vs observed homopolymer noise")
    subtitle(
        ax,
        f"Band = within 2× ({within2:.0%} of runs); points above it indicate underprediction",
    )
    return fig


def fig_ml_importance(imp: pd.DataFrame, top: int = 12) -> plt.Figure:
    d = imp.head(top).iloc[::-1]
    fig, ax = plt.subplots(figsize=(8, 4.6))
    y = np.arange(len(d))
    ax.barh(y, d.mean_abs_shap, height=0.6, color=BLUE, edgecolor=SURFACE, linewidth=2)
    for yi, v in zip(y, d.mean_abs_shap):
        ax.text(v + 0.003, yi, f"{v:.3f}", va="center", fontsize=8.5, color=INK_2)
    ax.margins(x=0.2)
    ax.set_yticks(y, [FEATURE_NAMES.get(f, f) for f in d.feature])
    ax.set_xlabel("Mean |SHAP| of the context correction (logit units)")
    ax.grid(axis="y", visible=False)
    ax.set_title("What sequence context adds on top of run length")
    meta = json.loads((ML / "model_meta.json").read_text())
    subtitle(
        ax,
        f"Per strand, read direction. Run length enters linearly: +{meta['slope_per_bp']:.2f} logit per base "
        f"(≈ ×{np.exp(meta['slope_per_bp']):.1f} odds)",
    )
    return fig


def fig_ml_dependence(
    shp: pd.DataFrame, feats: pd.DataFrame, imp: pd.DataFrame, n: int = 3
) -> plt.Figure:
    top = imp.feature.head(n).tolist()
    f = shp[["hp_id", "strand"]].merge(feats, on=["hp_id", "strand"], how="left")
    fig, axes = plt.subplots(1, n, figsize=(4 * n, 3.6), sharey=True)
    rng = np.random.default_rng(3)
    for ax, feat in zip(axes, top):
        x, sv = f[feat].to_numpy(), shp[feat].to_numpy()
        if feat in CATEGORICAL_FEATURES:
            for k, b in enumerate("ACGT"):
                sel = x == k
                ax.scatter(
                    k + rng.uniform(-0.2, 0.2, sel.sum()),
                    sv[sel],
                    s=5,
                    color=BLUE,
                    alpha=0.25,
                    edgecolor="none",
                )
                ax.hlines(
                    np.median(sv[sel]) if sel.any() else 0,
                    k - 0.3,
                    k + 0.3,
                    color=INK,
                    lw=1.5,
                )
            ax.set_xticks(range(4), list("ACGT"))
            ax.set_xlabel("base (read direction)")
        else:
            xs = np.clip(x, None, 40) if feat.endswith("_dist") else x
            ax.scatter(xs, sv, s=5, color=BLUE, alpha=0.25, edgecolor="none")
            ax.set_xlabel(
                "bp (≥ 40 shown at 40)"
                if feat.endswith("_dist")
                else "GC fraction"
                if "gc" in feat
                else ""
            )
        ax.axhline(0, color=AXIS, lw=1)
        ax.set_title(FEATURE_NAMES.get(feat, feat), fontsize=10)
    axes[0].set_ylabel("SHAP (logit; > 0 = noisier)")
    fig.suptitle(
        "How the top context features shift predicted noise (each dot = homopolymer × strand)",
        x=0.01,
        ha="left",
        fontsize=13,
        fontweight="bold",
        y=1.04,
    )
    fig.tight_layout()
    return fig


def fig_ml_strands(cv: pd.DataFrame) -> plt.Figure:

    lo = 3e-3
    fig, axes = plt.subplots(1, 2, figsize=(10, 5), sharex=True, sharey=True)
    for ax, strand, color in ((axes[0], "fwd", BLUE), (axes[1], "rev", ORANGE)):
        p, o = cv[f"pred_{strand}"].clip(lower=lo), cv[f"obs_{strand}"].clip(lower=lo)
        ax.plot([lo, 1], [lo, 1], color=AXIS, lw=1, ls="--")
        ax.scatter(p, o, s=14, color=color, alpha=0.65, edgecolor="none", clip_on=False)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, 1)
        ax.set_ylim(lo, 1)
        ax.set_aspect("equal")
        pct_auto(ax, "x")
        pct_auto(ax, "y")
        ok = cv[f"obs_{strand}"].notna()
        rho = spearmanr(
            cv.loc[ok, f"pred_{strand}"], cv.loc[ok, f"obs_{strand}"]
        ).statistic
        ax.set_title(
            f"{'Forward' if strand == 'fwd' else 'Reverse'} strand (ρ = {rho:.2f})",
            fontsize=10.5,
        )
        ax.set_xlabel("Predicted (out-of-fold)")
    axes[0].set_ylabel("Observed, tumor cohort median")
    fig.suptitle(
        "Per-strand prediction",
        x=0.01,
        ha="left",
        fontsize=13,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    return fig


def ml_figures() -> dict[str, plt.Figure]:
    d = load_ml()
    return {
        "ml_model_comparison": fig_ml_models(d["metrics"], d["meta"]["model"]),
        "ml_predicted_vs_observed": fig_ml_cv_scatter(d["cv"]),
        "ml_strands": fig_ml_strands(d["cv"]),
        "ml_shap_importance": fig_ml_importance(d["importance"]),
        "ml_shap_dependence": fig_ml_dependence(
            d["shap"], d["features"], d["importance"]
        ),
    }


def save():
    ml_style()
    folder = ROOT / "results/figures/ml"
    folder.mkdir(exist_ok=True, parents=True)
    for name, fig in ml_figures().items():
        fig.savefig(folder / f"{name}.png")
        plt.close(fig)


if __name__ == "__main__":
    save()
