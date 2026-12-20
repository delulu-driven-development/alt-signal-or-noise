"""Train strand-specific noise models and evaluate held-out amplicons.

Fit offsets and tree corrections inside each fold. Use one amplicon assignment
for both strands, all observations and every candidate in a repeat.
"""

import json

import lightgbm as lgb
import numpy as np
import pandas as pd
import pysam
from scipy.special import expit, logit
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold

from src.alignment.coverage import read_panel
from src.ml.baseline import EPS, SEEDS, UNSTABLE, HybridNoiseModel, build_target
from src.ml.features import (
    STRAND_BASE,
    STRAND_CATEGORICAL,
    STRAND_FLOW,
    STRAND_POSITION,
    panel_features,
    panel_strand_features,
)
from src.ml.model import frame
from src.shared.common import (
    data_path,
    load_catalog,
    load_config,
    out_dir,
    rel,
    write_tsv,
)

WEIGHT_CAP = 200
MEDIAN_PARAMS = {
    "n_estimators": 300,
    "learning_rate": 0.03,
    "num_leaves": 8,
    "min_child_samples": 20,
    "subsample": 0.8,
    "subsample_freq": 1,
    "colsample_bytree": 0.8,
    "reg_lambda": 1.0,
    "verbose": -1,
}
BINOMIAL_PARAMS = {
    "objective": "cross_entropy",
    "n_estimators": 400,
    "learning_rate": 0.03,
    "num_leaves": 15,
    "min_child_samples": 400,
    "subsample": 0.8,
    "subsample_freq": 1,
    "colsample_bytree": 0.8,
    "reg_lambda": 1.0,
    "verbose": -1,
}

BASES_CTX = STRAND_BASE + STRAND_CATEGORICAL
FULL = BASES_CTX + STRAND_POSITION + STRAND_FLOW
COMPACT = [
    "length",
    "base",
    "up_hp_dist",
    "up_hp_len",
    "up_run2",
    "dn_run2",
    "gc_10",
    "up1",
    "dn1",
]
CONFIGS = {
    "compact": {
        "features": COMPACT,
        "min_len": 3,
        "loss": "median",
        "params": {"num_leaves": 4, "min_child_samples": 30},
    },
    "strand_bases": {"features": BASES_CTX, "min_len": 3, "loss": "median"},
    "+position": {
        "features": BASES_CTX + STRAND_POSITION,
        "min_len": 3,
        "loss": "median",
    },
    "+flows": {"features": FULL, "min_len": 3, "loss": "median"},
    "binomial": {"features": FULL, "min_len": 3, "loss": "binomial"},
    "binomial+blood": {
        "features": FULL + ["is_blood"],
        "min_len": 3,
        "loss": "binomial",
        "blood": True,
    },
}
TARGET_COLS = ("obs_tumor", "obs_blood", "n_tumor", "n_blood")


def strand_table(cfg: dict) -> pd.DataFrame:
    """Build both orientations for every run of at least homopolymers.min_length bases."""
    cat = pd.read_csv(rel("results/ml") / "catalog_ml.tsv", sep="\t")
    panel = read_panel(data_path(cfg, "panel_bed"))
    with pysam.FastaFile(str(data_path(cfg, "reference"))) as fa:
        f = panel_strand_features(
            panel, lambda c, s, e: fa.fetch(c, s, e), cfg["homopolymers"]["min_length"], cfg["ml"]["flow_order"]
        )
    df = cat.drop(columns=["base", "length"]).merge(
        f.drop(columns="amplicon_id"), on=["chrom", "start", "end"]
    )
    return df


def observations(cfg: dict) -> pd.DataFrame:
    """Collect the nonreference fraction per sample, run and strand."""
    m = pd.read_csv(rel(cfg["outputs"]["main_dir"]) / "hp_metrics_ml.tsv", sep="\t")
    v = pd.read_csv(
        rel(cfg["outputs"]["main_dir"]) / "variants_classified.tsv",
        sep="\t",
        low_memory=False,
    )
    real = v[v["class"].isin(["somatic", "germline_het", "germline_hom", "uncertain"])]
    # GENE_chr_start_RUN -> chr_start
    real_keys = set(
        zip(real["sample"], real.hp_id.str.split("_").str[1:3].str.join("_"))
    )
    keys = m.hp_id.str.split("_").str[:2].str.join("_")
    m = m[[(s, k) not in real_keys for s, k in zip(m["sample"], keys)]]
    parts = []
    for s in ("fwd", "rev"):
        x = m[["sample", "group", "hp_id"]].copy()
        x["strand"] = s
        x["depth"] = m[f"depth_{s}"]
        x["frac"] = 1 - m[f"n_0_{s}"] / m[f"depth_{s}"].replace(0, np.nan)
        parts.append(x)
    o = pd.concat(parts, ignore_index=True)
    o = o[o.depth >= cfg["ml"]["min_strand_depth"]].copy()
    med = o.groupby(["hp_id", "strand", "group"]).frac.transform("median")
    return o[~((o.frac >= 0.3) & (med < 0.1))].reset_index(drop=True)


def strand_targets(obs: pd.DataFrame) -> pd.DataFrame:
    t = (
        obs.groupby(["hp_id", "strand", "group"])
        .frac.agg(["median", "size"])
        .unstack("group")
    )
    t.columns = [f"{a}_{b}" for a, b in t.columns]
    return t.rename(
        columns={
            "median_tumor": "obs_tumor",
            "median_blood": "obs_blood",
            "size_tumor": "n_tumor",
            "size_blood": "n_blood",
        }
    ).reset_index()


class StrandNoiseModel:
    """Fit a length offset and a context-dependent correction in logit space."""

    def __init__(self, features: list[str], loss: str, seed: int = 0, params=None):
        self.params = params or {}
        self.features, self.loss, self.seed = features, loss, seed
        self.cat = [c for c in features if c in STRAND_CATEGORICAL]

    def offset(self, df: pd.DataFrame) -> np.ndarray:
        return self.a + self.b * df["length"].to_numpy(float)

    def fit(self, units: pd.DataFrame, obs: pd.DataFrame) -> "StrandNoiseModel":
        """Use strand medians or individual sample fractions according to the loss."""
        u = units.dropna(subset=["obs_tumor"])
        y = logit(u.obs_tumor.clip(EPS, 1 - EPS))
        self.b, self.a = np.polyfit(u["length"].to_numpy(float), y, 1)
        if self.loss == "median":
            self.gbm = lgb.LGBMRegressor(
                random_state=self.seed, n_jobs=1, **(MEDIAN_PARAMS | self.params)
            )
            self.gbm.fit(
                frame(u, self.features),
                y - self.offset(u),
                categorical_feature=self.cat,
            )
        else:
            d = obs.merge(
                units.drop(columns=[c for c in TARGET_COLS if c in units]),
                on=["hp_id", "strand"],
            )
            d["is_blood"] = (d.group == "blood").astype(int)
            self.gbm = lgb.LGBMRegressor(
                random_state=self.seed, n_jobs=2, **BINOMIAL_PARAMS
            )
            self.gbm.fit(
                frame(d, self.features),
                d.frac.clip(0, 1),
                sample_weight=d.depth.clip(upper=WEIGHT_CAP),
                init_score=self.offset(d),
                categorical_feature=self.cat,
            )
        return self

    def predict_logit(self, df: pd.DataFrame) -> np.ndarray:
        d = (
            df.assign(is_blood=0)
            if "is_blood" in self.features and "is_blood" not in df
            else df
        )
        return self.offset(d) + self.gbm.predict(
            frame(d, self.features), raw_score=True
        )


def amplicon_folds(amplicons: pd.Series, seed: int) -> dict:
    amps = np.array(sorted(amplicons.unique()))
    fold = {}
    for k, (_, te) in enumerate(
        GroupKFold(n_splits=5, shuffle=True, random_state=seed).split(amps, groups=amps)
    ):
        fold.update({a: k for a in amps[te]})
    return fold


def evaluate(name: str, sp: pd.DataFrame, hp_obs: pd.DataFrame) -> dict:
    """Score held-out strand and locus predictions on the primary panel."""
    rows = []
    L = hp_obs.set_index("hp_id_ml")["length"]
    for _, s in sp[sp.hp_id.isin(L.index)].groupby("seed"):
        s = s.assign(length=s.hp_id.map(L))
        ok = s.obs_tumor.notna()
        k3 = ok & (s.length == 3)
        h = hp_obs.merge(
            s.groupby("hp_id").pred.mean().rename("pred_hp"),
            left_on="hp_id_ml",
            right_index=True,
        )
        w = s.pivot(
            index="hp_id", columns="strand", values=["pred", "obs_tumor"]
        ).dropna()
        asymmetry = (w["pred"]["fwd"] - w["pred"]["rev"]).abs()
        rows.append(
            {
                "spearman_strand": spearmanr(s.pred[ok], s.obs_tumor[ok]).statistic,
                "spearman_strand_3mer": spearmanr(
                    s.pred[k3], s.obs_tumor[k3]
                ).statistic,
                "spearman": spearmanr(h.pred_hp, h.noise_tumor).statistic,
                "spearman_3mer": spearmanr(
                    h.pred_hp[h.length == 3], h.noise_tumor[h.length == 3]
                ).statistic,
                "auroc_unstable_3_5": roc_auc_score(
                    h.noise_tumor[h.length <= 5] >= UNSTABLE, h.pred_hp[h.length <= 5]
                ),
                "spearman_blood": spearmanr(
                    h.pred_hp, h.noise_blood, nan_policy="omit"
                ).statistic,
                "spearman_asymmetry": spearmanr(
                    asymmetry, (w["obs_tumor"]["fwd"] - w["obs_tumor"]["rev"]).abs()
                ).statistic
                if asymmetry.nunique() > 1
                else np.nan,
            }
        )
    r = pd.DataFrame(rows)
    return {
        "model": name,
        **{c: r[c].mean() for c in r},
        **{f"{c}_sd": r[c].std() for c in r},
    }


def hp_level_oof(cfg: dict, hp_obs: pd.DataFrame, units: pd.DataFrame) -> pd.DataFrame:
    """Evaluate the symmetric baseline with identical amplicon folds."""
    with pysam.FastaFile(str(data_path(cfg, "reference"))) as fa:
        f = panel_features(
            read_panel(data_path(cfg, "panel_bed")),
            lambda c, s, e: fa.fetch(c, s, e),
            cfg["homopolymers"]["min_length"],
        )
    df = hp_obs.merge(
        f.drop(columns=["amplicon_id", "base"]), on=["chrom", "start", "length"]
    ).drop_duplicates("hp_id")
    y = logit(df.noise_tumor.clip(EPS, 1 - EPS)).to_numpy()
    rows = []
    for seed in SEEDS:
        fold = df.amplicon_id.map(amplicon_folds(units.amplicon_id, seed)).to_numpy()
        pred = np.zeros(len(df))
        for k in range(5):
            pred[fold == k] = (
                HybridNoiseModel(seed)
                .fit(df[fold != k], y[fold != k])
                .predict(df[fold == k])
            )
        for strand in ("fwd", "rev"):
            rows.append(
                pd.DataFrame(
                    {
                        "hp_id": df.hp_id_ml.values,
                        "strand": strand,
                        "seed": seed,
                        "pred": expit(pred),
                    }
                )
            )
    return pd.concat(rows).merge(
        units[["hp_id", "strand", "obs_tumor"]], on=["hp_id", "strand"]
    )


def grouped_oof(units, obs, c, seeds=SEEDS):
    """Fit without the test amplicons and predict each strand exactly once per repeat."""
    rows = []
    train_pool = obs if c.get("blood") else obs[obs.group == "tumor"]
    for seed in seeds:
        fold = units.amplicon_id.map(amplicon_folds(units.amplicon_id, seed)).to_numpy()
        if not np.isfinite(fold).all():
            raise ValueError("Unassigned amplicon")
        pred = np.full(len(units), np.nan)
        for k in range(5):
            tr = (fold != k) & (units["length"] >= c["min_len"]).to_numpy()
            model = StrandNoiseModel(
                c["features"], c["loss"], seed, c.get("params")
            ).fit(units[tr], train_pool[train_pool.hp_id.isin(units.hp_id[tr])])
            pred[fold == k] = expit(model.predict_logit(units[fold == k]))
        if not np.isfinite(pred).all():
            raise ValueError("Missing out-of-fold predictions")
        rows.append(
            pd.DataFrame(
                {
                    "hp_id": units.hp_id,
                    "strand": units.strand,
                    "seed": seed,
                    "pred": pred,
                    "obs_tumor": units.obs_tumor,
                }
            )
        )
    return pd.concat(rows, ignore_index=True)


def main() -> None:
    cfg = load_config()
    ml_dir = out_dir(cfg, "main_dir").parent / "ml"

    units = strand_table(cfg)
    obs = observations(cfg)
    tumor_obs = obs[obs.group == "tumor"]
    units = units.merge(
        strand_targets(obs), on=["hp_id", "strand"], how="left", validate="1:1"
    )
    write_tsv(units, ml_dir / "strand_features.tsv")
    print(
        f"Strand units: {len(units)}; observations: {len(obs)} "
        f"(tumor {len(tumor_obs)}, blood {len(obs) - len(tumor_obs)})"
    )

    cat = load_catalog(cfg)
    hp_obs = cat[
        ["hp_id", "chrom", "start", "base", "length", "gene", "amplicon_id"]
    ].merge(build_target(cfg, cat), on="hp_id")
    hp_obs["hp_id_ml"] = (
        hp_obs.chrom
        + "_"
        + hp_obs.start.astype(str)
        + "_"
        + hp_obs.base
        + hp_obs["length"].astype(str)
    )
    hp_obs = (
        hp_obs[hp_obs.hp_id_ml.isin(units.hp_id)]
        .dropna(subset=["noise_tumor"])
        .reset_index(drop=True)
    )

    oof = {"hp_level": hp_level_oof(cfg, hp_obs, units)}
    results = [evaluate("hp_level", oof["hp_level"], hp_obs)]
    for name, c in CONFIGS.items():
        oof[name] = grouped_oof(units, obs, c)
        results.append(evaluate(name, oof[name], hp_obs))
    for r in results:
        name = r["model"]
        print(
            f"  {name:15s} strand ρ={r['spearman_strand']:.3f} (3-mers {r['spearman_strand_3mer']:.3f}) | "
            f"HP ρ={r['spearman']:.3f} (3-mers {r['spearman_3mer']:.3f}), AUROC {r['auroc_unstable_3_5']:.3f}",
            flush=True,
        )

    met = pd.DataFrame(results)
    write_tsv(met.round(4), ml_dir / "cv_metrics.tsv")
    final = "compact"
    # Fixed after development on seeds 0–2. Repartition the same panel for a stability check.
    checks = []
    for name in ("strand_bases", final):
        predictions = grouped_oof(units, obs, CONFIGS[name], range(3, 8))
        for seed, repeat in predictions.groupby("seed"):
            scores = evaluate(name, repeat, hp_obs)
            checks.append(
                {
                    "seed": seed,
                    **{k: v for k, v in scores.items() if not k.endswith("_sd")},
                }
            )
    write_tsv(pd.DataFrame(checks), ml_dir / "split_stability.tsv")
    print(f"\nFinal model: {final}")

    cvp = hp_obs[
        [
            "hp_id",
            "hp_id_ml",
            "gene",
            "length",
            "amplicon_id",
            "noise_tumor",
            "noise_blood",
        ]
    ].copy()
    for name, sp in oof.items():
        cvp[f"pred_{name}"] = cvp.hp_id_ml.map(sp.groupby("hp_id").pred.mean())
    st = (
        oof[final]
        .groupby(["hp_id", "strand"])
        .agg(pred=("pred", "mean"), obs=("obs_tumor", "first"))
        .unstack()
    )
    st.columns = [f"{a}_{b}" for a, b in st.columns]
    cvp = cvp.merge(st, left_on="hp_id_ml", right_index=True, how="left")
    cvp["pred_final"] = cvp[f"pred_{final}"]
    write_tsv(cvp, ml_dir / "cv_predictions.tsv")

    export_model(cfg, units, obs, final, ml_dir)


def export_model(cfg, units, obs, final, ml_dir):
    """Refit the selected model and export feature contributions for eligible lengths."""
    tumor_obs = obs[obs.group == "tumor"]
    c = CONFIGS[final]
    tr = (units["length"] >= c["min_len"]).to_numpy()
    pool = obs if c.get("blood") else tumor_obs
    model = StrandNoiseModel(c["features"], c["loss"], 0, c.get("params")).fit(
        units[tr], pool[pool.hp_id.isin(units.hp_id[tr])]
    )
    model.gbm.booster_.save_model(str(ml_dir / "noise_model.txt"))
    (ml_dir / "model_meta.json").write_text(
        json.dumps(
            {
                "model": final,
                "cv_seeds": list(SEEDS),
                "stability_seeds": list(range(3, 8)),
                "tree_params": MEDIAN_PARAMS | c["params"],
                "target": "logit(share of reads with wrong homopolymer length) per strand, read-direction context",
                "formula": "logit(noise_strand) = intercept + slope * length + LightGBM(read-direction context)",
                "intercept": model.a,
                "slope_per_bp": model.b,
                "loss": c["loss"],
                "features": c["features"],
                "categorical": model.cat,
                "flow_order": cfg["ml"]["flow_order"],
                "min_length": cfg["homopolymers"]["min_length"],
                "n_units": int(tr.sum()),
                "base_codes": "0=A 1=C 2=G 3=T 4=N/outside",
                "hp_noise": "mean of the two strand predictions",
            },
            indent=2,
            ensure_ascii=False,
        )
    )

    units = units.loc[tr].copy()
    x = frame(units.assign(is_blood=0), c["features"])
    sv = model.gbm.booster_.predict(x, pred_contrib=True)[:, :-1]
    shap_df = pd.DataFrame(sv, columns=c["features"])
    shap_df.insert(0, "length_bp", units["length"].values)
    shap_df.insert(0, "strand", units.strand.values)
    shap_df.insert(0, "hp_id", units.hp_id.values)
    write_tsv(shap_df, ml_dir / "shap_values.tsv")
    imp = pd.DataFrame(
        {"feature": c["features"], "mean_abs_shap": np.abs(sv).mean(axis=0)}
    ).sort_values("mean_abs_shap", ascending=False)
    write_tsv(imp.round(4), ml_dir / "feature_importance.tsv")
    print(f"Length offset: logit = {model.a:.2f} + {model.b:.2f} × length")
    print(
        "Context importance (mean |SHAP|):\n"
        + imp.head(12).round(3).to_string(index=False)
    )


if __name__ == "__main__":
    main()
