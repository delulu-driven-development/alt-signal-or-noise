"""Wave 0 (Baselines) & Wave 1 (Loss, Target Architecture, Physics Features, Multi-Task, CatBoost Motifs)."""

import time
import warnings
warnings.filterwarnings("ignore")

import lightgbm as lgb
import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, CatBoostRegressor
from scipy.special import expit, logit

from src.ml_v2.features_v2 import build_all_strand_features
from src.ml_v2.protocol import (
    N_FOLDS, RES, SEEDS, get_amplicon_folds, load_dataset, load_strand_targets, log_experiment,
)

EPS = 1e-3

df = load_dataset()
nest = pd.read_table(RES / "ml/nested_predictions.tsv")
df = df.merge(nest[["hp_id_ml", "tuned", "ensemble"]], on="hp_id_ml", how="left")

# ==================== WAVE 0: LOG EXACT BASELINES ====================
log_experiment("E00_H1_length", "Baseline: length only", "heuristic", "length", "none", df["length"].values.astype(float), 0.0, "Pure length rule")
log_experiment("E01_base_hp_level", "Baseline: existing hp_level", "lgbm_hybrid", "symmetric_14", "logit(tumor)", df["pred_hp_level"].values, 0.0, "From results/ml/cv_predictions.tsv")
log_experiment("E02_base_compact", "Baseline: existing compact (official)", "lgbm_hybrid", "compact_9", "logit(strand_tumor) L1", df["pred_compact"].values, 0.0, "Official baseline to beat")
log_experiment("E03_base_strand_bases", "Baseline: existing strand_bases", "lgbm_hybrid", "strand_bases_23", "logit(strand_tumor) L1", df["pred_strand_bases"].values, 0.0, "From results/ml/cv_predictions.tsv")
log_experiment("E04_base_tuned", "Baseline: existing nested tuned", "lgbm_hybrid", "compact_9_tuned", "logit(strand_tumor)", df["tuned"].values, 0.0, "From results/ml/nested_predictions.tsv")

# ==================== PREPARE STRAND DATA ====================
sf = build_all_strand_features()
st_tgt = load_strand_targets()
sf = sf.merge(st_tgt, left_on=["hp_id_ml", "strand"], right_on=["hp_id", "strand"], how="left")

# Feature lists
META_COLS = {
    "hp_id_ml", "hp_id", "strand", "amplicon_id", "noise_tumor", "noise_blood", "y",
    "base_str", "up5_seq", "dn5_seq", "up10_seq", "dn10_seq",
    "motif_up1_b_dn1", "motif_b_dn2", "motif_up2_b", "motif_b_dn3", "motif_up3_b", "motif_up2_b_dn2",
    "med_tumor", "med_blood", "mean_tumor", "mean_blood", "pooled_tumor", "pooled_blood",
    "n_samp_tumor", "n_samp_blood", "tot_depth_tumor", "tot_depth_blood", "ef_med_tumor", "ef_med_blood",
}
NUM_FEATS = [c for c in sf.columns if c not in META_COLS]
CAT_NUM_FEATS = ["base"] + [f"up{i}" for i in range(1, 7)] + [f"dn{i}" for i in range(1, 7)]
MOTIF_CATS = ["base_str", "motif_up1_b_dn1", "motif_b_dn2", "motif_up2_b", "motif_b_dn3", "motif_up3_b", "motif_up2_b_dn2"]

# Align locus order with df
hp_order = df["hp_id_ml"].tolist()
hp_idx = {h: i for i, h in enumerate(hp_order)}
fwd_df = sf[sf["strand"] == "fwd"].set_index("hp_id_ml").loc[hp_order].reset_index()
rev_df = sf[sf["strand"] == "rev"].set_index("hp_id_ml").loc[hp_order].reset_index()

def prep_lgb(frame, cols):
    X = frame[cols].copy()
    for c in cols:
        if c in CAT_NUM_FEATS:
            X[c] = pd.Categorical(X[c], categories=[0, 1, 2, 3, 4])
    return X

def agg_strand_preds(pf, pr, mode="mean"):
    if mode == "mean":
        return 0.5 * (pf + pr)
    elif mode == "noisy_or":
        return 1.0 - (1.0 - pf) * (1.0 - pr)
    elif mode == "max":
        return np.maximum(pf, pr)
    elif mode == "rms":
        return np.sqrt(0.5 * (pf**2 + pr**2))
    raise ValueError(mode)

def run_strand_lgb(exp_id, name, objective, target_mode="logit", agg_mode="mean",
                   multitask="none", params=None, feat_cols=None, notes=""):
    t0 = time.time()
    cols = feat_cols if feat_cols is not None else NUM_FEATS
    cat_cols = [c for c in cols if c in CAT_NUM_FEATS]
    p_base = dict(
        n_estimators=300, learning_rate=0.03, num_leaves=15, min_child_samples=15,
        subsample=0.8, subsample_freq=1, colsample_bytree=0.7, reg_lambda=2.0,
        n_jobs=8, verbose=-1,
    )
    if params:
        p_base.update(params)

    oof_seeds = np.zeros((len(SEEDS), len(df)))
    for si, seed in enumerate(SEEDS):
        folds = get_amplicon_folds(df["amplicon_id"], seed, N_FOLDS)
        pf_oof = np.zeros(len(df))
        pr_oof = np.zeros(len(df))
        for f in range(N_FOLDS):
            tr_loc = folds != f
            te_loc = folds == f
            # Build training strand table
            tr_s = pd.concat([fwd_df[tr_loc], rev_df[tr_loc]], ignore_index=True)

            if multitask == "none":
                tr_s = tr_s[tr_s["med_tumor"].notna()].copy()
                X_tr = prep_lgb(tr_s, cols)
                y_raw = tr_s["med_tumor"].values
                X_te_f = prep_lgb(fwd_df[te_loc], cols)
                X_te_r = prep_lgb(rev_df[te_loc], cols)
                cur_cats = cat_cols
            elif multitask == "blood":
                t1 = tr_s[tr_s["med_tumor"].notna()].copy()
                t1["_y"] = t1["med_tumor"].values
                t1["_src"] = 0
                t2 = tr_s[tr_s["med_blood"].notna()].copy()
                t2["_y"] = t2["med_blood"].values
                t2["_src"] = 1
                tr_all = pd.concat([t1, t2], ignore_index=True)
                X_tr = prep_lgb(tr_all, cols)
                X_tr["_src"] = tr_all["_src"].values
                y_raw = tr_all["_y"].values
                X_te_f = prep_lgb(fwd_df[te_loc], cols); X_te_f["_src"] = 0
                X_te_r = prep_lgb(rev_df[te_loc], cols); X_te_r["_src"] = 0
                cur_cats = cat_cols
            elif multitask == "blood_ef":
                parts = []
                for idx_s, col_y in enumerate(["med_tumor", "med_blood", "ef_med_tumor", "ef_med_blood"]):
                    tp = tr_s[tr_s[col_y].notna()].copy()
                    tp["_y"] = tp[col_y].values
                    tp["_src"] = idx_s
                    parts.append(tp)
                tr_all = pd.concat(parts, ignore_index=True)
                X_tr = prep_lgb(tr_all, cols)
                X_tr["_src"] = pd.Categorical(tr_all["_src"].values, categories=[0, 1, 2, 3])
                y_raw = tr_all["_y"].values
                X_te_f = prep_lgb(fwd_df[te_loc], cols); X_te_f["_src"] = pd.Categorical(np.zeros(te_loc.sum(), int), categories=[0, 1, 2, 3])
                X_te_r = prep_lgb(rev_df[te_loc], cols); X_te_r["_src"] = pd.Categorical(np.zeros(te_loc.sum(), int), categories=[0, 1, 2, 3])
                cur_cats = cat_cols + ["_src"]

            if target_mode == "logit":
                y_tr = logit(np.clip(y_raw, EPS, 1 - EPS))
                # Fit linear length offset inside fold
                b, a = np.polyfit(X_tr["length"].to_numpy(float), y_tr, 1)
                off_tr = a + b * X_tr["length"].to_numpy(float)
                off_f = a + b * X_te_f["length"].to_numpy(float)
                off_r = a + b * X_te_r["length"].to_numpy(float)
                model = lgb.LGBMRegressor(objective=objective, random_state=seed * 10 + f, **p_base)
                model.fit(X_tr, y_tr - off_tr, categorical_feature=cur_cats)
                pf_oof[te_loc] = expit(off_f + model.predict(X_te_f))
                pr_oof[te_loc] = expit(off_r + model.predict(X_te_r))
            elif target_mode == "prob":
                model = lgb.LGBMRegressor(objective=objective, random_state=seed * 10 + f, **p_base)
                model.fit(X_tr, y_raw, categorical_feature=cur_cats)
                pf_oof[te_loc] = np.clip(model.predict(X_te_f), 0.0, 1.0)
                pr_oof[te_loc] = np.clip(model.predict(X_te_r), 0.0, 1.0)
            elif target_mode == "binary":
                y_bin = (y_raw >= 0.05).astype(int)
                model = lgb.LGBMClassifier(objective="binary", random_state=seed * 10 + f, **p_base)
                model.fit(X_tr, y_bin, categorical_feature=cur_cats)
                pf_oof[te_loc] = model.predict_proba(X_te_f)[:, 1]
                pr_oof[te_loc] = model.predict_proba(X_te_r)[:, 1]

        oof_seeds[si] = agg_strand_preds(pf_oof, pr_oof, agg_mode)

    score = oof_seeds.mean(axis=0)
    return log_experiment(exp_id, name, "lgbm_strand", f"v2_phys_{len(cols)}", f"{target_mode}/{objective}/mt={multitask}/agg={agg_mode}", score, time.time() - t0, notes)


# ==================== WAVE 1: LOSS & TARGET ARCHITECTURE ====================
run_strand_lgb("E10_lgb_v2_l1", "LGBM v2 physics: logit L1 (mean)", "regression_l1", "logit", "mean")
run_strand_lgb("E11_lgb_v2_l2", "LGBM v2 physics: logit L2 (mean)", "regression", "logit", "mean")
run_strand_lgb("E12_lgb_v2_huber", "LGBM v2 physics: logit Huber (mean)", "huber", "logit", "mean")
run_strand_lgb("E13_lgb_v2_prob_mse", "LGBM v2 physics: prob MSE (mean)", "regression", "prob", "mean")
run_strand_lgb("E14a_lgb_v2_bin_mean", "LGBM v2 physics: binary >=5% (mean)", "binary", "binary", "mean")
run_strand_lgb("E14b_lgb_v2_bin_or", "LGBM v2 physics: binary >=5% (noisy-OR)", "binary", "binary", "noisy_or")
run_strand_lgb("E15_lgb_v2_mt_blood_l2", "LGBM v2 multi-task (tumor+blood) L2", "regression", "logit", "mean", multitask="blood")
run_strand_lgb("E15b_lgb_v2_mt_blood_bin", "LGBM v2 multi-task (tumor+blood) bin", "binary", "binary", "noisy_or", multitask="blood")
run_strand_lgb("E16_lgb_v2_mt_4src_l2", "LGBM v2 multi-task (4 sources) L2", "regression", "logit", "mean", multitask="blood_ef")
run_strand_lgb("E16b_lgb_v2_mt_4src_prob", "LGBM v2 multi-task (4 sources) prob", "regression", "prob", "mean", multitask="blood_ef")

# ==================== WAVE 1B: CATBOOST WITH EXACT MOTIFS ====================
def run_catboost_motifs(exp_id, name, target_mode="logit", multitask="none", agg_mode="mean"):
    t0 = time.time()
    cols = NUM_FEATS + MOTIF_CATS
    cat_cols = CAT_NUM_FEATS + MOTIF_CATS

    def prep_cb(frame):
        X = frame[cols].copy()
        for c in cat_cols:
            X[c] = X[c].astype(str)
        return X

    oof_seeds = np.zeros((len(SEEDS), len(df)))
    for si, seed in enumerate(SEEDS):
        folds = get_amplicon_folds(df["amplicon_id"], seed, N_FOLDS)
        pf_oof, pr_oof = np.zeros(len(df)), np.zeros(len(df))
        for f in range(N_FOLDS):
            tr_loc, te_loc = folds != f, folds == f
            tr_s = pd.concat([fwd_df[tr_loc], rev_df[tr_loc]], ignore_index=True)
            if multitask == "none":
                tr_s = tr_s[tr_s["med_tumor"].notna()].copy()
                X_tr = prep_cb(tr_s)
                y_raw = tr_s["med_tumor"].values
                X_te_f, X_te_r = prep_cb(fwd_df[te_loc]), prep_cb(rev_df[te_loc])
                cur_cats = cat_cols
            else:
                t1 = tr_s[tr_s["med_tumor"].notna()].copy(); t1["_y"] = t1["med_tumor"].values; t1["_src"] = "tumor"
                t2 = tr_s[tr_s["med_blood"].notna()].copy(); t2["_y"] = t2["med_blood"].values; t2["_src"] = "blood"
                tr_all = pd.concat([t1, t2], ignore_index=True)
                X_tr = prep_cb(tr_all); X_tr["_src"] = tr_all["_src"].values
                y_raw = tr_all["_y"].values
                X_te_f = prep_cb(fwd_df[te_loc]); X_te_f["_src"] = "tumor"
                X_te_r = prep_cb(rev_df[te_loc]); X_te_r["_src"] = "tumor"
                cur_cats = cat_cols + ["_src"]

            if target_mode == "logit":
                y_tr = logit(np.clip(y_raw, EPS, 1 - EPS))
                b, a = np.polyfit(X_tr["length"].to_numpy(float), y_tr, 1)
                off_tr = a + b * X_tr["length"].to_numpy(float)
                off_f = a + b * X_te_f["length"].to_numpy(float)
                off_r = a + b * X_te_r["length"].to_numpy(float)
                m = CatBoostRegressor(
                    iterations=500, learning_rate=0.04, depth=5, l2_leaf_reg=5.0,
                    random_seed=seed * 10 + f, thread_count=8, verbose=0,
                )
                m.fit(X_tr, y_tr - off_tr, cat_features=cur_cats)
                pf_oof[te_loc] = expit(off_f + m.predict(X_te_f))
                pr_oof[te_loc] = expit(off_r + m.predict(X_te_r))
            elif target_mode == "binary":
                y_bin = (y_raw >= 0.05).astype(int)
                m = CatBoostClassifier(
                    iterations=500, learning_rate=0.04, depth=5, l2_leaf_reg=5.0,
                    random_seed=seed * 10 + f, thread_count=8, verbose=0,
                )
                m.fit(X_tr, y_bin, cat_features=cur_cats)
                pf_oof[te_loc] = m.predict_proba(X_te_f)[:, 1]
                pr_oof[te_loc] = m.predict_proba(X_te_r)[:, 1]
        oof_seeds[si] = agg_strand_preds(pf_oof, pr_oof, agg_mode)
    return log_experiment(exp_id, name, "catboost_motifs", f"v2_phys+motifs_{len(cols)}", f"{target_mode}/mt={multitask}/agg={agg_mode}", oof_seeds.mean(axis=0), time.time() - t0)

run_catboost_motifs("E18_cb_motifs_l2", "CatBoost v2+motifs: logit L2", "logit", "none", "mean")
run_catboost_motifs("E19_cb_motifs_mt_l2", "CatBoost v2+motifs: multi-task L2", "logit", "blood", "mean")
run_catboost_motifs("E20_cb_motifs_mt_bin", "CatBoost v2+motifs: multi-task bin OR", "binary", "blood", "noisy_or")
