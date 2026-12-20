"""Wave 2: Parsimonious ablations on compact_9, multi-task blood, and diverse non-tree model families (Ridge k-mer, ElasticNet, MLP, SVR, regularized CatBoost)."""

import time
import warnings
warnings.filterwarnings("ignore")

import lightgbm as lgb
import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from scipy.special import expit, logit
from sklearn.compose import ColumnTransformer
from sklearn.linear_model import ElasticNet, HuberRegressor, Ridge
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.svm import SVR

from src.ml_v2.features_v2 import build_all_strand_features
from src.ml_v2.protocol import (
    N_FOLDS, SEEDS, get_amplicon_folds, load_dataset, load_strand_targets, log_experiment,
)

EPS = 1e-3
df = load_dataset()
sf = build_all_strand_features()
st_tgt = load_strand_targets()
sf = sf.merge(st_tgt, left_on=["hp_id_ml", "strand"], right_on=["hp_id", "strand"], how="left")

hp_order = df["hp_id_ml"].tolist()
fwd_df = sf[sf["strand"] == "fwd"].set_index("hp_id_ml").loc[hp_order].reset_index()
rev_df = sf[sf["strand"] == "rev"].set_index("hp_id_ml").loc[hp_order].reset_index()

COMPACT9 = ["length", "base", "up_hp_dist", "up_hp_len", "up_run2", "dn_run2", "gc_10", "up1", "dn1"]
CAT_BASE = {"base", "up1", "dn1", "up2", "dn2", "up3", "dn3", "up4", "dn4"}

COMPACT_PARAMS = dict(
    n_estimators=300, learning_rate=0.03, num_leaves=4, min_child_samples=30,
    subsample=0.8, subsample_freq=1, colsample_bytree=0.8, reg_lambda=1.0,
    n_jobs=8, verbose=-1,
)


def make_train_strand(tr_loc, multitask="none"):
    tr_s = pd.concat([fwd_df[tr_loc], rev_df[tr_loc]], ignore_index=True)
    if multitask == "none":
        t = tr_s[tr_s["med_tumor"].notna()].copy()
        t["_y"] = t["med_tumor"].values
        t["_src"] = 0
        t["_w"] = np.sqrt(np.clip(t["n_samp_tumor"].fillna(1).values, 1, 40))
        return t
    elif multitask == "blood":
        t1 = tr_s[tr_s["med_tumor"].notna()].copy()
        t1["_y"] = t1["med_tumor"].values
        t1["_src"] = 0
        t1["_w"] = np.sqrt(np.clip(t1["n_samp_tumor"].fillna(1).values, 1, 40))
        t2 = tr_s[tr_s["med_blood"].notna()].copy()
        t2["_y"] = t2["med_blood"].values
        t2["_src"] = 1
        t2["_w"] = 0.7 * np.sqrt(np.clip(t2["n_samp_blood"].fillna(1).values, 1, 40))
        return pd.concat([t1, t2], ignore_index=True)
    raise ValueError(multitask)


def fit_offset(tr_df, te_f, te_r, y_tr, mode="linear"):
    if mode == "linear":
        b, a = np.polyfit(tr_df["length"].to_numpy(float), y_tr, 1)
        return (a + b * tr_df["length"].to_numpy(float),
                a + b * te_f["length"].to_numpy(float),
                a + b * te_r["length"].to_numpy(float))
    elif mode == "linear_src":
        # Separate intercept for blood vs tumor + shared length slope
        L = tr_df["length"].to_numpy(float)
        S = tr_df["_src"].to_numpy(float)
        X = np.column_stack([np.ones(len(L)), L, S])
        coef, *_ = np.linalg.lstsq(X, y_tr, rcond=None)
        return (coef[0] + coef[1] * L + coef[2] * S,
                coef[0] + coef[1] * te_f["length"].to_numpy(float),
                coef[0] + coef[1] * te_r["length"].to_numpy(float))
    raise ValueError(mode)


def run_lgb_ablation(exp_id, name, feat_cols, objective="regression", multitask="blood",
                     offset_mode="linear_src", params=None, agg="mean", weighted=False, notes=""):
    t0 = time.time()
    p = dict(COMPACT_PARAMS)
    if params:
        p.update(params)
    cat_cols = [c for c in feat_cols if c in CAT_BASE]
    oof_seeds = np.zeros((len(SEEDS), len(df)))
    for si, seed in enumerate(SEEDS):
        folds = get_amplicon_folds(df["amplicon_id"], seed, N_FOLDS)
        pf, pr = np.zeros(len(df)), np.zeros(len(df))
        for f in range(N_FOLDS):
            tr_loc, te_loc = folds != f, folds == f
            tr = make_train_strand(tr_loc, multitask)
            y_tr = logit(np.clip(tr["_y"].values, EPS, 1 - EPS))
            off_tr, off_f, off_r = fit_offset(tr, fwd_df[te_loc], rev_df[te_loc], y_tr, offset_mode)

            cols_use = list(feat_cols) + (["_src"] if multitask == "blood" else [])
            def prep(d, src_val=None):
                X = d[feat_cols].copy()
                for c in cat_cols:
                    X[c] = pd.Categorical(X[c], categories=[0, 1, 2, 3, 4])
                if multitask == "blood":
                    X["_src"] = d["_src"].values if src_val is None else src_val
                return X

            X_tr = prep(tr)
            X_f = prep(fwd_df[te_loc], 0)
            X_r = prep(rev_df[te_loc], 0)
            m = lgb.LGBMRegressor(objective=objective, random_state=seed * 10 + f, **p)
            sw = tr["_w"].values if weighted else None
            m.fit(X_tr, y_tr - off_tr, sample_weight=sw, categorical_feature=cat_cols)
            pf[te_loc] = expit(off_f + m.predict(X_f))
            pr[te_loc] = expit(off_r + m.predict(X_r))
        if agg == "mean":
            oof_seeds[si] = 0.5 * (pf + pr)
        elif agg == "rms":
            oof_seeds[si] = np.sqrt(0.5 * (pf**2 + pr**2))
        elif agg == "max":
            oof_seeds[si] = np.maximum(pf, pr)
    return log_experiment(exp_id, name, "lgbm_ablation", f"{len(feat_cols)}f", f"logit/{objective}/mt={multitask}/agg={agg}", oof_seeds.mean(0), time.time() - t0, notes)


# ---- 1. Clean ablations on compact_9 ----
run_lgb_ablation("E21_cmp9_l2", "Compact9 + L2 (tumor only)", COMPACT9, "regression", "none", "linear")
run_lgb_ablation("E22_cmp9_mt_l1", "Compact9 + MultiTask(blood) L1", COMPACT9, "regression_l1", "blood", "linear_src")
run_lgb_ablation("E23_cmp9_mt_l2", "Compact9 + MultiTask(blood) L2", COMPACT9, "regression", "blood", "linear_src")
run_lgb_ablation("E23b_cmp9_mt_l2_w", "Compact9 + MT(blood) L2 weighted", COMPACT9, "regression", "blood", "linear_src", weighted=True)
run_lgb_ablation("E23c_cmp9_mt_l2_rms", "Compact9 + MT(blood) L2 (RMS agg)", COMPACT9, "regression", "blood", "linear_src", agg="rms")

# ---- 2. Single feature-group additions on top of Compact9 + MT(blood) L2 ----
run_lgb_ablation("E24a_add_pos", "Compact9 + pos_in_read/dist_end (MT L2)", COMPACT9 + ["pos_in_read", "dist_to_read_end", "rel_pos_read"], "regression", "blood", "linear_src")
run_lgb_ablation("E24b_add_flow", "Compact9 + flow/same_base_dist (MT L2)", COMPACT9 + ["flow_index", "flow_gap_before", "flow_gap_after", "prev_same_dist", "next_same_dist"], "regression", "blood", "linear_src")
run_lgb_ablation("E24c_add_phasing", "Compact9 + CAFIE phasing (MT L2)", COMPACT9 + ["up_phasing_bases", "up_phasing_sq", "up_phasing_cnt"], "regression", "blood", "linear_src")
run_lgb_ablation("E24d_add_thermo", "Compact9 + thermo/GCskew/hairpin (MT L2)", COMPACT9 + ["gc_up5", "gc_dn5", "gc_skew_up10", "gc_skew_dn10", "dg_up10", "dg_dn10", "hairpin_local"], "regression", "blood", "linear_src")
run_lgb_ablation("E24e_add_flank2", "Compact9 + up2/dn2/prev_next_len (MT L2)", COMPACT9 + ["up2", "dn2", "prev_run_len", "next_run_len"], "regression", "blood", "linear_src")
run_lgb_ablation("E24f_add_c_context", "Compact9 + C/G_frac/same_base (MT L2)", COMPACT9 + ["c_frac_up10", "g_frac_up10", "c_frac_dn10", "g_frac_dn10", "same_base_up5", "same_base_dn5"], "regression", "blood", "linear_src")
run_lgb_ablation("E24g_add_pos_flank2_flow", "Compact9 + pos+flank2+flow (MT L2)", COMPACT9 + ["pos_in_read", "dist_to_read_end", "up2", "dn2", "prev_run_len", "next_run_len", "flow_gap_before", "flow_gap_after", "prev_same_dist"], "regression", "blood", "linear_src")

# ---- 3. Regularized CatBoost on compact_9 + exact 2-mer/3-mer motifs ----
def run_cb_parsimonious(exp_id, name, num_cols, cat_cols, multitask="blood", depth=4, l2=10.0, agg="mean"):
    t0 = time.time()
    all_cols = list(num_cols) + list(cat_cols)
    oof_seeds = np.zeros((len(SEEDS), len(df)))
    for si, seed in enumerate(SEEDS):
        folds = get_amplicon_folds(df["amplicon_id"], seed, N_FOLDS)
        pf, pr = np.zeros(len(df)), np.zeros(len(df))
        for f in range(N_FOLDS):
            tr_loc, te_loc = folds != f, folds == f
            tr = make_train_strand(tr_loc, multitask)
            y_tr = logit(np.clip(tr["_y"].values, EPS, 1 - EPS))
            off_tr, off_f, off_r = fit_offset(tr, fwd_df[te_loc], rev_df[te_loc], y_tr, "linear_src" if multitask == "blood" else "linear")

            def prep(d, src_val=None):
                X = d[all_cols].copy()
                for c in cat_cols:
                    X[c] = X[c].astype(str)
                if multitask == "blood":
                    X["_src"] = str(src_val) if src_val is not None else d["_src"].astype(str).values
                return X

            cur_cats = list(cat_cols) + (["_src"] if multitask == "blood" else [])
            m = CatBoostRegressor(iterations=600, learning_rate=0.03, depth=depth, l2_leaf_reg=l2,
                                  random_seed=seed * 10 + f, thread_count=8, verbose=0)
            m.fit(prep(tr), y_tr - off_tr, cat_features=cur_cats)
            pf[te_loc] = expit(off_f + m.predict(prep(fwd_df[te_loc], 0)))
            pr[te_loc] = expit(off_r + m.predict(prep(rev_df[te_loc], 0)))
        oof_seeds[si] = 0.5 * (pf + pr) if agg == "mean" else np.sqrt(0.5 * (pf**2 + pr**2))
    return log_experiment(exp_id, name, "catboost_parsim", f"{len(all_cols)}f", f"logit/RMSE/mt={multitask}/agg={agg}", oof_seeds.mean(0), time.time() - t0)

CB_NUM = ["length", "up_hp_dist", "up_hp_len", "up_run2", "dn_run2", "gc_10", "pos_in_read", "dist_to_read_end", "prev_run_len", "next_run_len"]
CB_CAT = ["base_str", "up1", "dn1", "up2", "dn2", "motif_up1_b_dn1", "motif_b_dn2", "motif_up2_b"]
run_cb_parsimonious("E25_cb_parsim_mt", "CatBoost parsimonious+motifs (MT)", CB_NUM, CB_CAT, "blood", depth=4, l2=10.0)
run_cb_parsimonious("E25b_cb_parsim_mt_d5", "CatBoost parsim+motifs d5 l2=15 (MT)", CB_NUM, CB_CAT, "blood", depth=5, l2=15.0)

# ---- 4. Non-tree families: Ridge / ElasticNet / Huber / MLP / SVR on positional motifs + physics ----
LIN_NUM = [
    "length", "up_hp_dist", "up_hp_len", "up_run2", "dn_run2", "gc_10", "gc_up5", "gc_dn5",
    "pos_in_read", "dist_to_read_end", "rel_pos_read", "prev_run_len", "next_run_len",
    "flow_index", "flow_gap_before", "flow_gap_after", "prev_same_dist", "next_same_dist",
    "up_phasing_bases", "dg_up10", "dg_dn10", "gc_skew_up10", "gc_skew_dn10", "hairpin_local",
]
LIN_CAT = ["base_str", "up1", "dn1", "up2", "dn2", "up3", "dn3", "motif_up1_b_dn1", "motif_b_dn2", "motif_up2_b"]

def run_sklearn_strand(exp_id, name, family, estimator_fn, multitask="blood", agg="mean"):
    t0 = time.time()
    oof_seeds = np.zeros((len(SEEDS), len(df)))
    for si, seed in enumerate(SEEDS):
        folds = get_amplicon_folds(df["amplicon_id"], seed, N_FOLDS)
        pf, pr = np.zeros(len(df)), np.zeros(len(df))
        for f in range(N_FOLDS):
            tr_loc, te_loc = folds != f, folds == f
            tr = make_train_strand(tr_loc, multitask)
            y_tr = logit(np.clip(tr["_y"].values, EPS, 1 - EPS))
            off_tr, off_f, off_r = fit_offset(tr, fwd_df[te_loc], rev_df[te_loc], y_tr, "linear_src" if multitask == "blood" else "linear")

            num_use = list(LIN_NUM) + (["_src"] if multitask == "blood" else [])
            def prep(d, src_val=None):
                X = d[LIN_NUM + LIN_CAT].copy()
                for c in LIN_CAT:
                    X[c] = X[c].astype(str)
                if multitask == "blood":
                    X["_src"] = float(src_val) if src_val is not None else d["_src"].astype(float).values
                return X

            pre = ColumnTransformer([
                ("num", StandardScaler(), num_use),
                ("cat", OneHotEncoder(handle_unknown="ignore", min_frequency=5), LIN_CAT),
            ])
            pipe = Pipeline([("pre", pre), ("est", estimator_fn(seed * 10 + f))])
            pipe.fit(prep(tr), y_tr - off_tr)
            pf[te_loc] = expit(off_f + pipe.predict(prep(fwd_df[te_loc], 0)))
            pr[te_loc] = expit(off_r + pipe.predict(prep(rev_df[te_loc], 0)))
        oof_seeds[si] = 0.5 * (pf + pr) if agg == "mean" else np.sqrt(0.5 * (pf**2 + pr**2))
    return log_experiment(exp_id, name, family, "lin_phys+motifs", f"logit/mt={multitask}/agg={agg}", oof_seeds.mean(0), time.time() - t0)

run_sklearn_strand("E30_ridge_motifs", "Ridge(alpha=50) motifs+physics (MT)", "ridge", lambda s: Ridge(alpha=50.0))
run_sklearn_strand("E30b_ridge_a200", "Ridge(alpha=200) motifs+physics (MT)", "ridge", lambda s: Ridge(alpha=200.0))
run_sklearn_strand("E31_elastic_motifs", "ElasticNet motifs+physics (MT)", "elastic", lambda s: ElasticNet(alpha=0.01, l1_ratio=0.2, max_iter=2000))
run_sklearn_strand("E32_huber_motifs", "HuberRegressor motifs+physics (MT)", "huber", lambda s: HuberRegressor(alpha=50.0, max_iter=500))
run_sklearn_strand("E33_svr_rbf", "SVR(RBF, C=1.0) motifs+physics (MT)", "svr", lambda s: SVR(C=1.0, epsilon=0.1))
run_sklearn_strand("E34_mlp_motifs", "MLP(32,16) alpha=2.0 motifs+phys (MT)", "mlp", lambda s: MLPRegressor(hidden_layer_sizes=(32, 16), alpha=2.0, max_iter=300, early_stopping=True, random_state=s))
