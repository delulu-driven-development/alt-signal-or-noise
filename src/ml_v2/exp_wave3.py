"""Wave 3: Deep dive on winning Ion Torrent carry-forward/flow/phasing physics, short-run specialists, diverse model families, and strict nested ensembling."""

import time
import warnings
warnings.filterwarnings("ignore")

import lightgbm as lgb
import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from scipy.special import expit, logit
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import ExtraTreesRegressor, RandomForestRegressor
from sklearn.kernel_ridge import KernelRidge
from sklearn.linear_model import Ridge
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.svm import SVR

from src.ml_v2.features_v2 import build_all_strand_features
from src.ml_v2.protocol import (
    N_FOLDS, OOF_DIR, SEEDS, get_amplicon_folds, load_dataset, load_strand_targets, log_experiment,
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
CAT_BASE = {"base", "up1", "dn1", "up2", "dn2", "up3", "dn3"}
FLOW_FEATS = ["flow_index", "flow_gap_before", "flow_gap_after", "prev_same_dist", "next_same_dist"]
CARRY_INV = ["prev_same_dist", "next_same_dist", "prev_same_len", "next_same_len"]  # flow-order invariant!
PHASING = ["up_phasing_bases", "up_phasing_sq", "up_phasing_cnt"]
PHYS_WIN = COMPACT9 + FLOW_FEATS + ["prev_same_len", "next_same_len", "up_phasing_bases"]

LGB_PARSIM = dict(
    n_estimators=300, learning_rate=0.03, num_leaves=4, min_child_samples=30,
    subsample=0.8, subsample_freq=1, colsample_bytree=0.8, reg_lambda=2.0,
    n_jobs=8, verbose=-1,
)


def make_train_strand(tr_loc, multitask="none", max_len=99):
    tr_s = pd.concat([fwd_df[tr_loc], rev_df[tr_loc]], ignore_index=True)
    tr_s = tr_s[tr_s["length"] <= max_len].copy()
    if multitask == "none":
        t = tr_s[tr_s["med_tumor"].notna()].copy()
        t["_y"] = t["med_tumor"].values
        t["_src"] = 0
        return t
    elif multitask == "blood":
        t1 = tr_s[tr_s["med_tumor"].notna()].copy(); t1["_y"] = t1["med_tumor"].values; t1["_src"] = 0
        t2 = tr_s[tr_s["med_blood"].notna()].copy(); t2["_y"] = t2["med_blood"].values; t2["_src"] = 1
        return pd.concat([t1, t2], ignore_index=True)
    raise ValueError(multitask)


def fit_offset(tr_df, te_f, te_r, y_tr, multitask="none"):
    L = tr_df["length"].to_numpy(float)
    if multitask == "none":
        b, a = np.polyfit(L, y_tr, 1)
        return (a + b * L, a + b * te_f["length"].to_numpy(float), a + b * te_r["length"].to_numpy(float))
    S = tr_df["_src"].to_numpy(float)
    X = np.column_stack([np.ones(len(L)), L, S])
    coef, *_ = np.linalg.lstsq(X, y_tr, rcond=None)
    return (coef[0] + coef[1] * L + coef[2] * S,
            coef[0] + coef[1] * te_f["length"].to_numpy(float),
            coef[0] + coef[1] * te_r["length"].to_numpy(float))


def run_lgb(exp_id, name, feat_cols, multitask="none", objective="regression",
            params=None, target_tf="logit", agg="mean", max_len_train=99, notes=""):
    t0 = time.time()
    p = dict(LGB_PARSIM)
    if params:
        p.update(params)
    cat_cols = [c for c in feat_cols if c in CAT_BASE]
    oof_seeds = np.zeros((len(SEEDS), len(df)))
    for si, seed in enumerate(SEEDS):
        folds = get_amplicon_folds(df["amplicon_id"], seed, N_FOLDS)
        pf, pr = np.zeros(len(df)), np.zeros(len(df))
        for f in range(N_FOLDS):
            tr_loc, te_loc = folds != f, folds == f
            tr = make_train_strand(tr_loc, multitask, max_len=max_len_train)
            if target_tf == "logit":
                y_tr = logit(np.clip(tr["_y"].values, EPS, 1 - EPS))
                inv = expit
            elif target_tf == "log":
                y_tr = np.log(np.clip(tr["_y"].values, EPS, 1.0))
                inv = lambda z: np.clip(np.exp(z), 0.0, 1.0)
            off_tr, off_f, off_r = fit_offset(tr, fwd_df[te_loc], rev_df[te_loc], y_tr, multitask)

            def prep(d, src_val=None):
                X = d[feat_cols].copy()
                for c in cat_cols:
                    X[c] = pd.Categorical(X[c], categories=[0, 1, 2, 3, 4])
                if multitask == "blood":
                    X["_src"] = d["_src"].values if src_val is None else src_val
                return X

            m = lgb.LGBMRegressor(objective=objective, random_state=seed * 10 + f, **p)
            m.fit(prep(tr), y_tr - off_tr, categorical_feature=cat_cols)
            pf[te_loc] = inv(off_f + m.predict(prep(fwd_df[te_loc], 0)))
            pr[te_loc] = inv(off_r + m.predict(prep(rev_df[te_loc], 0)))
        if agg == "mean":
            oof_seeds[si] = 0.5 * (pf + pr)
        elif agg == "rms":
            oof_seeds[si] = np.sqrt(0.5 * (pf**2 + pr**2))
        elif agg == "p3":
            oof_seeds[si] = (0.5 * (pf**3 + pr**3)) ** (1 / 3)
        elif agg == "max":
            oof_seeds[si] = np.maximum(pf, pr)
    return log_experiment(exp_id, name, "lgbm_v2", f"{len(feat_cols)}f", f"{target_tf}/{objective}/mt={multitask}/agg={agg}", oof_seeds.mean(0), time.time() - t0, notes)


# ---- 1. Decompose the E24b_add_flow breakthrough ----
run_lgb("E40_flow_tumor_l2", "Compact9 + flow (tumor-only L2)", COMPACT9 + FLOW_FEATS, "none", "regression")
run_lgb("E41_carry_inv_mt_l2", "Compact9 + carry-forward inv (MT L2)", COMPACT9 + CARRY_INV, "blood", "regression")
run_lgb("E42_flow_phasing_mt_l2", "Compact9 + flow + phasing (MT L2)", PHYS_WIN, "blood", "regression")
run_lgb("E43_flow_phasing_tumor_l2", "Compact9 + flow + phasing (tumor L2)", PHYS_WIN, "none", "regression")
run_lgb("E44_flow_mt_l2_rms", "Compact9 + flow (MT L2, RMS agg)", COMPACT9 + FLOW_FEATS, "blood", "regression", agg="rms")
run_lgb("E45_flow_mt_l2_p3", "Compact9 + flow (MT L2, p=3 agg)", COMPACT9 + FLOW_FEATS, "blood", "regression", agg="p3")
run_lgb("E46_flow_mt_log_l2", "Compact9 + flow (MT log-target L2)", COMPACT9 + FLOW_FEATS, "blood", "regression", target_tf="log")
run_lgb("E47_flow_mt_l2_nl6", "Compact9 + flow (MT L2, leaves=6)", COMPACT9 + FLOW_FEATS, "blood", "regression", params=dict(num_leaves=6, min_child_samples=25, reg_lambda=3.0))
run_lgb("E48_flow_mt_l2_nl3", "Compact9 + flow (MT L2, leaves=3)", COMPACT9 + FLOW_FEATS, "blood", "regression", params=dict(num_leaves=3, min_child_samples=35, reg_lambda=3.0))
run_lgb("E49_short_spec_flow_mt", "Short-run specialist (L<=5 train, MT)", COMPACT9 + FLOW_FEATS, "blood", "regression", max_len_train=5, notes="Trained only on 3-5 bp; linear offset extrapolates >=6")

# ---- 2. Diverse model families on the winning physics features ----
def run_sk(exp_id, name, family, feat_num, feat_cat, est_fn, multitask="blood", agg="mean"):
    t0 = time.time()
    oof_seeds = np.zeros((len(SEEDS), len(df)))
    for si, seed in enumerate(SEEDS):
        folds = get_amplicon_folds(df["amplicon_id"], seed, N_FOLDS)
        pf, pr = np.zeros(len(df)), np.zeros(len(df))
        for f in range(N_FOLDS):
            tr_loc, te_loc = folds != f, folds == f
            tr = make_train_strand(tr_loc, multitask)
            y_tr = logit(np.clip(tr["_y"].values, EPS, 1 - EPS))
            off_tr, off_f, off_r = fit_offset(tr, fwd_df[te_loc], rev_df[te_loc], y_tr, multitask)
            num_use = list(feat_num) + (["_src"] if multitask == "blood" else [])

            def prep(d, src_val=None):
                X = d[feat_num + feat_cat].copy()
                for c in feat_cat:
                    X[c] = X[c].astype(str)
                if multitask == "blood":
                    X["_src"] = float(src_val) if src_val is not None else d["_src"].astype(float).values
                return X

            pre = ColumnTransformer([
                ("num", StandardScaler(), num_use),
                ("cat", OneHotEncoder(handle_unknown="ignore", min_frequency=5), feat_cat),
            ])
            pipe = Pipeline([("pre", pre), ("est", est_fn(seed * 10 + f))])
            pipe.fit(prep(tr), y_tr - off_tr)
            pf[te_loc] = expit(off_f + pipe.predict(prep(fwd_df[te_loc], 0)))
            pr[te_loc] = expit(off_r + pipe.predict(prep(rev_df[te_loc], 0)))
        oof_seeds[si] = 0.5 * (pf + pr) if agg == "mean" else np.sqrt(0.5 * (pf**2 + pr**2))
    return log_experiment(exp_id, name, family, f"{len(feat_num)+len(feat_cat)}f", f"logit/mt={multitask}/agg={agg}", oof_seeds.mean(0), time.time() - t0)

SK_NUM = ["length", "up_hp_dist", "up_hp_len", "up_run2", "dn_run2", "gc_10",
          "flow_index", "flow_gap_before", "flow_gap_after", "prev_same_dist", "next_same_dist",
          "prev_same_len", "next_same_len", "up_phasing_bases", "pos_in_read", "dist_to_read_end"]
SK_CAT = ["base_str", "up1", "dn1", "up2", "dn2", "motif_up1_b_dn1", "motif_b_dn2", "motif_up2_b"]

run_sk("E50_svr_phys_c1", "SVR(RBF, C=1.0) win_phys+motifs (MT)", "svr", SK_NUM, SK_CAT, lambda s: SVR(C=1.0, epsilon=0.1))
run_sk("E51_svr_phys_c05", "SVR(RBF, C=0.5) win_phys+motifs (MT)", "svr", SK_NUM, SK_CAT, lambda s: SVR(C=0.5, epsilon=0.1))
run_sk("E52_svr_phys_c2", "SVR(RBF, C=2.0) win_phys+motifs (MT)", "svr", SK_NUM, SK_CAT, lambda s: SVR(C=2.0, epsilon=0.15))
run_sk("E53_krr_rbf", "KernelRidge(RBF, alpha=5) win_phys (MT)", "krr", SK_NUM, SK_CAT, lambda s: KernelRidge(alpha=5.0, kernel="rbf"))
run_sk("E54_et_phys", "ExtraTrees(d=8, leaf=15) win_phys (MT)", "extratrees", SK_NUM, ["base_str", "up1", "dn1", "up2", "dn2"],
       lambda s: ExtraTreesRegressor(n_estimators=300, max_depth=8, min_samples_leaf=15, random_state=s, n_jobs=8))
run_sk("E55_rf_phys", "RandomForest(d=8, leaf=15) win_phys (MT)", "rf", SK_NUM, ["base_str", "up1", "dn1", "up2", "dn2"],
       lambda s: RandomForestRegressor(n_estimators=300, max_depth=8, min_samples_leaf=15, random_state=s, n_jobs=8))

# ---- 3. Regularized CatBoost on winning flow+phasing features ----
t0 = time.time()
CB_NUM = ["length", "up_hp_dist", "up_hp_len", "up_run2", "dn_run2", "gc_10",
          "flow_index", "flow_gap_before", "flow_gap_after", "prev_same_dist", "next_same_dist", "up_phasing_bases"]
CB_CAT = ["base_str", "up1", "dn1"]
oof_cb = np.zeros((len(SEEDS), len(df)))
for si, seed in enumerate(SEEDS):
    folds = get_amplicon_folds(df["amplicon_id"], seed, N_FOLDS)
    pf, pr = np.zeros(len(df)), np.zeros(len(df))
    for f in range(N_FOLDS):
        tr_loc, te_loc = folds != f, folds == f
        tr = make_train_strand(tr_loc, "blood")
        y_tr = logit(np.clip(tr["_y"].values, EPS, 1 - EPS))
        off_tr, off_f, off_r = fit_offset(tr, fwd_df[te_loc], rev_df[te_loc], y_tr, "blood")
        def prep(d, sv=None):
            X = d[CB_NUM + CB_CAT].copy()
            for c in CB_CAT: X[c] = X[c].astype(str)
            X["_src"] = str(sv) if sv is not None else d["_src"].astype(str).values
            return X
        m = CatBoostRegressor(iterations=500, learning_rate=0.03, depth=4, l2_leaf_reg=12.0,
                              random_seed=seed * 10 + f, thread_count=8, verbose=0)
        m.fit(prep(tr), y_tr - off_tr, cat_features=CB_CAT + ["_src"])
        pf[te_loc] = expit(off_f + m.predict(prep(fwd_df[te_loc], 0)))
        pr[te_loc] = expit(off_r + m.predict(prep(rev_df[te_loc], 0)))
    oof_cb[si] = 0.5 * (pf + pr)
log_experiment("E56_cb_flow_mt", "CatBoost(d=4,l2=12) flow+phasing (MT)", "catboost_v2", f"{len(CB_NUM)+len(CB_CAT)}f", "logit/RMSE/mt=blood/agg=mean", oof_cb.mean(0), time.time() - t0)
