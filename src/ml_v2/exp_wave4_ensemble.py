"""Wave 4: Focused refinements + Diverse Multi-Family Ensembles + Strict Nested Amplicon-Grouped CV + Bootstrap Significance."""

import time
import warnings
warnings.filterwarnings("ignore")

import lightgbm as lgb
import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from scipy.special import expit, logit
from scipy.stats import rankdata
from sklearn.compose import ColumnTransformer
from sklearn.metrics import average_precision_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.svm import SVR

from src.ml_v2.features_v2 import build_all_strand_features
from src.ml_v2.protocol import (
    FIG_DIR, N_FOLDS, OOF_DIR, OUT, RES, SEEDS, bootstrap_diff, evaluate_predictions,
    get_amplicon_folds, load_dataset, load_strand_targets, log_experiment,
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
FLOW_FEATS = ["flow_index", "flow_gap_before", "flow_gap_after", "prev_same_dist", "next_same_dist"]
PHASING = ["up_phasing_bases", "up_phasing_sq", "up_phasing_cnt"]
CAT_BASE = {"base", "up1", "dn1", "up2", "dn2"}

SK_NUM = ["length", "up_hp_dist", "up_hp_len", "up_run2", "dn_run2", "gc_10",
          "flow_index", "flow_gap_before", "flow_gap_after", "prev_same_dist", "next_same_dist",
          "prev_same_len", "next_same_len", "up_phasing_bases", "pos_in_read", "dist_to_read_end"]
SK_CAT = ["base_str", "up1", "dn1", "up2", "dn2", "motif_up1_b_dn1", "motif_b_dn2", "motif_up2_b"]
SK_NUM_SLIM = ["length", "up_hp_dist", "up_hp_len", "up_run2", "dn_run2", "gc_10",
               "flow_index", "flow_gap_before", "flow_gap_after", "prev_same_dist", "next_same_dist", "up_phasing_bases"]
SK_CAT_SLIM = ["base_str", "up1", "dn1"]


def make_train(tr_loc, multitask="blood"):
    tr_s = pd.concat([fwd_df[tr_loc], rev_df[tr_loc]], ignore_index=True)
    if multitask == "none":
        t = tr_s[tr_s["med_tumor"].notna()].copy(); t["_y"] = t["med_tumor"].values; t["_src"] = 0
        return t
    t1 = tr_s[tr_s["med_tumor"].notna()].copy(); t1["_y"] = t1["med_tumor"].values; t1["_src"] = 0
    t2 = tr_s[tr_s["med_blood"].notna()].copy(); t2["_y"] = t2["med_blood"].values; t2["_src"] = 1
    return pd.concat([t1, t2], ignore_index=True)


def fit_offset(tr_df, te_f, te_r, y_tr, multitask="blood"):
    L = tr_df["length"].to_numpy(float)
    if multitask == "none":
        b, a = np.polyfit(L, y_tr, 1)
        return a + b * L, a + b * te_f["length"].to_numpy(float), a + b * te_r["length"].to_numpy(float)
    S = tr_df["_src"].to_numpy(float)
    coef, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(L)), L, S]), y_tr, rcond=None)
    return (coef[0] + coef[1] * L + coef[2] * S,
            coef[0] + coef[1] * te_f["length"].to_numpy(float),
            coef[0] + coef[1] * te_r["length"].to_numpy(float))


# ---- 1. Targeted refinements ----
# E60: Compact9 + flow (tumor-only, leaves=6)
def run_lgb_ref(exp_id, name, cols, mt, params):
    t0 = time.time()
    cats = [c for c in cols if c in CAT_BASE]
    oof = np.zeros((len(SEEDS), len(df)))
    for si, seed in enumerate(SEEDS):
        folds = get_amplicon_folds(df["amplicon_id"], seed, N_FOLDS)
        pf, pr = np.zeros(len(df)), np.zeros(len(df))
        for f in range(N_FOLDS):
            tr_loc, te_loc = folds != f, folds == f
            tr = make_train(tr_loc, mt)
            y_tr = logit(np.clip(tr["_y"].values, EPS, 1 - EPS))
            off_tr, off_f, off_r = fit_offset(tr, fwd_df[te_loc], rev_df[te_loc], y_tr, mt)
            def prep(d, sv=None):
                X = d[cols].copy()
                for c in cats: X[c] = pd.Categorical(X[c], categories=[0, 1, 2, 3, 4])
                if mt == "blood": X["_src"] = d["_src"].values if sv is None else sv
                return X
            m = lgb.LGBMRegressor(objective="regression", random_state=seed * 10 + f, n_jobs=8, verbose=-1, **params)
            m.fit(prep(tr), y_tr - off_tr, categorical_feature=cats)
            pf[te_loc] = expit(off_f + m.predict(prep(fwd_df[te_loc], 0)))
            pr[te_loc] = expit(off_r + m.predict(prep(rev_df[te_loc], 0)))
        oof[si] = 0.5 * (pf + pr)
    return log_experiment(exp_id, name, "lgbm_v2", f"{len(cols)}f", f"logit/L2/mt={mt}", oof.mean(0), time.time() - t0)

run_lgb_ref("E60_flow_tumor_nl6", "Compact9 + flow (tumor-only, leaves=6)", COMPACT9 + FLOW_FEATS, "none",
            dict(n_estimators=300, learning_rate=0.03, num_leaves=6, min_child_samples=25, subsample=0.8, subsample_freq=1, colsample_bytree=0.8, reg_lambda=3.0))

# E61: SVR slim (only Compact9 + flow + phasing, no high-cardinality motifs)
t0 = time.time()
oof_svr_slim = np.zeros((len(SEEDS), len(df)))
for si, seed in enumerate(SEEDS):
    folds = get_amplicon_folds(df["amplicon_id"], seed, N_FOLDS)
    pf, pr = np.zeros(len(df)), np.zeros(len(df))
    for f in range(N_FOLDS):
        tr_loc, te_loc = folds != f, folds == f
        tr = make_train(tr_loc, "blood")
        y_tr = logit(np.clip(tr["_y"].values, EPS, 1 - EPS))
        off_tr, off_f, off_r = fit_offset(tr, fwd_df[te_loc], rev_df[te_loc], y_tr, "blood")
        def prep(d, sv=None):
            X = d[SK_NUM_SLIM + SK_CAT_SLIM].copy()
            for c in SK_CAT_SLIM: X[c] = X[c].astype(str)
            X["_src"] = float(sv) if sv is not None else d["_src"].astype(float).values
            return X
        pre = ColumnTransformer([("num", StandardScaler(), SK_NUM_SLIM + ["_src"]), ("cat", OneHotEncoder(handle_unknown="ignore"), SK_CAT_SLIM)])
        pipe = Pipeline([("pre", pre), ("est", SVR(C=1.0, epsilon=0.1))])
        pipe.fit(prep(tr), y_tr - off_tr)
        pf[te_loc] = expit(off_f + pipe.predict(prep(fwd_df[te_loc], 0)))
        pr[te_loc] = expit(off_r + pipe.predict(prep(rev_df[te_loc], 0)))
    oof_svr_slim[si] = 0.5 * (pf + pr)
log_experiment("E61_svr_slim_mt", "SVR(RBF, C=1.0) slim flow+phasing (MT)", "svr", f"{len(SK_NUM_SLIM)+len(SK_CAT_SLIM)}f", "logit/mt=blood", oof_svr_slim.mean(0), time.time() - t0)

# ---- 2. Zero-tuning Multi-Family Ensembles (from saved leak-free OOFs on exact same folds) ----
def load_oof(eid):
    from src.ml_v2.protocol import aligned_scores
    return aligned_scores(OOF_DIR / f"{eid}.tsv", df.hp_id_ml)

def to_logit(p):
    return logit(np.clip(p, 1e-4, 1 - 1e-4))

def norm_z(x):
    return (x - x.mean()) / (x.std() + 1e-12)

p_lgb_flow = load_oof("E47_flow_mt_l2_nl6")
p_lgb_tum  = load_oof("E40_flow_tumor_l2")
p_lgb_ph   = load_oof("E24c_add_phasing")
p_lgb_cmp  = load_oof("E21_cmp9_l2")
p_svr      = load_oof("E50_svr_phys_c1")
p_svr_slim = load_oof("E61_svr_slim_mt")
p_cb       = load_oof("E56_cb_flow_mt")

# Zero-tuning equal-weight blends (zero meta-overfitting possible!)
ens_prob_3 = (p_lgb_flow + p_svr + p_cb) / 3.0
log_experiment("E70_ens3_prob_eq", "Ensemble-3 equal prob (LGB+SVR+CB)", "ensemble_eq", "multi_family", "prob_mean", ens_prob_3, 0.0, "Zero-tuning equal weights")

ens_logit_3 = expit((to_logit(p_lgb_flow) + to_logit(p_svr) + to_logit(p_cb)) / 3.0)
log_experiment("E71_ens3_logit_eq", "Ensemble-3 equal logit (LGB+SVR+CB)", "ensemble_eq", "multi_family", "logit_mean", ens_logit_3, 0.0, "Zero-tuning equal weights on logit scale")

ens_prob_4 = (p_lgb_flow + p_lgb_ph + p_svr + p_cb) / 4.0
log_experiment("E72_ens4_prob_eq", "Ensemble-4 equal prob (2LGB+SVR+CB)", "ensemble_eq", "multi_family", "prob_mean", ens_prob_4, 0.0, "Zero-tuning equal weights")

ens_logit_4 = expit((to_logit(p_lgb_flow) + to_logit(p_lgb_ph) + to_logit(p_svr) + to_logit(p_cb)) / 4.0)
log_experiment("E73_ens4_logit_eq", "Ensemble-4 equal logit (2LGB+SVR+CB)", "ensemble_eq", "multi_family", "logit_mean", ens_logit_4, 0.0, "Zero-tuning equal weights on logit scale")

ens_prob_5 = (p_lgb_flow + p_lgb_cmp + p_lgb_ph + p_svr + p_cb) / 5.0
log_experiment("E74_ens5_prob_eq", "Ensemble-5 equal prob (3LGB+SVR+CB)", "ensemble_eq", "multi_family", "prob_mean", ens_prob_5, 0.0, "Zero-tuning equal weights")

ens_logit_5 = expit((to_logit(p_lgb_flow) + to_logit(p_lgb_cmp) + to_logit(p_lgb_ph) + to_logit(p_svr) + to_logit(p_cb)) / 5.0)
log_experiment("E75_ens5_logit_eq", "Ensemble-5 equal logit (3LGB+SVR+CB)", "ensemble_eq", "multi_family", "logit_mean", ens_logit_5, 0.0, "Zero-tuning equal weights on logit scale")

ens_2_best = 0.5 * p_lgb_flow + 0.5 * p_svr
log_experiment("E76_ens2_lgb_svr", "Ensemble-2 equal prob (LGB_flow+SVR)", "ensemble_eq", "multi_family", "prob_mean", ens_2_best, 0.0, "Top 2 diverse families")

ens_2_logit = expit(0.5 * to_logit(p_lgb_flow) + 0.5 * to_logit(p_svr))
log_experiment("E77_ens2_lgb_svr_logit", "Ensemble-2 equal logit (LGB_flow+SVR)", "ensemble_eq", "multi_family", "logit_mean", ens_2_logit, 0.0, "Top 2 diverse families on logit scale")

# E78 refits all five learners inside every outer training partition.
from src.ml_v2.nested import stack_fold


def base_predictions(fit, hold, seed):
    """Predict paired strands, returning one logit per learner per held-out locus."""
    forward,reverse = fwd_df[hold],rev_df[hold]
    out=[]
    for mode,cols,leaves in [('blood',COMPACT9+FLOW_FEATS,6), ('none',COMPACT9,4),
                             ('blood',COMPACT9+PHASING,4), ('blood',None,0), ('blood',None,-1)]:
        tr = make_train(fit,mode)
        y = logit(np.clip(tr["_y"].values,EPS,1-EPS))
        offset,of,orr = fit_offset(tr,forward,reverse,y,mode)
        def features(frame, train=False):
            if cols:
                x=frame[cols].copy()
                for c in set(cols)&CAT_BASE:
                    x[c]=pd.Categorical(x[c],categories=range(5))
            else:
                num,cat = (SK_NUM,SK_CAT) if leaves==0 else (SK_NUM_SLIM,SK_CAT_SLIM)
                x=frame[num+cat].copy()
                for c in cat:
                    x[c]=x[c].astype(str)
            if mode=='blood':
                x['_src']=frame['_src'].values if train else 0
                if leaves==-1:
                    x['_src']=x['_src'].astype(str)
            return x
        if cols:
            model=lgb.LGBMRegressor(n_estimators=300, learning_rate=.03,num_leaves=leaves,
                min_child_samples=25 if leaves==6 else 30,subsample=.8,subsample_freq=1,
                colsample_bytree=.8,reg_lambda=3 if leaves==6 else 1,random_state=seed,
                n_jobs=2,verbose=-1)
        elif leaves==0:
            transform=ColumnTransformer([('num', StandardScaler(), SK_NUM+['_src']),
                ('cat',OneHotEncoder(handle_unknown='ignore',min_frequency=5),SK_CAT)])
            model=Pipeline([('pre',transform),('svr',SVR(C=1.,epsilon=.1))])
        else:
            model=CatBoostRegressor(iterations=500,learning_rate=.03,depth=4,l2_leaf_reg=12,
                random_seed=seed,thread_count=3,verbose=0,allow_writing_files=False,
                cat_features=SK_CAT_SLIM+['_src'])
        model.fit(features(tr,True),y-offset)
        out.append(to_logit((expit(of+model.predict(features(forward)))+
                             expit(orr+model.predict(features(reverse))))/2))
    return np.column_stack(out)


t0=time.time()
oof_stack=np.zeros((len(SEEDS),len(df)))
weights_all=[]
for si,seed in enumerate(SEEDS):
    groups=df.amplicon_id
    folds=get_amplicon_folds(groups,seed,N_FOLDS)
    for f in range(N_FOLDS):
        hold=folds==f
        pred,w=stack_fold(groups,to_logit(df.noise_tumor.values),hold,base_predictions,seed*10+f)
        weights_all.append(w)
        oof_stack[si,hold]=pred
mean_w=np.mean(weights_all,axis=0)
log_experiment("E78_stack5_nested", "3-inner-fold Simplex Stack (3LGB+SVR+CB)", "stack_nested", "multi_family", "nested_logit_mse",
               oof_stack.mean(0), time.time() - t0, f"mean weights={[round(x,2) for x in mean_w]}")

# ---- 4. Bootstrap Significance of Final Candidate vs Baselines ----
# Pick the cleanest, strongest zero-overfitting winner from E70-E78
log = pd.read_table(OUT / "experiment_log.tsv")
# Evaluate significance of E75_ens5_logit_eq, E76_ens2_lgb_svr, E74_ens5_prob_eq, E47_flow_mt_l2_nl6, E50_svr_phys_c1
print("\n=== PAIRED AMPLICON-CLUSTER BOOTSTRAP SIGNIFICANCE (1,000 draws) ===")
sig_rows = []
base_len = df["length"].values.astype(float)
base_cmp = df["pred_compact"].values
short_mask = (df["length"] <= 5).values

for eid in ["E47_flow_mt_l2_nl6", "E50_svr_phys_c1", "E71_ens3_logit_eq", "E74_ens5_prob_eq", "E75_ens5_logit_eq", "E76_ens2_lgb_svr", "E78_stack5_nested"]:
    sc = load_oof(eid)
    for bname, bscore in [("H1_length", base_len), ("E02_base_compact", base_cmp)]:
        for scope, mask in [("all_1392", None), ("short_3_5bp", short_mask)]:
            d = bootstrap_diff(sc, bscore, mask=mask, n_boot=1000)
            d.update(model=eid, baseline=bname, scope=scope)
            sig_rows.append(d)
SIG = pd.DataFrame(sig_rows)
SIG.to_csv(OUT / "significance_vs_baselines.tsv", sep="\t", index=False)
print(SIG[SIG.baseline == "E02_base_compact"][["model", "scope", "delta_ap", "delta_ap_lo", "delta_ap_hi", "p_ap", "delta_auc", "p_auc", "delta_h20", "delta_h50"]].round(4).to_string(index=False))
print("\nvs H1_length:")
print(SIG[(SIG.baseline == "H1_length") & (SIG.model.isin(["E74_ens5_prob_eq", "E75_ens5_logit_eq", "E76_ens2_lgb_svr"]))][["model", "scope", "delta_ap", "delta_ap_lo", "delta_ap_hi", "p_ap", "delta_auc", "p_auc", "delta_h20", "delta_h50"]].round(4).to_string(index=False))
