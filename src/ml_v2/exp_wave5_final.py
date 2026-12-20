"""Wave 5: Final Multi-Family Ensemble with E61_svr_slim_mt, Strict Significance, Final Production Model, and Presentation Figures."""

import time
import warnings
warnings.filterwarnings("ignore")

import joblib
import lightgbm as lgb
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from catboost import CatBoostRegressor
from scipy.special import expit, logit
from sklearn.compose import ColumnTransformer
from sklearn.metrics import precision_recall_curve
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.svm import SVR

from src.ml_v2.features_v2 import build_all_strand_features
from src.ml_v2.protocol import (
    FIG_DIR, N_FOLDS, OOF_DIR, OUT, SEEDS, bootstrap_diff, evaluate_predictions,
    get_amplicon_folds, load_dataset, load_strand_targets, log_experiment, tie_aware_hits_at_k,
)

EPS = 1e-3
df = load_dataset()
short_mask = (df["length"] <= 5).values
base_len = df["length"].values.astype(float)
base_cmp = df["pred_compact"].values

def load_oof(eid):
    from src.ml_v2.protocol import aligned_scores
    return aligned_scores(OOF_DIR / f"{eid}.tsv", df.hp_id_ml)

def to_logit(p):
    return logit(np.clip(p, 1e-4, 1 - 1e-4))

p_svr_slim = load_oof("E61_svr_slim_mt")
p_lgb_flow = load_oof("E47_flow_mt_l2_nl6")
p_lgb_ph   = load_oof("E24c_add_phasing")
p_cb_flow  = load_oof("E56_cb_flow_mt")

# Zero-tuning equal-weight multi-family ensembles featuring E61_svr_slim_mt
e80 = (p_svr_slim + p_lgb_flow) / 2.0
log_experiment("E80_ens2_svrslim_lgbflow", "Final Ens-2 prob (SVR_slim + LGB_flow)", "ensemble_v2", "flow+phasing_15f", "prob_mean_eq", e80, 0.0, "Zero-tuning equal weight")

e81 = expit((to_logit(p_svr_slim) + to_logit(p_lgb_flow)) / 2.0)
log_experiment("E81_ens2_svrslim_lgbflow_lgt", "Final Ens-2 logit (SVR_slim + LGB_flow)", "ensemble_v2", "flow+phasing_15f", "logit_mean_eq", e81, 0.0, "Zero-tuning equal weight")

e82 = (p_svr_slim + p_lgb_flow + p_cb_flow) / 3.0
log_experiment("E82_ens3_svrslim_lgb_cb", "Final Ens-3 prob (SVR + LGB + CB)", "ensemble_v2", "flow+phasing_15f", "prob_mean_eq", e82, 0.0, "3 distinct families, zero-tuning")

e83 = expit((to_logit(p_svr_slim) + to_logit(p_lgb_flow) + to_logit(p_cb_flow)) / 3.0)
log_experiment("E83_ens3_svrslim_lgb_cb_lgt", "Final Ens-3 logit (SVR + LGB + CB)", "ensemble_v2", "flow+phasing_15f", "logit_mean_eq", e83, 0.0, "3 distinct families on logit scale")

e84 = expit((to_logit(p_svr_slim) + to_logit(p_lgb_flow) + to_logit(p_lgb_ph) + to_logit(p_cb_flow)) / 4.0)
log_experiment("E84_ens4_v2_final", "Final Ens-4 logit (SVR+2LGB+CB)", "ensemble_v2", "flow+phasing_15f", "logit_mean_eq", e84, 0.0, "Balanced AP + AUC across 3 families")

# ---- Full paired bootstrap significance (1,000 draws) ----
sig_rows = []
for eid in ["E61_svr_slim_mt", "E80_ens2_svrslim_lgbflow", "E82_ens3_svrslim_lgb_cb", "E83_ens3_svrslim_lgb_cb_lgt", "E84_ens4_v2_final"]:
    sc = load_oof(eid)
    for bname, bscore in [("H1_length", base_len), ("E02_base_compact", base_cmp)]:
        for scope, mask in [("all_1392", None), ("short_3_5bp", short_mask)]:
            d = bootstrap_diff(sc, bscore, mask=mask, n_boot=1000)
            d.update(model=eid, baseline=bname, scope=scope)
            sig_rows.append(d)
SIG = pd.DataFrame(sig_rows)
SIG.to_csv(OUT / "final_significance.tsv", sep="\t", index=False)
print("\n=== FINAL SIGNIFICANCE vs E02_base_compact ===")
print(SIG[SIG.baseline == "E02_base_compact"][["model", "scope", "delta_ap", "delta_ap_lo", "delta_ap_hi", "p_ap", "delta_auc", "p_auc", "delta_h20", "delta_h50"]].round(4).to_string(index=False))
print("\n=== FINAL SIGNIFICANCE vs H1_length ===")
print(SIG[SIG.baseline == "H1_length"][["model", "scope", "delta_ap", "delta_ap_lo", "delta_ap_hi", "p_ap", "delta_auc", "p_auc", "delta_h20", "delta_h50"]].round(4).to_string(index=False))

# ---- Detailed final comparison table (All + Short, K=10,20,50,100,200, Rec50/75/80/90) ----
FINAL_ID = "E82_ens3_svrslim_lgb_cb"
cmp_rows = []
for label, sc in [
    ("H1_length (baseline)", base_len),
    ("E02_base_compact (official)", base_cmp),
    ("E47_flow_mt_l2_nl6 (LGBM v2)", p_lgb_flow),
    ("E56_cb_flow_mt (CatBoost v2)", p_cb_flow),
    ("E61_svr_slim_mt (SVR-RBF v2)", p_svr_slim),
    ("E82_ens3_svrslim_lgb_cb (FINAL)", e82),
    ("E84_ens4_v2_final (Ens-4)", e84),
]:
    m = evaluate_predictions(sc, df)
    m["model"] = label
    cmp_rows.append(m)
FCMP = pd.DataFrame(cmp_rows)
FCMP.to_csv(OUT / "final_comparison.tsv", sep="\t", index=False)

# ---- Fit and save the final production 3-family model on all 1,392 loci (tumor + blood multi-task) ----
t0 = time.time()
sf = build_all_strand_features()
st_tgt = load_strand_targets()
sf = sf.merge(st_tgt, left_on=["hp_id_ml", "strand"], right_on=["hp_id", "strand"], how="left")
t1 = sf[sf["med_tumor"].notna()].copy(); t1["_y"] = t1["med_tumor"].values; t1["_src"] = 0
t2 = sf[sf["med_blood"].notna()].copy(); t2["_y"] = t2["med_blood"].values; t2["_src"] = 1
tr = pd.concat([t1, t2], ignore_index=True)
y_tr = logit(np.clip(tr["_y"].values, EPS, 1 - EPS))
L = tr["length"].to_numpy(float)
S = tr["_src"].to_numpy(float)
coef, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(L)), L, S]), y_tr, rcond=None)
off_tr = coef[0] + coef[1] * L + coef[2] * S

COMPACT9 = ["length", "base", "up_hp_dist", "up_hp_len", "up_run2", "dn_run2", "gc_10", "up1", "dn1"]
FLOW_FEATS = ["flow_index", "flow_gap_before", "flow_gap_after", "prev_same_dist", "next_same_dist"]
LGB_COLS = COMPACT9 + FLOW_FEATS
LGB_CATS = ["base", "up1", "dn1"]
SK_NUM = ["length", "up_hp_dist", "up_hp_len", "up_run2", "dn_run2", "gc_10",
          "flow_index", "flow_gap_before", "flow_gap_after", "prev_same_dist", "next_same_dist", "up_phasing_bases"]
SK_CAT = ["base_str", "up1", "dn1"]

# 1. LightGBM
X_lgb = tr[LGB_COLS].copy()
for c in LGB_CATS: X_lgb[c] = pd.Categorical(X_lgb[c], categories=[0, 1, 2, 3, 4])
X_lgb["_src"] = tr["_src"].values
m_lgb = lgb.LGBMRegressor(
    objective="regression", n_estimators=300, learning_rate=0.03, num_leaves=6,
    min_child_samples=25, subsample=0.8, subsample_freq=1, colsample_bytree=0.8,
    reg_lambda=3.0, random_state=42, n_jobs=8, verbose=-1,
).fit(X_lgb, y_tr - off_tr, categorical_feature=LGB_CATS)

# 2. SVR-RBF
X_svr = tr[SK_NUM + SK_CAT].copy()
for c in SK_CAT: X_svr[c] = X_svr[c].astype(str)
X_svr["_src"] = tr["_src"].astype(float).values
pre = ColumnTransformer([("num", StandardScaler(), SK_NUM + ["_src"]), ("cat", OneHotEncoder(handle_unknown="ignore"), SK_CAT)])
m_svr = Pipeline([("pre", pre), ("est", SVR(C=1.0, epsilon=0.1))]).fit(X_svr, y_tr - off_tr)

# 3. CatBoost
X_cb = tr[SK_NUM + SK_CAT].copy()
for c in SK_CAT: X_cb[c] = X_cb[c].astype(str)
X_cb["_src"] = tr["_src"].astype(str).values
m_cb = CatBoostRegressor(
    iterations=500, learning_rate=0.03, depth=4, l2_leaf_reg=12.0,
    random_seed=42, thread_count=8, verbose=0,
).fit(X_cb, y_tr - off_tr, cat_features=SK_CAT + ["_src"])

bundle = dict(
    offset_coef=coef, lgb=m_lgb, svr=m_svr, cb=m_cb,
    lgb_cols=LGB_COLS, lgb_cats=LGB_CATS, sk_num=SK_NUM, sk_cat=SK_CAT,
    model_name="E82_ens3_svrslim_lgb_cb",
)
joblib.dump(bundle, OUT / "final_model_v2.joblib")
print(f"\nSaved final production 3-family model to results/ml_v2/final_model_v2.joblib ({time.time()-t0:.1f}s)")

# ==================== PRESENTATION FIGURES ====================
log = pd.read_table(OUT / "experiment_log.tsv")

# Figure 1: Experiment Trajectory (All AP vs Short AP)
fig, ax = plt.subplots(figsize=(9, 5.5))
colors = {
    "heuristic": "#888888", "lgbm_hybrid": "#1f77b4", "lgbm_strand": "#aec7e8",
    "lgbm_ablation": "#ffbb78", "lgbm_v2": "#ff7f0e", "catboost_motifs": "#c5b0d5",
    "catboost_parsim": "#9467bd", "catboost_v2": "#9467bd", "svr": "#2ca02c",
    "ensemble_eq": "#d62728", "ensemble_v2": "#d92030", "stack_nested": "#8c564b",
}
for fam, grp in log.groupby("family"):
    ax.scatter(grp["all_ap"], grp["short_ap"], label=fam, s=55 if "v2" in fam or fam in ("svr", "lgbm_hybrid") else 35,
               alpha=0.85, color=colors.get(fam, "#999999"), edgecolors="black", linewidths=0.4)
for eid, lbl, dx, dy in [
    ("E00_H1_length", "Length only", 4, 4),
    ("E02_base_compact", "Official baseline\n(compact)", -75, -18),
    ("E47_flow_mt_l2_nl6", "LGBM v2\n(flow+MT)", -65, 8),
    ("E61_svr_slim_mt", "SVR-RBF v2\n(15f flow+MT)", -15, 10),
    ("E82_ens3_svrslim_lgb_cb", "FINAL Ens-3\n(SVR+LGB+CB)", 8, -14),
]:
    r = log[log.exp_id == eid].iloc[0]
    ax.annotate(lbl, (r.all_ap, r.short_ap), xytext=(dx, dy), textcoords="offset points",
                fontsize=8, fontweight="bold" if "FINAL" in lbl or "SVR" in lbl else "normal",
                arrowprops=dict(arrowstyle="-", lw=0.6, color="#444"))
ax.axvline(log[log.exp_id == "E02_base_compact"].all_ap.iloc[0], color="#1f77b4", ls=":", lw=0.9, alpha=0.7)
ax.axhline(log[log.exp_id == "E02_base_compact"].short_ap.iloc[0], color="#1f77b4", ls=":", lw=0.9, alpha=0.7)
ax.set_xlabel("All 1,392 loci · Average Precision (OOF)")
ax.set_ylabel("Short 3–5 bp loci (1,354) · Average Precision (OOF)")
ax.margins(x=0.12, y=0.23)
ax.set_title(f"Experiment Trajectory Across {len(log)} Controlled Amplicon-Grouped CV Runs")
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, fontsize=7.5)
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(FIG_DIR / "ML01_experiment_trajectory.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# Figure 2: Budget Recall@K and Precision-Recall Curves (All & Short)
fig, ax = plt.subplots(2, 2, figsize=(11.5, 8))
budgets = np.arange(1, 201)
for col_i, (sub, title) in enumerate([(df, "All 1,392 loci (96 unstable)"), (df[short_mask], "Short 3–5 bp loci (58 unstable)")]):
    y = sub["y"].values
    pos = y.sum()
    idx_sub = sub.index.values
    curves = [
        ("Length only", base_len[idx_sub], "#777777", "--"),
        ("Official baseline (compact)", base_cmp[idx_sub], "#1f77b4", "-."),
        ("SVR-RBF v2 (E61)", p_svr_slim[idx_sub], "#2ca02c", ":"),
        ("FINAL Ens-3 v2 (E82)", e82[idx_sub], "#d92030", "-"),
    ]
    for lbl, sc, c_, ls in curves:
        rec_c = [tie_aware_hits_at_k(y, sc, k) / pos * 100 for k in budgets]
        ax[0, col_i].plot(budgets, rec_c, label=lbl, color=c_, ls=ls, lw=2.0 if "FINAL" in lbl else 1.5)
        pr, rc, _ = precision_recall_curve(y, sc)
        ap = evaluate_predictions(base_len if "Length" in lbl else (base_cmp if "Official" in lbl else (p_svr_slim if "SVR" in lbl else e82)), df)["all_ap" if col_i == 0 else "short_ap"]
        ax[1, col_i].plot(rc, pr, label=f"{lbl} (AP={ap:.3f})", color=c_, ls=ls, lw=2.0 if "FINAL" in lbl else 1.5)
    ax[0, col_i].plot(budgets, budgets / len(sub) * 100, color="#cccccc", ls=":", label="Random")
    ax[0, col_i].set_xlabel("Review budget K (top-K loci)")
    ax[0, col_i].set_ylabel("Recall of unstable loci, %")
    ax[0, col_i].set_title(f"Budget Curve · {title}")
    ax[0, col_i].legend(frameon=False, fontsize=8)
    ax[1, col_i].set_xlabel("Recall")
    ax[1, col_i].set_ylabel("Precision")
    ax[1, col_i].set_title(f"Precision-Recall · {title}")
    ax[1, col_i].legend(frameon=False, fontsize=8)
for a_ in ax.ravel():
    a_.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIG_DIR / "ML02_pr_and_budget_curves.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# Figure 3: Feature Ablation & Model Family Comparison on Short Runs (AP & Hits@20)
fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.5))
sel_ids = [
    ("E00_H1_length", "Length only"),
    ("E02_base_compact", "Official compact (L1)"),
    ("E21_cmp9_l2", "Compact9 (L2)"),
    ("E41_carry_inv_mt_l2", "+Carry-fwd inv (MT)"),
    ("E47_flow_mt_l2_nl6", "+Ion Flowgram (LGB)"),
    ("E56_cb_flow_mt", "+Ion Flowgram (CB)"),
    ("E61_svr_slim_mt", "+Ion Flowgram (SVR)"),
    ("E82_ens3_svrslim_lgb_cb", "FINAL Ens-3 (v2)"),
]
sub_log = log.set_index("exp_id").loc[[x[0] for x in sel_ids]]
labels = [x[1] for x in sel_ids]
y_pos = np.arange(len(labels))
bar_cols = ["#888888", "#1f77b4", "#ffbb78", "#ffbb78", "#ff7f0e", "#9467bd", "#2ca02c", "#d92030"]
ax[0].barh(y_pos, sub_log["short_ap"], color=bar_cols)
ax[0].set_yticks(y_pos); ax[0].set_yticklabels(labels)
ax[0].set_xlabel("Short 3–5 bp Average Precision (OOF)")
ax[0].set_title("Ablation: Ion Torrent Flowgram + Diverse Families")
for i, v in enumerate(sub_log["short_ap"]):
    ax[0].text(v + 0.004, i, f"{v:.3f}", va="center", fontsize=8)

ax[1].barh(y_pos, sub_log["short_hits20"], color=bar_cols)
ax[1].set_yticks(y_pos); ax[1].set_yticklabels([])
ax[1].set_xlabel("Unstable short loci found in Top-20 (Hits@20)")
ax[1].set_title("Practical Triage Gain at Budget K = 20 (Short Runs)")
for i, v in enumerate(sub_log["short_hits20"]):
    ax[1].text(v + 0.2, i, f"{v:.1f} / 20 ({v/20*100:.0f}%)", va="center", fontsize=8)
for a_ in ax:
    a_.invert_yaxis()
    a_.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIG_DIR / "ML03_ablation_and_hits20.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("Generated ML01, ML02, ML03 in results/ml_v2/figures/")
