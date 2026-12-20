"""S6. Unified ML benchmark on identical conditions: ROC-AUC, AP, Precision@K, Recall@K, Lift@K, CIs, fold spread, budget curves."""

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold

from src.final.common import OUT, RES, UNSTABLE, key, savefig

src = "results/ml/cv_predictions.tsv; results/ml/nested_predictions.tsv; results/ml/catalog_ml.tsv"
rep = "python -m src.final.s6_ml_benchmark"
rng = np.random.default_rng(2026)

cv = pd.read_table(RES / "ml/cv_predictions.tsv")
nest = pd.read_table(RES / "ml/nested_predictions.tsv")
cat = pd.read_table(RES / "ml/catalog_ml.tsv")

# Merge into one unified table on hp_id_ml (1,392 evaluable loci)
df = cv.merge(nest[["hp_id_ml", "cat", "context", "elastic", "ensemble", "extra", "tuned"]], on="hp_id_ml", how="left")
df = df.merge(cat[["hp_id", "base"]], left_on="hp_id_ml", right_on="hp_id", how="left")
df["y"] = (df.noise_tumor >= UNSTABLE).astype(int)

# Simple heuristics (no ML):
# H1: length only
df["H1_length"] = df.length.astype(float)
# H2: length + GC bonus (G/C runs slightly higher risk: length + 0.25 * is_gc)
df["H2_length_gc"] = df.length.astype(float) + 0.25 * df.base.isin(["G", "C"]).astype(float)
# H3: length + G-base bonus (from s2_length logistic OR: G > T > A/C)
base_w = {"G": 0.3, "T": 0.15, "A": 0.0, "C": 0.0}
df["H3_length_base"] = df.length.astype(float) + df.base.map(base_w).fillna(0.0)

MODELS = {
    "H1_length": "H1_length",
    "H2_length_gc": "H2_length_gc",
    "H3_length_base": "H3_length_base",
    "ML_hp_level": "pred_hp_level",
    "ML_compact": "pred_compact",
    "ML_strand_bases": "pred_strand_bases",
    "ML_+position": "pred_+position",
    "ML_elastic": "elastic",
    "ML_catboost": "cat",
    "ML_ensemble": "ensemble",
    "ML_tuned": "tuned",
}

KS = [10, 20, 50, 100, 200]


def tie_aware_at_k(y, score, k):
    """Expected hits in top-K under random tie-breaking (exact analytical expectation)."""
    y = np.asarray(y, float)
    s = np.asarray(score, float)
    if k >= len(y):
        return y.sum()
    # Sort descending by score
    uniq = np.sort(np.unique(s))[::-1]
    hits = 0.0
    rem = k
    for u in uniq:
        idx = s == u
        n_u = idx.sum()
        h_u = y[idx].sum()
        if n_u <= rem:
            hits += h_u
            rem -= n_u
            if rem == 0:
                break
        else:
            hits += h_u * (rem / n_u)
            break
    return hits


def panel_frac_for_recall(y, score, target_recall):
    """Minimum fraction of loci to inspect to reach target_recall (tie-aware)."""
    y = np.asarray(y, float)
    s = np.asarray(score, float)
    pos = y.sum()
    if pos == 0:
        return np.nan
    need = target_recall * pos
    uniq = np.sort(np.unique(s))[::-1]
    cum_h, cum_n = 0.0, 0.0
    for u in uniq:
        idx = s == u
        n_u = idx.sum()
        h_u = y[idx].sum()
        if cum_h + h_u >= need:
            if h_u == 0:
                return (cum_n + n_u) / len(y)
            frac_in_tie = (need - cum_h) / h_u
            return (cum_n + frac_in_tie * n_u) / len(y)
        cum_h += h_u
        cum_n += n_u
    return 1.0


def eval_scope(sub, scope_name):
    y = sub.y.values
    n = len(sub)
    pos = int(y.sum())
    base_rate = pos / n
    amps = sub.amplicon_id.values
    uniq_amps = np.unique(amps)
    # 5-fold amplicon-grouped split for fold spread
    gkf = GroupKFold(n_splits=5)
    folds = list(gkf.split(sub, y, groups=amps))

    rows = []
    boot_scores = {}
    for mname, col in MODELS.items():
        s = sub[col].values
        auc = roc_auc_score(y, s)
        ap = average_precision_score(y, s)
        # Fold spread
        f_auc, f_ap = [], []
        for _, te in folds:
            if y[te].sum() > 0 and y[te].sum() < len(te):
                f_auc.append(roc_auc_score(y[te], s[te]))
                f_ap.append(average_precision_score(y[te], s[te]))
        # Amplicon-cluster bootstrap (500 draws) for 95% CI
        b_auc, b_ap = [], []
        amp_idx = {a: np.where(amps == a)[0] for a in uniq_amps}
        for _ in range(500):
            pick = rng.choice(uniq_amps, len(uniq_amps), replace=True)
            idx = np.concatenate([amp_idx[a] for a in pick])
            yb = y[idx]
            if yb.sum() > 0 and yb.sum() < len(yb):
                b_auc.append(roc_auc_score(yb, s[idx]))
                b_ap.append(average_precision_score(yb, s[idx]))
        boot_scores[mname] = (np.array(b_auc), np.array(b_ap))
        rec = dict(
            scope=scope_name, model=mname, n=n, positives=pos, base_rate=base_rate,
            roc_auc=auc, roc_auc_lo=np.percentile(b_auc, 2.5), roc_auc_hi=np.percentile(b_auc, 97.5),
            roc_auc_fold_sd=np.std(f_auc),
            ap=ap, ap_lo=np.percentile(b_ap, 2.5), ap_hi=np.percentile(b_ap, 97.5),
            ap_fold_sd=np.std(f_ap),
        )
        for k in KS:
            hits = tie_aware_at_k(y, s, k)
            prec = hits / min(k, n)
            recall = hits / pos
            lift = prec / base_rate
            rec[f"hits@{k}"] = hits
            rec[f"prec@{k}"] = prec
            rec[f"rec@{k}"] = recall
            rec[f"lift@{k}"] = lift
        for r_t in (0.50, 0.75, 0.80, 0.90):
            rec[f"panel_frac_rec{int(r_t*100)}"] = panel_frac_for_recall(y, s, r_t)
        rows.append(rec)

    # Paired amplicon-cluster bootstrap p-value: ML_compact vs H1_length
    amp_idx = {a: np.where(amps == a)[0] for a in uniq_amps}
    d_auc, d_ap, d_h50, d_h100 = [], [], [], []
    s_len = sub["H1_length"].values
    s_cmp = sub["pred_compact"].values
    for _ in range(1000):
        pick = rng.choice(uniq_amps, len(uniq_amps), replace=True)
        idx = np.concatenate([amp_idx[a] for a in pick])
        yb = y[idx]
        if yb.sum() > 0 and yb.sum() < len(yb):
            d_auc.append(roc_auc_score(yb, s_cmp[idx]) - roc_auc_score(yb, s_len[idx]))
            d_ap.append(average_precision_score(yb, s_cmp[idx]) - average_precision_score(yb, s_len[idx]))
            d_h50.append(tie_aware_at_k(yb, s_cmp[idx], 50) - tie_aware_at_k(yb, s_len[idx], 50))
            d_h100.append(tie_aware_at_k(yb, s_cmp[idx], 100) - tie_aware_at_k(yb, s_len[idx], 100))
    d_auc, d_ap, d_h50, d_h100 = map(np.array, (d_auc, d_ap, d_h50, d_h100))
    p_auc = 2 * min((d_auc <= 0).mean(), (d_auc >= 0).mean())
    p_ap = 2 * min((d_ap <= 0).mean(), (d_ap >= 0).mean())
    p_h50 = 2 * min((d_h50 <= 0).mean(), (d_h50 >= 0).mean())
    p_h100 = 2 * min((d_h100 <= 0).mean(), (d_h100 >= 0).mean())
    diff_info = dict(
        scope=scope_name,
        delta_auc=float(roc_auc_score(y, s_cmp) - roc_auc_score(y, s_len)),
        delta_auc_ci=f"{np.percentile(d_auc,2.5):+.3f}..{np.percentile(d_auc,97.5):+.3f}",
        p_auc=float(p_auc),
        delta_ap=float(average_precision_score(y, s_cmp) - average_precision_score(y, s_len)),
        delta_ap_ci=f"{np.percentile(d_ap,2.5):+.3f}..{np.percentile(d_ap,97.5):+.3f}",
        p_ap=float(p_ap),
        delta_hits50=float(tie_aware_at_k(y, s_cmp, 50) - tie_aware_at_k(y, s_len, 50)),
        p_hits50=float(p_h50),
        delta_hits100=float(tie_aware_at_k(y, s_cmp, 100) - tie_aware_at_k(y, s_len, 100)),
        p_hits100=float(p_h100),
    )
    return pd.DataFrame(rows), diff_info


res_all, diff_all = eval_scope(df, "all_1392")
res_short, diff_short = eval_scope(df[df.length <= 5].copy(), "short_3_5bp_1354")
RES_ML = pd.concat([res_all, res_short], ignore_index=True)
RES_ML.to_csv(OUT / "ml_unified_benchmark.tsv", sep="\t", index=False)
DIFF = pd.DataFrame([diff_all, diff_short])
DIFF.to_csv(OUT / "ml_compact_vs_length_significance.tsv", sep="\t", index=False)

pd.set_option("display.width", 260)
cols_show = ["scope", "model", "roc_auc", "ap", "hits@20", "hits@50", "hits@100", "lift@50", "panel_frac_rec50", "panel_frac_rec80"]
print(RES_ML[cols_show].round(3).to_string(index=False))
print("\nSignificance (ML_compact vs H1_length, amplicon-cluster bootstrap):\n", DIFF.to_string(index=False))

# Register key numbers
for sc, tag in [("all_1392", "all"), ("short_3_5bp_1354", "short")]:
    for m, mt in [("H1_length", "len"), ("ML_compact", "cmp"), ("ML_strand_bases", "sb")]:
        r = RES_ML[(RES_ML.scope == sc) & (RES_ML.model == m)].iloc[0]
        key(f"ML_{tag}_{mt}_auc", "ml", f"ROC-AUC ({m}, {sc})", "out-of-fold amplicon-grouped", int(r.positives), int(r.n), float(r.roc_auc), src, rep,
            f"95% CI {r.roc_auc_lo:.3f}-{r.roc_auc_hi:.3f}, fold SD {r.roc_auc_fold_sd:.3f}")
        key(f"ML_{tag}_{mt}_ap", "ml", f"Average Precision ({m}, {sc})", "out-of-fold amplicon-grouped", int(r.positives), int(r.n), float(r.ap), src, rep,
            f"95% CI {r.ap_lo:.3f}-{r.ap_hi:.3f}, fold SD {r.ap_fold_sd:.3f}")
        for k in (20, 50, 100):
            key(f"ML_{tag}_{mt}_h{k}", "ml", f"Hits@{k} ({m}, {sc})", f"unstable loci found in top-{k}", float(r[f"hits@{k}"]), int(r.positives), float(r[f"hits@{k}"]), src, rep,
                f"Prec@{k}={r[f'prec@{k}']:.3f}, Rec@{k}={r[f'rec@{k}']:.3f}, Lift@{k}={r[f'lift@{k}']:.2f}x")
        key(f"ML_{tag}_{mt}_f80", "ml", f"Panel fraction for 80% recall ({m}, {sc})", "fraction of loci to review", "", "", float(r.panel_frac_rec80), src, rep,
            f"50% rec={r.panel_frac_rec50:.3f}, 75%={r.panel_frac_rec75:.3f}, 90%={r.panel_frac_rec90:.3f}")

for _, d in DIFF.iterrows():
    tag = "all" if d.scope.startswith("all") else "short"
    key(f"ML_{tag}_diff_ap", "ml", f"Delta AP: ML_compact - H1_length ({d.scope})", "paired amplicon-cluster bootstrap", "", "", float(d.delta_ap), src, rep,
        f"95% CI {d.delta_ap_ci}, two-sided p={d.p_ap:.4f}; delta AUC={d.delta_auc:+.3f} (p={d.p_auc:.4f})")

# ---- Plot: Recall@Budget curves (all & short) ------------------------------------------------
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
budgets = np.arange(1, 301)
for idx_p, (sub, title) in enumerate([(df, "All 1,392 loci (96 unstable)"), (df[df.length <= 5], "Short 3–5 bp loci (58 unstable)")]):
    y = sub.y.values
    pos = y.sum()
    for m, col, c_, ls in [
        ("H1: length only", "H1_length", "#666666", "--"),
        ("ML: compact", "pred_compact", "#d92030", "-"),
        ("ML: strand_bases", "pred_strand_bases", "#1f77b4", "-."),
    ]:
        rec_curve = [tie_aware_at_k(y, sub[col].values, k) / pos * 100 for k in budgets]
        ax[idx_p].plot(budgets, rec_curve, label=m, color=c_, linestyle=ls, lw=1.8)
    ax[idx_p].plot(budgets, budgets / len(sub) * 100, color="#cccccc", linestyle=":", label="random")
    ax[idx_p].set_xlabel("review budget K (top-K loci)")
    ax[idx_p].set_ylabel("recall of unstable loci, %")
    ax[idx_p].set_title(title)
    ax[idx_p].legend(frameon=False, fontsize=8)
    ax[idx_p].spines[["top", "right"]].set_visible(False)
savefig(fig, "F05_ml_budget_curves.png")
