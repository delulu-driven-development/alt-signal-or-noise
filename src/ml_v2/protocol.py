"""Leak-free evaluation harness and experiment logger for ML v2.

Rules:
- Preserves existing results/ml/ untouched as baseline.
- Exact same 1,392 loci and target definition (noise_tumor, y = noise_tumor >= 0.05) as results/ml/cv_predictions.tsv.
- Strict GroupKFold by amplicon_id (both strands and all loci of an amplicon always in the same fold).
- 3-seed x 5-fold repeated amplicon-grouped CV (matching src/ml/train.py SEEDS=(0,1,2)) for every experiment.
- Every experiment logs metrics, runtime, config, and OOF predictions to results/ml_v2/.
"""

from datetime import datetime
from functools import cache
from src.shared.resampling import sign_tail
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"
OUT = RES / "ml_v2"
OOF_DIR = OUT / "oof"
FIG_DIR = OUT / "figures"
for d in (OUT, OOF_DIR, FIG_DIR):
    d.mkdir(parents=True, exist_ok=True)

LOG_PATH = OUT / "experiment_log.tsv"
UNSTABLE = 0.05
SEEDS = (0, 1, 2)
N_FOLDS = 5


@cache
def load_dataset():
    """Return the exact 1,392 loci with coordinates, amplicon_id, baseline OOFs, and targets."""
    cv = pd.read_table(RES / "ml/cv_predictions.tsv")
    cat = pd.read_table(RES / "ml/catalog_ml.tsv")
    df = cv.merge(cat[["hp_id", "chrom", "start", "end", "base"]], left_on="hp_id_ml", right_on="hp_id", how="left")
    assert len(df) == 1392, f"Expected 1392 loci, got {len(df)}"
    df["y"] = (df["noise_tumor"] >= UNSTABLE).astype(int)
    return df.reset_index(drop=True)


@cache
def load_strand_targets():
    """Per-locus, per-strand median noise in tumor and blood (alignment-based AND exact-flank).

    IMPORTANT: Used strictly as training-fold targets (never as features!).
    """
    df = load_dataset()
    # Alignment-based per-strand counts from hp_metrics_ml.tsv
    m = pd.read_table(RES / "alignment/hp_metrics_ml.tsv")
    # Exclude real variants just like src/ml/train.py
    v = pd.read_table(RES / "alignment/variants_classified.tsv", low_memory=False)
    real = v[v["class"].isin(["somatic", "germline_het", "germline_hom", "uncertain"])][["sample", "hp_id"]].drop_duplicates()
    # Map hp_id in variants_classified (GENE_chr_start_B# -> chr_start_B#)
    real["hp_id_ml"] = real["hp_id"].str.replace(r"^[^_]+_", "", regex=True)
    m = m.merge(real[["sample", "hp_id_ml"]].assign(_real=1), left_on=["sample", "hp_id"], right_on=["sample", "hp_id_ml"], how="left")
    m = m[m._real.isna()].copy()

    rows = []
    for grp in ("tumor", "blood"):
        g = m[m["group"] == grp]
        for strand, dcol, rcol in [("fwd", "depth_fwd", "n_0_fwd"), ("rev", "depth_rev", "n_0_rev")]:
            sub = g[g[dcol] >= 20].copy()
            sub["err"] = 1.0 - sub[rcol] / sub[dcol]
            agg = sub.groupby("hp_id").agg(
                med=("err", "median"),
                mean=("err", "mean"),
                q75=("err", lambda x: np.percentile(x, 75)),
                n_samp=("err", "size"),
                tot_depth=(dcol, "sum"),
                tot_err=(rcol, lambda x: 0),
            ).reset_index()
            # pooled rate
            pooled = sub.groupby("hp_id").apply(lambda x: 1.0 - x[rcol].sum() / x[dcol].sum(), include_groups=False).rename("pooled").reset_index()
            agg = agg.drop(columns="tot_err").merge(pooled, on="hp_id")
            agg["strand"] = strand
            agg["group"] = grp
            rows.append(agg)
    st = pd.concat(rows, ignore_index=True)
    # Pivot so each (hp_id, strand) has tumor & blood targets
    piv = st.pivot(index=["hp_id", "strand"], columns="group", values=["med", "mean", "pooled", "n_samp", "tot_depth"])
    piv.columns = [f"{a}_{b}" for a, b in piv.columns]
    piv = piv.reset_index()
    # Also exact-flank per-strand median from results/main/samples.tsv
    s = pd.read_table(RES / "main/samples.tsv")
    s["hp_id"] = s.chrom + "_" + s.start.astype(str) + "_" + s.base + s.length.astype(str)
    ef_rows = []
    for grp in ("tumor", "blood"):
        g = s[s["tissue"] == grp]
        for strand, dcol, rcol in [("fwd", "forward_depth", "forward_ref"), ("rev", "reverse_depth", "reverse_ref")]:
            sub = g[g[dcol] >= 20].copy()
            sub["err"] = 1.0 - sub[rcol] / sub[dcol]
            agg = sub.groupby("hp_id")["err"].median().rename(f"ef_med_{grp}").reset_index()
            agg["strand"] = strand
            ef_rows.append(agg)
    ef_t = pd.concat([ef_rows[0], ef_rows[1]], ignore_index=True)
    ef_b = pd.concat([ef_rows[2], ef_rows[3]], ignore_index=True)
    piv = piv.merge(ef_t, on=["hp_id", "strand"], how="left").merge(ef_b, on=["hp_id", "strand"], how="left")
    return piv


def get_amplicon_folds(amplicons: pd.Series, seed: int, n_folds: int = N_FOLDS) -> np.ndarray:
    """Deterministic amplicon-grouped fold assignment (0..n_folds-1) with amplicon shuffling by seed."""
    uniq = np.array(sorted(amplicons.unique()))
    rng = np.random.default_rng(seed)
    perm = rng.permutation(uniq)
    # Map amplicons to shuffled integer IDs so GroupKFold partitions vary across seeds
    order_map = {a: i for i, a in enumerate(perm)}
    # Assign balanced folds by sorting amplicons by size within shuffled order
    counts = amplicons.value_counts()
    fold_sizes = np.zeros(n_folds, dtype=int)
    amp_to_fold = {}
    for a in perm:
        f = int(np.argmin(fold_sizes))
        amp_to_fold[a] = f
        fold_sizes[f] += counts[a]
    return amplicons.map(amp_to_fold).to_numpy(int)


def tie_aware_hits_at_k(y, score, k):
    y = np.asarray(y, float)
    s = np.asarray(score, float)
    if k >= len(y):
        return float(y.sum())
    if k <= 0:
        return 0.0
    threshold = np.partition(s, -k)[-k]
    above = s > threshold
    tied = s == threshold
    return float(y[above].sum() + (k - above.sum()) * y[tied].mean())


def aligned_scores(path, ids):
    """Join OOF predictions by locus, including when TSV rows were reordered."""
    score = pd.read_table(path).set_index("hp_id_ml").score
    if not score.index.is_unique or not pd.Index(ids).is_unique or set(score.index) != set(ids):
        raise ValueError(f"Invalid OOF locus keys in {path}")
    if not np.isfinite(score).all():
        raise ValueError(f"Non-finite OOF predictions in {path}")
    return score.loc[ids].to_numpy()


def panel_frac_for_recall(y, score, target_recall):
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
        n_u, h_u = float(idx.sum()), float(y[idx].sum())
        if cum_h + h_u >= need:
            return (cum_n + (0.0 if h_u == 0 else (need - cum_h) / h_u * n_u)) / len(y)
        cum_h += h_u
        cum_n += n_u
    return 1.0


def evaluate_predictions(score: np.ndarray, df: pd.DataFrame = None) -> dict:
    """Compute all metrics on All (1,392) and Short 3-5 bp (1,354) loci."""
    if df is None:
        df = load_dataset()
    score = np.asarray(score, float)
    assert len(score) == len(df) and np.all(np.isfinite(score)), "Invalid predictions"

    out = {}
    for tag, mask in [("all", np.ones(len(df), bool)), ("short", (df["length"] <= 5).values)]:
        y = df.loc[mask, "y"].values
        y_cont = df.loc[mask, "noise_tumor"].values
        s = score[mask]
        pos = y.sum()
        n = len(y)
        base_rate = pos / n
        out[f"{tag}_auc"] = float(roc_auc_score(y, s))
        out[f"{tag}_ap"] = float(average_precision_score(y, s))
        out[f"{tag}_spearman"] = float(spearmanr(y_cont, s)[0])
        for k in (10, 20, 50, 100, 200):
            h = tie_aware_hits_at_k(y, s, k)
            out[f"{tag}_hits@{k}"] = h
            out[f"{tag}_prec@{k}"] = h / min(k, n)
            out[f"{tag}_rec@{k}"] = h / pos
            out[f"{tag}_lift@{k}"] = (h / min(k, n)) / base_rate
        for rt in (50, 75, 80, 90):
            out[f"{tag}_frac_rec{rt}"] = panel_frac_for_recall(y, s, rt / 100.0)
    # 3-mer Spearman
    m3 = (df["length"] == 3).values
    out["spearman_3mer"] = float(spearmanr(df.loc[m3, "noise_tumor"].values, score[m3])[0])
    return out


def bootstrap_diff(score_a: np.ndarray, score_b: np.ndarray, mask: np.ndarray = None, n_boot: int = 1000, seed: int = 42) -> dict:
    """Paired amplicon-cluster bootstrap test: score_a - score_b."""
    df = load_dataset()
    if mask is None:
        mask = np.ones(len(df), bool)
    y = df.loc[mask, "y"].values
    amps = df.loc[mask, "amplicon_id"].values
    sa, sb = np.asarray(score_a, float)[mask], np.asarray(score_b, float)[mask]
    uniq = np.unique(amps)
    amp_idx = {a: np.where(amps == a)[0] for a in uniq}
    rng = np.random.default_rng(seed)
    d_ap, d_auc, d_h20, d_h50 = [], [], [], []
    for _ in range(n_boot):
        pick = rng.choice(uniq, len(uniq), replace=True)
        idx = np.concatenate([amp_idx[a] for a in pick])
        yb = y[idx]
        if 0 < yb.sum() < len(yb):
            d_ap.append(average_precision_score(yb, sa[idx]) - average_precision_score(yb, sb[idx]))
            d_auc.append(roc_auc_score(yb, sa[idx]) - roc_auc_score(yb, sb[idx]))
            d_h20.append(tie_aware_hits_at_k(yb, sa[idx], 20) - tie_aware_hits_at_k(yb, sb[idx], 20))
            d_h50.append(tie_aware_hits_at_k(yb, sa[idx], 50) - tie_aware_hits_at_k(yb, sb[idx], 50))
    d_ap, d_auc, d_h20, d_h50 = map(np.array, (d_ap, d_auc, d_h20, d_h50))
    return dict(
        delta_ap=float(average_precision_score(y, sa) - average_precision_score(y, sb)),
        delta_ap_lo=float(np.percentile(d_ap, 2.5)),
        delta_ap_hi=float(np.percentile(d_ap, 97.5)),
        p_ap=sign_tail(d_ap),
        delta_auc=float(roc_auc_score(y, sa) - roc_auc_score(y, sb)),
        p_auc=sign_tail(d_auc),
        delta_h20=float(tie_aware_hits_at_k(y, sa, 20) - tie_aware_hits_at_k(y, sb, 20)),
        p_h20=sign_tail(d_h20),
        delta_h50=float(tie_aware_hits_at_k(y, sa, 50) - tie_aware_hits_at_k(y, sb, 50)),
        p_h50=sign_tail(d_h50),
    )


def log_experiment(exp_id: str, name: str, family: str, feature_set: str, target_desc: str,
                   score: np.ndarray, runtime_sec: float, notes: str = "") -> dict:
    """Evaluate, save OOF predictions, and append/update row in experiment_log.tsv."""
    df = load_dataset()
    m = evaluate_predictions(score, df)
    base_cmp = df["pred_compact"].values
    base_m = evaluate_predictions(base_cmp, df)
    rec = dict(
        exp_id=exp_id,
        name=name,
        family=family,
        feature_set=feature_set,
        target=target_desc,
        runtime_sec=round(runtime_sec, 2),
        all_auc=round(m["all_auc"], 4),
        all_ap=round(m["all_ap"], 4),
        all_spearman=round(m["all_spearman"], 4),
        all_hits20=round(m["all_hits@20"], 2),
        all_hits50=round(m["all_hits@50"], 2),
        all_hits100=round(m["all_hits@100"], 2),
        all_frac80=round(m["all_frac_rec80"], 4),
        short_auc=round(m["short_auc"], 4),
        short_ap=round(m["short_ap"], 4),
        short_spearman=round(m["short_spearman"], 4),
        short_hits20=round(m["short_hits@20"], 2),
        short_hits50=round(m["short_hits@50"], 2),
        short_hits100=round(m["short_hits@100"], 2),
        short_frac80=round(m["short_frac_rec80"], 4),
        spearman_3mer=round(m["spearman_3mer"], 4),
        delta_all_ap_vs_base=round(m["all_ap"] - base_m["all_ap"], 4),
        delta_short_ap_vs_base=round(m["short_ap"] - base_m["short_ap"], 4),
        notes=notes,
        timestamp=datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    )
    # Save OOF predictions
    pd.DataFrame({"hp_id_ml": df["hp_id_ml"], "score": score}).to_csv(OOF_DIR / f"{exp_id}.tsv", sep="\t", index=False)
    # Append/update experiment log
    if LOG_PATH.exists():
        log = pd.read_table(LOG_PATH)
        log = log[log["exp_id"] != exp_id]
        log = pd.concat([log, pd.DataFrame([rec])], ignore_index=True)
    else:
        log = pd.DataFrame([rec])
    log.to_csv(LOG_PATH, sep="\t", index=False)
    print(f"[{exp_id}] {name:38s} | ALL AP={rec['all_ap']:.4f} (Δ={rec['delta_all_ap_vs_base']:+.4f}) H50={rec['all_hits50']:5.1f} | "
          f"SHORT AP={rec['short_ap']:.4f} (Δ={rec['delta_short_ap_vs_base']:+.4f}) AUC={rec['short_auc']:.4f} H20={rec['short_hits20']:4.1f} H50={rec['short_hits50']:4.1f} | {runtime_sec:.1f}s")
    return rec
