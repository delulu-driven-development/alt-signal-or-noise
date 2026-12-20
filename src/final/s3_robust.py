"""S3. Robustness: sample influence, B340, thresholds, depth filters, aggregation, definition, composition."""

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from src.final.common import OUT, FIG, UNSTABLE, key, regions, samples, savefig, variants

S, R, V = samples(), regions(), variants()
src = "results/main/samples.tsv; results/main/regions.tsv"
rep = "python -m src.final.s3_robust"
rng = np.random.default_rng(20260101)

loci = R[["locus", "length", "gene", "base", "region_category"]].reset_index(drop=True)
L = {l: i for i, l in enumerate(loci.locus)}
sids = sorted(S.sid.unique())
sidx = {s: i for i, s in enumerate(sids)}
tissue = S.groupby("sid").tissue.first().reindex(sids).values
shape = (len(loci), len(sids))
li = S.locus.map(L).values
si = S.sid.map(sidx).values


def mat(col):
    m = np.full(shape, np.nan)
    m[li, si] = S[col].values
    return m


depth = mat("depth")
nonref = mat("nonref_fraction")
ins = mat("insertion_fraction")
dele = mat("deletion_fraction")
q20d = mat("q20_depth")
q20n = mat("q20_nonref")
f7d = mat("flank7_depth")
f7n = mat("flank7_nonref")
fd, rd_ = mat("forward_depth"), mat("reverse_depth")
fref, rref = mat("forward_ref"), mat("reverse_ref")
nref = mat("reference_count")
nonref_cnt = depth - nref


def stat(values, mask, agg="median", min_n=10):
    """per-locus statistic over samples where mask is True."""
    v = np.where(mask, values, np.nan)
    n = np.sum(~np.isnan(v), axis=1)
    with np.errstate(all="ignore"):
        if agg == "median":
            s = np.nanmedian(v, axis=1)
        elif agg == "mean":
            s = np.nanmean(v, axis=1)
        elif agg == "trim":
            s = np.array([np.nan if (~np.isnan(r)).sum() < 5 else _trim(r[~np.isnan(r)]) for r in v])
        elif agg == "p75":
            s = np.nanpercentile(v, 75, axis=1)
        elif agg == "pooled":
            num = np.where(mask, nonref_cnt, 0).sum(1)
            den = np.where(mask, depth, 0).sum(1)
            s = num / den
        else:
            raise ValueError(agg)
    s = np.where(n >= min_n, s, np.nan)
    return s


def _trim(x, p=0.1):
    x = np.sort(x)
    k = int(len(x) * p)
    return x[k: len(x) - k].mean()


ok30 = depth >= 30
base_stat = stat(nonref, ok30)
chk = pd.Series(base_stat, index=loci.locus).sub(R.set_index("locus").median_nonref).abs().max()
print("max |reproduced - regions.tsv median| =", chk)
key("V00", "robustness", "Reproduction of cohort median per locus", "max |median(nonref, depth>=30) - regions.tsv median_nonref| over ranked loci", "", "", float(chk), src, rep, "independent re-implementation from samples.tsv")

base_set = base_stat >= UNSTABLE
rank_base = pd.Series(base_stat).rank(ascending=False, method="min")


def compare(name, s, family, thr=UNSTABLE, note=""):
    s = np.asarray(s)
    both = ~np.isnan(s) & ~np.isnan(base_stat)
    rho = spearmanr(s[both], base_stat[both])[0]
    uns = s >= thr
    b_uns = base_set & both
    cur = uns & both
    jac = (b_uns & cur).sum() / max((b_uns | cur).sum(), 1)
    top = lambda k, x: set(np.argsort(-np.nan_to_num(x, nan=-1))[:k])
    return dict(family=family, scenario=name, ranked=int((~np.isnan(s)).sum()), unstable=int(np.nansum(uns)),
                spearman_vs_base=rho, jaccard_unstable=jac, flipped_in=int((cur & ~b_uns).sum()), flipped_out=int((b_uns & ~cur).sum()),
                top10_overlap=len(top(10, s) & top(10, base_stat)), top20_overlap=len(top(20, s) & top(20, base_stat)),
                top50_overlap=len(top(50, s) & top(50, base_stat)), note=note)


rows = [compare("baseline (median, depth>=30, all 67 samples)", base_stat, "baseline")]
b340 = sidx["B340"]
m_no340 = ok30.copy(); m_no340[:, b340] = False
rows.append(compare("exclude B340", stat(nonref, m_no340), "sample set"))
flagged = pd.read_table("results/main/qc.tsv")
fl = flagged[flagged.qc_flag]["sample"].str.replace(r"^IonXpress_\d+-", "", regex=True).str.replace(r"_HS_v\d+$", "", regex=True).tolist()
m_nofl = ok30.copy()
for f in fl: m_nofl[:, sidx[f]] = False
rows.append(compare(f"exclude all {len(fl)} QC-flagged samples ({', '.join(fl)})", stat(nonref, m_nofl), "sample set"))
rows.append(compare("tumor only (38)", stat(nonref, ok30 & (tissue == "tumor")[None, :]), "sample set"))
rows.append(compare("blood only (29)", stat(nonref, ok30 & (tissue == "blood")[None, :]), "sample set"))
rep_ex = ["B351_26", "B355"]
m_rep = ok30.copy()
for f in rep_ex: m_rep[:, sidx[f]] = False
rows.append(compare("drop one of each repeat pair (B351_26, B355)", stat(nonref, m_rep), "sample set"))
for d_ in (10, 50, 100, 200):
    rows.append(compare(f"min depth {d_}", stat(nonref, depth >= d_), "depth filter"))
for ag in ("mean", "trim", "p75", "pooled"):
    lab = {"mean": "mean", "trim": "10% trimmed mean", "p75": "75th percentile", "pooled": "pooled reads (sum nonref / sum depth)"}[ag]
    rows.append(compare(f"aggregation: {lab}", stat(nonref, ok30, ag), "aggregation"))
with np.errstate(all="ignore"):
    rows.append(compare("measure: deletions only", stat(dele, ok30), "definition", note="threshold 5% on deletion fraction"))
    rows.append(compare("measure: insertions only", stat(ins, ok30), "definition", note="threshold 5% on insertion fraction"))
    rows.append(compare("measure: flank-7 reads", stat(f7n, f7d >= 30), "definition"))
    rows.append(compare("measure: Q20 reads (>=30 Q20 reads/sample)", stat(q20n, q20d >= 30), "definition", note="only loci with >=10 samples; long runs drop out"))
for t in (0.02, 0.03, 0.10, 0.20):
    rows.append(compare(f"threshold {t:.0%}", base_stat, "threshold", thr=t, note="same statistic, different cut-off"))

# leave-one-sample-out
loso = []
for j, s_ in enumerate(sids):
    m = ok30.copy(); m[:, j] = False
    r = compare(f"LOSO {s_}", stat(nonref, m), "loso")
    r["sample"] = s_; r["tissue"] = tissue[j]
    loso.append(r)
LO = pd.DataFrame(loso)
LO.to_csv(OUT / "loso.tsv", sep="\t", index=False)
rows.append(dict(family="leave-one-sample-out (67 runs): worst case", scenario="min over runs", ranked=int(LO.ranked.min()), unstable=int(LO.unstable.min()),
                 spearman_vs_base=LO.spearman_vs_base.min(), jaccard_unstable=LO.jaccard_unstable.min(), flipped_in=int(LO.flipped_in.max()), flipped_out=int(LO.flipped_out.max()),
                 top10_overlap=int(LO.top10_overlap.min()), top20_overlap=int(LO.top20_overlap.min()), top50_overlap=int(LO.top50_overlap.min()), note=f"most influential sample: {LO.loc[LO.jaccard_unstable.idxmin(),'sample']}"))

# random subsampling of samples (composition): half of the cohort, 300 draws, stratified by tissue
ti, bi = np.where(tissue == "tumor")[0], np.where(tissue == "blood")[0]
sub = []
for _ in range(300):
    pick = np.concatenate([rng.choice(ti, len(ti) // 2, replace=False), rng.choice(bi, len(bi) // 2, replace=False)])
    m = np.zeros(shape[1], bool); m[pick] = True
    sub.append(compare("half", stat(nonref, ok30 & m[None, :]), "half"))
SB = pd.DataFrame(sub)
SB.to_csv(OUT / "subsample_half.tsv", sep="\t", index=False)
rows.append(dict(family="random half of samples (300 draws, stratified by tissue): median", scenario="median over draws", ranked=int(SB.ranked.median()), unstable=int(SB.unstable.median()),
                 spearman_vs_base=SB.spearman_vs_base.median(), jaccard_unstable=SB.jaccard_unstable.median(), flipped_in=int(SB.flipped_in.median()), flipped_out=int(SB.flipped_out.median()),
                 top10_overlap=int(SB.top10_overlap.median()), top20_overlap=int(SB.top20_overlap.median()), top50_overlap=int(SB.top50_overlap.median()), note=f"5th percentile Jaccard {SB.jaccard_unstable.quantile(.05):.2f}"))
RT = pd.DataFrame(rows)
RT.to_csv(OUT / "robustness_table.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(RT.drop(columns="note").round(3).to_string())

# ---- B340 -------------------------------------------------------------------------------------
v340 = V[V.sid == "B340"]
tum = V[V.tissue == "tumor"]
nsig = V[V.detection_status == "signal"]
key("B01", "B340", "B340 share of tumor 'signal' detections", "detection_status=signal in B340 / all signal in tumors", int((nsig.sid == "B340").sum()), int((nsig.tissue == "tumor").sum()), float((nsig.sid == "B340").sum() / max((nsig.tissue == "tumor").sum(), 1)), "results/main/classification.tsv", rep, "")
som = V[V.final_class == "somatic"]
key("B02", "B340", "Somatic-class records located in B340", "somatic records in B340 / all somatic records", int((som.sid == "B340").sum()), len(som), float((som.sid == "B340").mean()), "results/main/classification.tsv", rep, "all of them Low confidence")
unr_t = V[(V.final_class == "unresolved") & (V.tissue == "tumor")]
key("B03", "B340", "B340 share of tumor unresolved records", "unresolved in B340 / unresolved in tumors", int((unr_t.sid == "B340").sum()), len(unr_t), float((unr_t.sid == "B340").mean()), "results/main/classification.tsv", rep, "")
key("B04", "B340", "B340 share of all tumor records", "records in B340 / tumor records", len(v340), len(tum), float(len(v340) / len(tum)), "results/main/classification.tsv", rep, "reference for expectation under equal contribution: 1/38 = 2.6%")
q = flagged.set_index("sample")
b = q.loc[q.index.str.contains("B340")].iloc[0]
key("B05", "B340", "B340 outlier loci", "loci beyond median+5 MAD / eligible loci (qc.tsv)", int(b.outlier_loci), int(b.eligible_sites), float(b.outlier_rate), "results/main/qc.tsv", rep, f"cohort median outlier rate {q.outlier_rate.median():.4f}")

# sample-level instability burden relative to locus expectation; restrict to loci with low expected noise (<=4 bp) where MSI-like excess would be visible
short_mask = (loci.length <= 4).values & ~np.isnan(base_stat)
sc = []
stat_t = {t_: stat(nonref, ok30 & (tissue == t_)[None, :]) for t_ in ("tumor", "blood")}
for j, s_ in enumerate(sids):
    ok = ok30[:, j] & short_mask & (depth[:, j] >= 100) & ~np.isnan(stat_t[tissue[j]])
    x = nonref[ok, j]
    exp_ = stat_t[tissue[j]][ok]  # same-tissue cohort median (blood is noisier than tumor)
    sc.append(dict(sample=s_, tissue=tissue[j], n_loci=int(ok.sum()), median_excess=float(np.median(x - exp_)), frac_above_3pp=float(np.mean(x - exp_ > 0.03)), frac_above_5pp=float(np.mean(x - exp_ > 0.05)),
                   median_depth=float(np.nanmedian(depth[:, j]))))
SC = pd.DataFrame(sc).sort_values("frac_above_3pp", ascending=False)
SC["z_vs_tumors"] = np.nan
tt = SC[(SC.tissue == "tumor") & (SC["sample"] != "B340")].frac_above_3pp
SC["z_vs_tumors"] = np.where(SC.tissue == "tumor", (SC.frac_above_3pp - tt.mean()) / tt.std(), np.nan)
SC.to_csv(OUT / "sample_burden.tsv", sep="\t", index=False)
print(SC.head(8).to_string())
bb = SC[SC["sample"] == "B340"].iloc[0]
key("B06", "B340", "B340: share of short-run loci (3-4 bp) with VAF excess >3 pp over cohort median", "loci with nonref - cohort median > 0.03 / loci with depth>=100", "", "", float(bb.frac_above_3pp), "results/main/samples.tsv", rep, f"other tumors: mean {tt.mean():.4f}, max {tt.max():.4f}; z={bb.z_vs_tumors:.1f}; descriptive, not an MSI test")
rank_b = int((SC[SC.tissue == "tumor"].frac_above_3pp > bb.frac_above_3pp).sum() + 1)
key("B07", "B340", "B340 rank by burden among 38 tumors", "rank (1 = highest)", rank_b, 38, rank_b, "results/main/samples.tsv", rep, "")

# B340 impact on headline numbers
r_all = compare("x", base_stat, "x")
no340 = RT[RT.scenario == "exclude B340"].iloc[0]
key("B08", "B340", "Effect of excluding B340 on locus ranking (Spearman)", "Spearman rank correlation of cohort medians with/without B340", "", "", float(no340.spearman_vs_base), src, rep, f"top-10 overlap {int(no340.top10_overlap)}/10, top-20 {int(no340.top20_overlap)}/20, unstable set Jaccard {no340.jaccard_unstable:.3f}")
key("B09", "B340", "Effect of excluding B340 on number of loci with median >=5%", "count", int(no340.unstable), int(RT.iloc[0].unstable), int(no340.unstable), src, rep, f"baseline {int(RT.iloc[0].unstable)}")
cls_no340 = V[V.sid != "B340"].final_class.value_counts().to_dict()
key("B10", "B340", "Somatic-class records without B340", "count", int(cls_no340.get("somatic", 0)), int((V.final_class == "somatic").sum()), int(cls_no340.get("somatic", 0)), "results/main/classification.tsv", rep, "classification of the other 66 samples is unchanged by construction (per-sample tests, LOO background)")
print(cls_no340, v340.final_class.value_counts().to_dict())

key("V01", "robustness", "LOSO: minimum Spearman of locus ranking over 67 leave-one-sample-out runs", "min over runs", "", "", float(LO.spearman_vs_base.min()), src, rep, f"minimum top-10 overlap {int(LO.top10_overlap.min())}/10")
key("V02", "robustness", "LOSO: minimum Jaccard of unstable set (median>=5%)", "min over runs", "", "", float(LO.jaccard_unstable.min()), src, rep, f"most influential sample {LO.loc[LO.jaccard_unstable.idxmin(),'sample']}; max loci flipping {int((LO.flipped_in+LO.flipped_out).max())}")
key("V03", "robustness", "Half-cohort subsampling: median Jaccard of unstable set", "median over 300 stratified draws", "", "", float(SB.jaccard_unstable.median()), src, rep, f"5th percentile {SB.jaccard_unstable.quantile(.05):.3f}; median Spearman {SB.spearman_vs_base.median():.3f}")
tv = RT[RT.scenario.str.startswith("tumor only")].iloc[0]; bv = RT[RT.scenario.str.startswith("blood only")].iloc[0]
key("V04", "robustness", "Tumor-only vs all: Spearman / Jaccard", "", "", "", float(tv.spearman_vs_base), src, rep, f"Jaccard {tv.jaccard_unstable:.3f}; blood-only Spearman {bv.spearman_vs_base:.3f}, Jaccard {bv.jaccard_unstable:.3f}")
for t in (0.02, 0.03, 0.10, 0.20):
    r = RT[RT.scenario == f"threshold {t:.0%}"].iloc[0]
    key(f"V05_{int(t*100)}", "robustness", f"Loci with cohort median >= {t:.0%}", "count", int(r.unstable), int(r.ranked), int(r.unstable), src, rep, "threshold sensitivity")

import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].hist(LO.spearman_vs_base, bins=20, color="#9a9a9a"); ax[0].axvline(LO[LO["sample"] == "B340"].spearman_vs_base.iloc[0], color="#d92030", label="without B340")
ax[0].set_xlabel("Spearman vs full cohort"); ax[0].set_ylabel("leave-one-sample-out runs"); ax[0].legend(frameon=False); ax[0].set_title("Ranking is stable to any single sample")
col = np.where(SC.tissue == "tumor", "#d92030", "#2b2b2b")
ax[1].scatter(range(len(SC)), SC.frac_above_3pp.values * 100, c=col, s=14)
for i, (s_, y) in enumerate(zip(SC["sample"], SC.frac_above_3pp)):
    if i < 3: ax[1].annotate(s_, (i, y * 100), textcoords="offset points", xytext=(6, 0), fontsize=8)
ax[1].set_xlabel("samples ranked by burden"); ax[1].set_ylabel("% of 3–4 bp loci with excess >3 pp"); ax[1].set_title("Sample burden (red tumor, black blood)")
for a_ in ax: a_.spines[["top", "right"]].set_visible(False)
savefig(fig, "F02_robustness_b340.png")
