"""S4. Read-direction asymmetry, Q20 filtering (selection vs filtering), insertions vs deletions."""

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import wilcoxon

from src.final import mats as M
from src.final.common import OUT, UNSTABLE, key, savefig, variants, wilson

rep = "python -m src.final.s4_strand_q20_indel"
src = "results/main/samples.tsv; results/main/classification.tsv"
loci = M.loci
rng = np.random.default_rng(7)


def bh(p):
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    v = ~np.isnan(p)
    pv = p[v]
    o = np.argsort(pv)
    n = len(pv)
    adj = pv[o] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(adj, 1)
    q[v] = out
    return q


# ======================= 1. DIRECTION ASYMMETRY =======================================================
f_nr = 1 - M.fref / np.where(M.fd > 0, M.fd, np.nan)
r_nr = 1 - M.rref / np.where(M.rd_ > 0, M.rd_, np.nan)
good = M.ok30 & (M.fd >= 10) & (M.rd_ >= 10)
f_m = np.where(good, f_nr, np.nan); r_m = np.where(good, r_nr, np.nan)
n_ok = good.sum(1)
rows = []
for i in range(len(loci)):
    if n_ok[i] < 10:
        rows.append((np.nan,) * 5); continue
    a, b = f_m[i][good[i]], r_m[i][good[i]]
    d = a - b
    try:
        p = wilcoxon(a, b, zero_method="zsplit").pvalue if np.any(d != 0) else 1.0
    except ValueError:
        p = 1.0
    rows.append((np.median(a), np.median(b), np.median(d), p, n_ok[i]))
A = pd.DataFrame(rows, columns=["fwd_median", "rev_median", "median_paired_diff", "p", "n_samples"])
A["q"] = bh(A.p.values)
A["gap"] = (A.fwd_median - A.rev_median).abs()
A = pd.concat([loci, A], axis=1)
A["cohort_median"] = M.med(M.nonref, M.ok30)
A["higher_dir"] = np.where(A.fwd_median > A.rev_median, "fwd", "rev")
comp = str.maketrans("ACGT", "TGCA")
A["base_high_dir"] = np.where(A.higher_dir == "fwd", A.base, A.base.map(lambda b: b.translate(comp)))
A.loc[A.gap.isna() | A.gap.eq(0), ["higher_dir", "base_high_dir"]] = pd.NA
A.to_csv(OUT / "strand_asymmetry.tsv", sep="\t", index=False)
ev = A[A.n_samples.notna()]
print(len(ev), "loci evaluable")
for th in (0.05, 0.10, 0.20):
    sig = (ev.q < 0.01) & (ev.gap >= th)
    key(f"S01_{int(th*100)}", "strand", f"Loci with direction asymmetry >= {int(th*100)} pp (BH q<0.01)", "paired Wilcoxon fwd vs rev over samples; |median fwd - median rev| >= threshold", int(sig.sum()), len(ev), float(sig.mean()), src, rep, "sample-level pairing; loci within an amplicon are not independent")
sig20 = (ev.q < 0.01) & (ev.gap >= 0.20)
sig10 = (ev.q < 0.01) & (ev.gap >= 0.10)
bylen = ev.assign(sig10=sig10, sig20=sig20).groupby("length").agg(loci=("gap", "size"), asym10=("sig10", "sum"), asym20=("sig20", "sum"), median_gap=("gap", "median"))
bylen["share10"] = bylen.asym10 / bylen.loci
bylen.to_csv(OUT / "strand_by_length.tsv", sep="\t")
print(bylen)
bybase = ev.assign(sig10=sig10).groupby("base").agg(loci=("gap", "size"), asym10=("sig10", "sum"))
bybase["share10"] = bybase.asym10 / bybase.loci
print(bybase)
hb = ev[sig10].base_high_dir.value_counts()
print("base read in the noisier direction (asym>=10pp):", hb.to_dict())
key("S02", "strand", "Asymmetric loci (>=10 pp): noisier direction reads G/C vs A/T", "count of asymmetric loci whose noisier read direction reads G or C", int(hb.reindex(["G", "C"]).fillna(0).sum()), int(hb.sum()), float(hb.reindex(["G", "C"]).fillna(0).sum() / hb.sum()), src, rep, f"base read in the noisier direction: {hb.to_dict()}; GC share of ALL evaluable loci {ev.base.isin(['G','C']).mean():.2f}")

# effect on conclusions
unst = ev.cohort_median >= UNSTABLE
a_un = ev[unst]
key("S03", "strand", "Share of unstable loci (cohort median>=5%) with >=20 pp direction gap", "unstable loci with q<0.01 & gap>=20pp / unstable loci", int((sig20 & unst).sum()), int(unst.sum()), float((sig20 & unst).sum() / unst.sum()), src, rep, "")
key("S03b", "strand", "Share of unstable loci with >=10 pp direction gap", "", int((sig10 & unst).sum()), int(unst.sum()), float((sig10 & unst).sum() / unst.sum()), src, rep, "")
for K in (10, 20, 50):
    top = ev.sort_values("cohort_median", ascending=False).head(K)
    n20 = int(((top.q < 0.01) & (top.gap >= 0.20)).sum())
    key(f"S04_{K}", "strand", f"Top-{K} ranked loci with >=20 pp direction gap", "count among top-K by cohort median", n20, K, n20 / K, src, rep, "")
# direction-robust statistic
both5 = (ev.fwd_median >= UNSTABLE) & (ev.rev_median >= UNSTABLE)
one5 = ((ev.fwd_median >= UNSTABLE) ^ (ev.rev_median >= UNSTABLE))
key("S05", "strand", "Unstable loci (cohort median>=5%) where only ONE read direction reaches 5%", "XOR over directions among unstable loci", int((one5 & unst).sum()), int(unst.sum()), float((one5 & unst).sum() / unst.sum()), src, rep, "such loci are direction-specific, not run-length slippage alone")
robust = (np.minimum(ev.fwd_median, ev.rev_median) >= UNSTABLE)
key("S06", "strand", "Loci unstable in BOTH directions (min(fwd,rev)>=5%)", "count", int(robust.sum()), len(ev), float(robust.mean()), src, rep, f"direction-averaged definition gives {int(unst.sum())}")
rk_all = ev.cohort_median.rank(ascending=False)
rk_min = np.minimum(ev.fwd_median, ev.rev_median).rank(ascending=False)
key("S07", "strand", "Rank agreement: cohort median vs min(direction)", "Spearman", "", "", float(stats.spearmanr(rk_all, rk_min)[0]), src, rep, f"top-20 overlap {len(set(rk_all.nsmallest(20).index) & set(rk_min.nsmallest(20).index))}/20; top-50 {len(set(rk_all.nsmallest(50).index) & set(rk_min.nsmallest(50).index))}/50")
# among length 3-4 unstable
short_u = ev[unst & (ev.length <= 4)]
key("S08", "strand", "Unstable 3-4 bp loci with >=10 pp direction gap", "count", int((sig10 & unst & (ev.length <= 4)).sum()), len(short_u), float((sig10 & unst & (ev.length <= 4)).sum() / max(len(short_u), 1)), src, rep, "short loci: asymmetry is the typical reason for instability")
long_u = ev[unst & (ev.length >= 6)]
key("S09", "strand", "Unstable >=6 bp loci with >=10 pp direction gap", "count", int((sig10 & unst & (ev.length >= 6)).sum()), len(long_u), float((sig10 & unst & (ev.length >= 6)).sum() / max(len(long_u), 1)), src, rep, "")

# ======================= 2. Q20: selection vs filtering ======================================
okq = (M.q20d >= 30) & M.ok30
full_all = M.med(M.nonref, M.ok30)            # all eligible samples
full_sub = M.med(M.nonref, okq)               # same samples as Q20 set, all bases
q20_sub = M.med(M.q20n, okq)                  # Q20 reads in those samples
nq = okq.sum(1)
loc_q = pd.DataFrame(dict(length=loci.length, base=loci.base, gene=loci.gene, cat=loci.region_category, n_all=M.ok30.sum(1), n_q20=nq,
                          full_all=full_all, full_sub=full_sub, q20_sub=q20_sub))
loc_q["selection"] = loc_q.full_sub - loc_q.full_all
loc_q["filtering"] = loc_q.q20_sub - loc_q.full_sub
loc_q["total"] = loc_q.q20_sub - loc_q.full_all
loc_q.to_csv(OUT / "q20_decomposition.tsv", sep="\t", index=False)
pair_cov = []
for ln, g in loci.groupby("length"):
    idx = g.index.values
    tot = M.ok30[idx].sum(); q = okq[idx].sum()
    pair_cov.append(dict(length=ln, loci=len(idx), pairs_depth30=int(tot), pairs_q20_depth30=int(q), retained=q / tot,
                         loci_with_q20_check=int((nq[idx] >= 10).sum())))
PC = pd.DataFrame(pair_cov)
PC.to_csv(OUT / "q20_coverage_by_length.tsv", sep="\t", index=False)
print(PC)
tot_pairs, q_pairs = int(M.ok30.sum()), int(okq.sum())
key("Q01", "q20", "Sample x locus pairs retaining >=30 Q20 spanning reads", "pairs with q20_depth>=30 & depth>=30 / pairs with depth>=30", q_pairs, tot_pairs, q_pairs / tot_pairs, src, rep, "Q20 here = every base from the anchor through the run has Phred>=20")
# pooled read retention
spanning = np.nansum(np.where(M.ok30, M.depth, 0)); q20_reads = np.nansum(np.where(M.ok30, M.q20d, 0))
key("Q02", "q20", "Share of spanning reads that are all-Q20", "sum q20_depth / sum depth over pairs with depth>=30", int(q20_reads), int(spanning), float(q20_reads / spanning), src, rep, "")
for ln in (3, 4, 5, 6, 7, 8, 13, 14):
    r = PC[PC.length == ln].iloc[0]
    key(f"Q03_{ln}", "q20", f"Pairs retained at Q20, length {ln}", "pairs q20_depth>=30 / pairs depth>=30", int(r.pairs_q20_depth30), int(r.pairs_depth30), float(r.retained), src, rep, f"loci with Q20 check possible (>=10 samples): {int(r.loci_with_q20_check)}/{int(r.loci)}")
chk = loc_q[loc_q.n_q20 >= 10]
key("Q04", "q20", "Loci where the Q20 check is possible (>=10 samples with >=30 Q20 reads)", "loci with n_q20>=10", len(chk), len(loc_q), len(chk) / len(loc_q), src, rep, f"all 1393 would need >=10 samples; lengths >=7 mostly lack Q20 coverage")
for col, nm in (("selection", "selection (sample loss)"), ("filtering", "filtering (Q20 vs all bases, same samples)"), ("total", "total")):
    x = chk[col]
    key(f"Q05_{col}", "q20", f"Q20 effect on cohort median, {nm}: median change (pp)", "q20_sub - full_all (total), full_sub - full_all (selection), q20_sub - full_sub (filtering); median over loci", "", len(chk), float(x.median() * 100), src, rep, f"IQR {x.quantile(.25)*100:.2f} to {x.quantile(.75)*100:.2f} pp; loci with |change|>1pp: {(x.abs()>0.01).sum()}")
dec = chk.groupby("length")[["selection", "filtering", "total"]].median() * 100
dec["n_loci"] = chk.groupby("length").size()
dec.to_csv(OUT / "q20_decomposition_by_length.tsv", sep="\t")
print(dec.round(3))
# relative reduction of noise by Q20
nz = chk[chk.full_sub > 0.005]
rel = 1 - nz.q20_sub / nz.full_sub
key("Q06", "q20", "Median relative reduction of noise by Q20 filtering (same samples)", "median over loci of 1 - q20_median/full_median (full_median>0.5%)", "", len(nz), float(rel.median()), src, rep, f"IQR {rel.quantile(.25):.2f}-{rel.quantile(.75):.2f}")
# category change driven by filtering vs sample loss
cons = chk[chk.cat.isin(["consistently_unstable", "potentially_unstable", "quality_sensitive"])]
qs = loc_q[loc_q.cat == "quality_sensitive"]
key("Q07", "q20", "Quality-sensitive loci", "region_category == quality_sensitive", len(qs), len(loc_q), len(qs) / len(loc_q), src, rep, f"median selection effect {qs.selection.median()*100:.2f} pp, median filtering effect {qs.filtering.median()*100:.2f} pp; loci with evaluable Q20: {(qs.n_q20>=10).sum()}")
# pair-level: paired difference of read fractions within Q20-eligible pairs by length
pl = []
dq = M.nonref - M.q20n
for ln, g in loci.groupby("length"):
    idx = g.index.values
    sel = okq[idx]
    x = dq[idx][sel]
    pl.append(dict(length=ln, pairs=int(sel.sum()), median_drop_pp=float(np.median(x) * 100) if len(x) else np.nan, mean_drop_pp=float(np.mean(x) * 100) if len(x) else np.nan))
PLd = pd.DataFrame(pl); PLd.to_csv(OUT / "q20_pair_drop_by_length.tsv", sep="\t", index=False); print(PLd)

# ======================= 3. Insertions vs deletions ===============================================
V = variants()
ok_v = V[(V.depth >= 30) & (V.delta.isin([-2, -1, 1, 2]))].copy()
byd = ok_v.groupby(["length", "delta"]).alt_count.sum().unstack(fill_value=0)
byd.to_csv(OUT / "indel_reads_by_length.tsv", sep="\t")
print(byd)
# per-locus paired comparison (ranked loci): median del vs ins fraction
dm = M.med(M.dele, M.ok30); im = M.med(M.ins, M.ok30)
D = pd.DataFrame(dict(length=loci.length, base=loci.base, amplicon=loci.amplicon_id, del_med=dm, ins_med=im)).dropna()
D["diff"] = D.del_med - D.ins_med
# pooled read ratio per locus from variants
res = []
for ln, g in D.groupby("length"):
    nonzero = g[(g.del_med > 0) | (g.ins_med > 0)]
    k_del = int((nonzero["diff"] > 0).sum()); k_ins = int((nonzero["diff"] < 0).sum())
    sign_p = stats.binomtest(k_del, k_del + k_ins, 0.5).pvalue if (k_del + k_ins) > 0 else np.nan
    # cluster bootstrap by amplicon for median(diff)
    amps = nonzero.amplicon.unique()
    bs = []
    gb = {a: nonzero[nonzero.amplicon == a]["diff"].values for a in amps}
    for _ in range(1000):
        pick = rng.choice(amps, len(amps))
        bs.append(np.median(np.concatenate([gb[a] for a in pick])))
    res.append(dict(length=ln, loci=len(g), loci_nonzero=len(nonzero), median_del_pct=g.del_med.median() * 100, median_ins_pct=g.ins_med.median() * 100,
                    loci_del_gt_ins=k_del, loci_ins_gt_del=k_ins, share_del_gt_ins=k_del / max(k_del + k_ins, 1), sign_p=sign_p,
                    median_diff_pp=nonzero["diff"].median() * 100, ci_lo_pp=np.percentile(bs, 2.5) * 100, ci_hi_pp=np.percentile(bs, 97.5) * 100))
ID = pd.DataFrame(res)
ID["sign_q"] = bh(ID.sign_p.values)
ID.to_csv(OUT / "indel_asymmetry_by_length.tsv", sep="\t", index=False)
print(ID.round(4).to_string())
for _, r in ID.iterrows():
    key(f"X01_{int(r.length)}", "indel", f"Deletion minus insertion (pp), length {int(r.length)}", "median over loci of per-locus median(del fraction) - median(ins fraction); loci with any non-ref", int(r.loci_nonzero), int(r.loci), float(r.median_diff_pp), "results/main/samples.tsv", rep, f"amplicon-cluster bootstrap 95% CI {r.ci_lo_pp:.2f} to {r.ci_hi_pp:.2f}; del>ins in {int(r.loci_del_gt_ins)}/{int(r.loci_del_gt_ins+r.loci_ins_gt_del)} loci, sign-test BH q={r.sign_q:.2g}")
# pooled reads -1 vs +1 over all sample x locus pairs with depth>=30
tot_m1 = int(ok_v[ok_v.delta == -1].alt_count.sum()); tot_p1 = int(ok_v[ok_v.delta == 1].alt_count.sum())
key("X02", "indel", "Reads with -1 vs +1 length change (all loci, depth>=30)", "sum alt reads delta=-1 / sum alt reads delta=+1", tot_m1, tot_p1, tot_m1 / tot_p1, src, rep, "read-level pooled; dominated by high-depth long runs")
# per-sample consistency: fraction of samples in which -1 reads > +1 reads, by length group
ps = ok_v[ok_v.delta.isin([-1, 1])].assign(grp=lambda d: np.where(d.length <= 5, "3-5", "6+")).groupby(["sample", "tissue", "grp", "delta"]).alt_count.sum().unstack(fill_value=0).reset_index()
ps["del_gt_ins"] = ps[-1] > ps[1]
sc = ps.groupby("grp").del_gt_ins.agg(["sum", "size"])
for g_, r in sc.iterrows():
    key(f"X03_{g_}", "indel", f"Samples with more -1 than +1 reads, loci of length {g_}", "samples where sum(-1 reads) > sum(+1 reads)", int(r["sum"]), int(r["size"]), float(r["sum"] / r["size"]), "results/main/classification.tsv", rep, "robustness of the direction of the indel bias across samples")
# by strand: within asymmetric-vs-symmetric loci -1/+1 ratio
st = ok_v[ok_v.delta.isin([-1, 1])].groupby(["delta"])[["forward", "reverse"]].sum()
print(st)
tis = ok_v[ok_v.delta.isin([-1, 1])].groupby(["tissue", "delta"]).alt_count.sum().unstack()
tis["ratio_m1_p1"] = tis[-1] / tis[1]
print(tis)
for t_, r in tis.iterrows():
    key(f"X04_{t_}", "indel", f"-1/+1 read ratio, {t_}", "sum reads delta=-1 / delta=+1", int(r[-1]), int(r[1]), float(r.ratio_m1_p1), src, rep, "")

# plots
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(15, 4))
ev2 = ev.copy()
ax[0].scatter(ev2.rev_median * 100, ev2.fwd_median * 100, s=6, c=np.where((ev2.q < 0.01) & (ev2.gap >= 0.1), "#d92030", "#9a9a9a"), alpha=.7)
ax[0].plot([0, 100], [0, 100], "k--", lw=.7); ax[0].set_xscale("symlog", linthresh=1); ax[0].set_yscale("symlog", linthresh=1)
ax[0].set_xlabel("reverse-read non-ref, % (median)"); ax[0].set_ylabel("forward-read non-ref, %"); ax[0].set_title(f"Direction asymmetry: {int(sig10.sum())}/{len(ev)} loci ≥10 pp")
ax[1].bar(PC.length.astype(str), PC.retained * 100, color="#2b2b2b"); ax[1].set_ylabel("pairs retaining ≥30 Q20 reads, %"); ax[1].set_xlabel("homopolymer length"); ax[1].set_title("Q20: lost coverage by length")
w = .38; x = np.arange(len(ID))
ax[2].bar(x - w / 2, ID.median_del_pct, w, label="deletions", color="#d92030"); ax[2].bar(x + w / 2, ID.median_ins_pct, w, label="insertions", color="#2b2b2b")
ax[2].set_xticks(x); ax[2].set_xticklabels(ID.length.astype(int)); ax[2].set_yscale("symlog", linthresh=.1); ax[2].set_ylabel("median per-locus fraction, %"); ax[2].set_xlabel("homopolymer length"); ax[2].legend(frameon=False); ax[2].set_title("Deletions vs insertions")
for a_ in ax: a_.spines[["top", "right"]].set_visible(False)
savefig(fig, "F03_strand_q20_indel.png")
