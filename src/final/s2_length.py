"""S2. Instability vs homopolymer length: group sizes, conditional probabilities, enrichment vs panel composition."""

import numpy as np
import pandas as pd
from scipy import stats

from src.final.common import OUT, RES, UNSTABLE, FIG, key, regions, savefig, wilson

R = regions()
cv = pd.read_table(RES / "ml/cv_predictions.tsv")
cv["locus"] = cv.hp_id_ml.str.extract(r"^(chr\w+)_(\d+)_")[0] + ":" + cv.hp_id_ml.str.extract(r"^(chr\w+)_(\d+)_")[1]
cv["base"] = cv.hp_id_ml.str[-3:].str.extract(r"([ACGT])")[0]
cv["unstable_ml"] = cv.noise_tumor >= UNSTABLE
M = R.merge(cv[["locus", "noise_tumor", "noise_blood", "unstable_ml"]], on="locus", how="left")
M["cons"] = M.region_category.eq("consistently_unstable")
M["cons_or_pot"] = M.region_category.isin(["consistently_unstable", "potentially_unstable"])
M["med5"] = M.median_nonref >= UNSTABLE
for column in ("cons", "cons_or_pot", "med5"):
    M[column] = M[column].astype("boolean").where(M.primary_rank.notna())
M["short"] = M.length <= 5
M.to_csv(OUT / "locus_master.tsv", sep="\t", index=False)
src = "results/main/regions.tsv; results/ml/cv_predictions.tsv"
rep = "python -m src.final.s2_length"

# ---- definitions are not interchangeable -------------------------------------------------------
defs = {"U_cons": "region_category == consistently_unstable (bootstrap 95% CI of cohort median > 5%)",
        "U_cons_pot": "consistently or potentially unstable",
        "U_med5": "cohort median non-reference fraction >= 5% (exact-flank, tumor+blood)",
        "U_ml": "median tumor non-reference fraction >= 5% (alignment-based; the ML target)"}
rows = []
for k_, col in (("U_cons", "cons"), ("U_cons_pot", "cons_or_pot"), ("U_med5", "med5"), ("U_ml", "unstable_ml")):
    d = M[M[col].notna()]
    n = int(d[col].sum())
    sh = int((d[col] & d.short).sum())
    rows.append(dict(definition=k_, rule=defs[k_], loci_evaluable=len(d), unstable=n, short_3_5=sh, long_6plus=n - sh, share_short=sh / n))
dfn = pd.DataFrame(rows)
dfn.to_csv(OUT / "instability_definitions.tsv", sep="\t", index=False)
print(dfn.to_string())
for r in rows:
    key(f"I_{r['definition']}", "instability", f"Unstable loci: {r['definition']}", r["rule"], r["unstable"], r["loci_evaluable"], r["unstable"] / r["loci_evaluable"], src, rep, "definitions differ; 58 'consistently unstable' and 58 short ML-positive loci are two different sets" if r["definition"] in ("U_cons", "U_ml") else "")
ov = M[M.cons & M.unstable_ml.fillna(False)]
union = M[M.cons | M.unstable_ml.fillna(False)]
key("I_overlap", "instability", "Overlap U_cons and U_ml", "|U_cons ∩ U_ml| / |U_cons ∪ U_ml|", len(ov), len(union), len(ov) / len(union), src, rep, "Jaccard index")

# ---- P(unstable | length) with the ML-target definition and the cohort definition ------------------------
def table(col, label):
    d = M[M[col].notna()].copy()
    d[col] = d[col].astype(bool)
    g = d.groupby("length").agg(loci=(col, "size"), unstable=(col, "sum"))
    g["p_unstable"] = g.unstable / g.loci
    g[["ci_lo", "ci_hi"]] = [wilson(k_, n) for k_, n in zip(g.unstable, g.loci)]
    g["share_of_panel"] = g.loci / g.loci.sum()
    g["share_of_unstable"] = g.unstable / g.unstable.sum()
    g["enrichment"] = g.share_of_unstable / g.share_of_panel
    g.insert(0, "definition", label)
    return g.reset_index()

T = pd.concat([table("unstable_ml", "U_ml (tumor median >=5%, n=1392)"), table("cons", f"U_cons (category, n={M.cons.count()})")])
T.to_csv(OUT / "length_conditional.tsv", sep="\t", index=False)
print(T.to_string())

for col, label, tag in (("unstable_ml", "U_ml", "ml"), ("cons", "U_cons", "cons")):
    d = M[M[col].notna()].copy()
    d[col] = d[col].astype(bool)
    a = int((d[col] & d.short).sum()); b = int((~d[col] & d.short).sum())
    c = int((d[col] & ~d.short).sum()); e = int((~d[col] & ~d.short).sum())
    n_u = a + c
    p_short_panel = (a + b) / len(d)
    exp_short = n_u * p_short_panel
    odds, p = stats.fisher_exact([[c, e], [a, b]])  # long vs short
    risk_s, risk_l = a / (a + b), c / (c + e)
    # RR CI (log method)
    se = np.sqrt(1 / max(c, 1) - 1 / (c + e) + 1 / max(a, 1) - 1 / (a + b))
    rr = risk_l / risk_s
    key(f"L_{tag}_short_share", "length", f"Share of unstable loci that are short (3-5 bp), {label}", "unstable & length<=5 / unstable", a, n_u, a / n_u, src, rep, "share depends on the definition of unstable")
    key(f"L_{tag}_short_panel", "length", "Share of loci that are short (3-5 bp)", "length<=5 / evaluable loci", a + b, len(d), p_short_panel, src, rep, "")
    key(f"L_{tag}_short_exp", "length", f"Expected short unstable loci if risk ignored length, {label}", "n_unstable x share of short loci", float(exp_short), n_u, float(exp_short), src, rep, f"observed {a}")
    key(f"L_{tag}_p_short", "length", f"P(unstable | short 3-5 bp), {label}", "unstable short / short loci", a, a + b, risk_s, src, rep, "Wilson 95%% CI {:.3f}-{:.3f}".format(*wilson(a, a + b)).replace("%%","%"))
    key(f"L_{tag}_p_long", "length", f"P(unstable | long >=6 bp), {label}", "unstable long / long loci", c, c + e, risk_l, src, rep, "Wilson 95%% CI {:.3f}-{:.3f}".format(*wilson(c, c + e)).replace("%%","%"))
    key(f"L_{tag}_rr", "length", f"Risk ratio long vs short, {label}", "P(unst|long)/P(unst|short)", "", "", rr, src, rep, f"log-method 95% CI {np.exp(np.log(rr)-1.96*se):.1f}-{np.exp(np.log(rr)+1.96*se):.1f}; Fisher p={p:.2e}")
    print(label, dict(short_unst=a, short_stable=b, long_unst=c, long_stable=e, exp_short=round(exp_short, 1), rr=round(rr, 1), fisher_p=p))

# ---- trend within short runs (3,4,5), and base composition -----------------------------------
d = M[M.short & M.unstable_ml.notna()].copy()
d["u"] = d.unstable_ml.astype(bool)
x = d.length.values.astype(float)
# Cochran-Armitage trend test on 3,4,5
tab = d.groupby("length").u.agg(["sum", "size"])
w = np.array(tab.index, float); r = tab["sum"].values; n = tab["size"].values
N = n.sum(); pbar = r.sum() / N
T_ = (w * (r - n * pbar)).sum()
V_ = pbar * (1 - pbar) * ((n * w ** 2).sum() - (n * w).sum() ** 2 / N)
z = T_ / np.sqrt(V_)
key("L_trend", "length", "Trend of P(unstable) over 3,4,5 bp (Cochran-Armitage z)", "z of linear trend", "", "", float(z), src, rep, f"p={2*stats.norm.sf(abs(z)):.1e}; rates {dict(zip(tab.index, (r/n).round(3)))}")
d["gc"] = d.base.isin(["G", "C"])
bt = d.groupby(["length", "base"]).u.agg(["sum", "size"])
bt["p"] = bt["sum"] / bt["size"]
bt.to_csv(OUT / "short_by_base.tsv", sep="\t")
# Mantel-Haenszel-like: base effect stratified by length via logistic regression
import statsmodels.api as sm
Xd = pd.get_dummies(d[["length", "base"]].astype({"length": "category"}), drop_first=True).astype(float)
mod = sm.Logit(d.u.astype(float), sm.add_constant(Xd)).fit(disp=0)
ci = mod.conf_int()
base_or = pd.DataFrame({"OR": np.exp(mod.params), "lo": np.exp(ci[0]), "hi": np.exp(ci[1]), "p": mod.pvalues})
base_or.to_csv(OUT / "short_base_logit.tsv", sep="\t")
print(base_or.round(3))
for b_ in [c for c in base_or.index if c.startswith("base_")]:
    key(f"L_base_{b_[-1]}", "length", f"Odds ratio unstable, base {b_[-1]} vs A (short runs, adjusted for length)", "logistic regression: unstable ~ length + base", "", "", float(base_or.loc[b_, "OR"]), src, rep, f"95% CI {base_or.loc[b_,'lo']:.2f}-{base_or.loc[b_,'hi']:.2f}; p={base_or.loc[b_,'p']:.2g}; loci are not independent within amplicons")

# ---- cohort median vs length (ranked loci), as in README --------------------------------------
rk = M[M.callable_samples >= 10]
mt = rk.groupby("length").median_nonref.agg(["size", "median", "min", "max"])
mt.to_csv(OUT / "length_median_nonref.tsv", sep="\t")
for ln, rw in mt.iterrows():
    key(f"L_med_{ln}", "length", f"Median cohort non-reference fraction at length {ln}", "median over ranked loci of per-locus median", int(rw["size"]), "", float(rw["median"]), "results/main/regions.tsv", rep, f"range {rw['min']:.3f}-{rw['max']:.3f}")

# ---- plot ----------------------------------------------------------------------------------------
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
t = T[T.definition.str.startswith("U_ml")]
ax[0].bar(t.length.astype(str), t.share_of_panel, width=.4, label="share of panel", align="edge", color="#9a9a9a")
ax[0].bar(t.length.astype(str), t.share_of_unstable, width=-.4, label="share of unstable (tumor ≥5%)", align="edge", color="#d92030")
ax[0].set_yscale("log"); ax[0].set_ylabel("share of loci"); ax[0].set_xlabel("homopolymer length, bp"); ax[0].legend(frameon=False); ax[0].set_title("Composition: panel vs unstable set")
ax[1].errorbar(range(len(t)), t.p_unstable, yerr=[t.p_unstable - t.ci_lo, t.ci_hi - t.p_unstable], fmt="o", color="#d92030", capsize=3)
for i, (n_, k_) in enumerate(zip(t.loci, t.unstable)):
    ax[1].annotate(f"{k_}/{n_}", (i, t.p_unstable.iloc[i]), textcoords="offset points", xytext=(8, -3), fontsize=8)
ax[1].set_xticks(range(len(t))); ax[1].set_xticklabels(t.length.astype(str)); ax[1].set_ylabel("P(unstable | length), Wilson 95% CI"); ax[1].set_xlabel("homopolymer length, bp"); ax[1].set_title("Risk per locus")
for a_ in ax: a_.spines[["top", "right"]].set_visible(False)
savefig(fig, "F01_length_risk.png")
