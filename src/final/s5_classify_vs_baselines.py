"""S5. Classification value vs simple baseline rules, calibration & simulation checks."""

import numpy as np
import pandas as pd

from src.shared.common import link_result
from src.final.common import OUT, RES, key, savefig, variants

V = variants()
src = "results/main/classification.tsv; results/main_summary/null_calibration.tsv; results/main_summary/fn_metrics.tsv"
rep = "python -m src.final.s5_classify_vs_baselines"

# ---- Baseline rules on the exact same 158,306 records -----------------------------------------
# B1: Naive VAF thresholds (depth >= 30, alt >= 5):
#     VAF >= 0.85 or 0.30 <= VAF <= 0.70 -> germline_like; 0.05 <= VAF < 0.30 -> somatic_like; else noise; depth < 30 -> unresolved
def b1_naive_vaf(df):
    out = np.full(len(df), "noise", dtype=object)
    low = df.depth < 30
    ok = (df.depth >= 30) & (df.alt_count >= 5)
    ger = ok & ((df.vaf >= 0.85) | ((df.vaf >= 0.30) & (df.vaf <= 0.70)))
    som = ok & (df.vaf >= 0.05) & (df.vaf < 0.30)
    out[som] = "somatic_like"
    out[ger] = "germline_like"
    out[low] = "unresolved"
    return out


# B2: VAF + strand balance (depth>=100, alt>=5, fwd_depth>=20, rev_depth>=20, strand VAF ratio <= 3x)
def b2_vaf_strand(df):
    out = np.full(len(df), "noise", dtype=object)
    low = df.depth < 30
    f_vaf = df.forward / df.forward_depth.replace(0, np.nan)
    r_vaf = df.reverse / df.reverse_depth.replace(0, np.nan)
    hi = np.maximum(f_vaf, r_vaf)
    lo = np.minimum(f_vaf, r_vaf)
    bal = (df.forward_depth >= 20) & (df.reverse_depth >= 20) & (lo > 0) & (hi / lo <= 3.0)
    ok = (df.depth >= 100) & (df.alt_count >= 5) & bal
    ger = ok & ((df.vaf >= 0.85) | ((df.vaf >= 0.30) & (df.vaf <= 0.70)))
    som = ok & (df.vaf >= 0.05) & (df.vaf < 0.30)
    out[som] = "somatic_like"
    out[ger] = "germline_like"
    out[low] = "unresolved"
    return out


# B3: VAF + strand balance + naive cohort prevalence filter (exclude alleles seen at VAF>=5% in >20% of samples)
def b3_vaf_strand_prev(df):
    base = b2_vaf_strand(df)
    prev = df.groupby("allele_id").vaf.transform(lambda x: (x >= 0.05).mean())
    # Note: allele_id only has rows where alt>=1, so compute prevalence over 67 samples
    n_ge5 = df.assign(ge5=df.vaf >= 0.05).groupby("allele_id").ge5.transform("sum") / 67.0
    out = base.copy()
    mask = (n_ge5 > 0.20) & np.isin(out, ["somatic_like", "germline_like"])
    out[mask] = "noise"
    return out


# B4: VAF + strand + same-tissue background excess (>=3 pp over median background, no statistical test)
def b4_vaf_strand_bg(df):
    base = b2_vaf_strand(df)
    out = base.copy()
    mask = ((df.vaf - df.bg_rate) < 0.03) & np.isin(out, ["somatic_like", "germline_like"])
    out[mask] = "noise"
    return out


# Collapse our pipeline to comparable buckets (germline, somatic, unresolved, noise)
ours = V.final_class.values
b1 = b1_naive_vaf(V)
b2 = b2_vaf_strand(V)
b3 = b3_vaf_strand_prev(V)
b4 = b4_vaf_strand_bg(V)

methods = {
    "B1_naive_vaf": b1,
    "B2_vaf_strand": b2,
    "B3_vaf_strand_prev": b3,
    "B4_vaf_strand_bg": b4,
    "Pipeline_calibrated_BB": ours,
}

# Summary table: how many records flagged as non-noise (candidate/review workload)
rows = []
for name, pred in methods.items():
    s = pd.Series(pred)
    n_ger = int(s.isin(["germline", "germline_like"]).sum())
    n_som = int(s.isin(["somatic", "somatic_like"]).sum())
    n_unr = int((s == "unresolved").sum())
    n_noi = int((s == "noise").sum())
    n_call = n_ger + n_som
    # changed vs pipeline
    ours_bin = np.where(ours == "noise", "noise", np.where(ours == "unresolved", "unresolved", "called"))
    pred_bin = np.where(pred == "noise", "noise", np.where(pred == "unresolved", "unresolved", "called"))
    changed = int((ours_bin != pred_bin).sum())
    rows.append(dict(
        method=name, total=len(V), called_total=n_call, germline=n_ger, somatic=n_som,
        unresolved=n_unr, noise=n_noi, changed_vs_pipeline=changed,
        pct_changed=changed / len(V) * 100,
    ))
CMP = pd.DataFrame(rows)
CMP.to_csv(OUT / "classification_baselines.tsv", sep="\t", index=False)
print(CMP.to_string(index=False))

# Cross-tab B1 vs Pipeline and B2 vs Pipeline
for bname, bpred in [("B1_naive_vaf", b1), ("B2_vaf_strand", b2), ("B3_vaf_strand_prev", b3), ("B4_vaf_strand_bg", b4)]:
    ct = pd.crosstab(pd.Series(bpred, name=bname), pd.Series(ours, name="pipeline"))
    ct.to_csv(OUT / f"crosstab_{bname}_vs_pipeline.tsv", sep="\t")

# Key numbers
for r in rows:
    key(f"CL_{r['method']}_called", "classification", f"Candidate calls ({r['method']})",
        "germline + somatic calls", r["called_total"], r["total"], r["called_total"], src, rep,
        f"germline={r['germline']}, somatic={r['somatic']}, unresolved={r['unresolved']}")
b1_c = CMP.loc[CMP.method == "B1_naive_vaf", "called_total"].iloc[0]
b2_c = CMP.loc[CMP.method == "B2_vaf_strand", "called_total"].iloc[0]
b3_c = CMP.loc[CMP.method == "B3_vaf_strand_prev", "called_total"].iloc[0]
b4_c = CMP.loc[CMP.method == "B4_vaf_strand_bg", "called_total"].iloc[0]
our_c = CMP.loc[CMP.method == "Pipeline_calibrated_BB", "called_total"].iloc[0]

key("CL_reduction_B1", "classification", "Positive call count reduction: Pipeline vs naive VAF (B1)",
    "1 - pipeline_calls / B1_calls", int(b1_c - our_c), int(b1_c), float(1 - our_c / b1_c), src, rep,
    f"{b1_c:,} -> {our_c} calls ({b1_c/max(our_c,1):.0f}x fewer); not accuracy—no ground truth")
key("CL_reduction_B2", "classification", "Positive call count reduction: Pipeline vs VAF+strand (B2)",
    "1 - pipeline_calls / B2_calls", int(b2_c - our_c), int(b2_c), float(1 - our_c / b2_c), src, rep,
    f"{b2_c:,} -> {our_c} calls ({b2_c/max(our_c,1):.0f}x fewer)")
key("CL_reduction_B3", "classification", "Positive call count reduction: Pipeline vs VAF+strand+prevalence (B3)",
    "1 - pipeline_calls / B3_calls", int(b3_c - our_c), int(b3_c), float(1 - our_c / b3_c), src, rep,
    f"{b3_c:,} -> {our_c} calls ({b3_c/max(our_c,1):.0f}x fewer)")
key("CL_reduction_B4", "classification", "Positive call count reduction: Pipeline vs VAF+strand+bg>=3pp (B4)",
    "1 - pipeline_calls / B4_calls", int(b4_c - our_c), int(b4_c), float(1 - our_c / b4_c), src, rep,
    f"{b4_c:,} -> {our_c} calls ({b4_c/max(our_c,1):.0f}x fewer)")

# Where do B1/B2 calls sit? By homopolymer length and tissue
V_tmp = V.assign(b1=b1, b2=b2)
b1_by_len = V_tmp[V_tmp.b1.isin(["germline_like", "somatic_like"])].groupby("length").size()
b2_by_len = V_tmp[V_tmp.b2.isin(["germline_like", "somatic_like"])].groupby("length").size()
len_cmp = pd.DataFrame({"B1_calls": b1_by_len, "B2_calls": b2_by_len}).fillna(0).astype(int)
len_cmp.to_csv(OUT / "baseline_calls_by_length.tsv", sep="\t")
print("\nBaseline calls by length:\n", len_cmp)

# ---- Calibration & Simulation checks (from existing tables) -----------------------------------
nc = pd.read_table(RES / "main_summary/null_calibration.tsv")
print("\nNull calibration:\n", nc.to_string(index=False))
for _, r in nc.iterrows():
    if "model" in nc.columns and "blocks_with_bh_hit" in nc.columns:
        pass
link_result(RES / "main_summary/null_calibration.tsv", OUT / "null_calibration_copy.tsv")

fn = pd.read_table(RES / "main_summary/fn_metrics.tsv")
print("\nFN metrics:\n", fn.head(12).to_string(index=False))

# ---- Plot --------------------------------------------------------------------------------------
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
names = ["B1: VAF\nonly", "B2: +strand\nbalance", "B3: +cohort\nprev<=20%", "B4: +bg\nexcess>=3pp", "Pipeline\n(cal. BB)"]
vals = [b1_c, b2_c, b3_c, b4_c, our_c]
cols = ["#9a9a9a", "#7a7a7a", "#5a5a5a", "#3a3a3a", "#d92030"]
ax[0].bar(names, vals, color=cols)
ax[0].tick_params(axis="x", labelsize=9)
ax[0].set_yscale("log")
ax[0].set_ylabel("non-noise calls (log scale)")
ax[0].set_title("Candidate call volume across classification rules")
for i, v in enumerate(vals):
    ax[0].text(i, v * 1.15, f"{v:,}", ha="center", va="bottom", fontsize=8)

# Right panel: null calibration (false BH blocks) if columns match
if "blocks_with_bh_hit" in nc.columns:
    g = nc.groupby("model")[["blocks_with_bh_hit", "blocks"]].sum()
    ax[1].bar(g.index, g.blocks_with_bh_hit / g.blocks * 100, color=["#d92030", "#2b2b2b", "#9a9a9a"][:len(g)])
    ax[1].set_ylabel("null blocks with false BH hit, %")
    ax[1].set_title("Null simulation calibration")
else:
    ax[1].bar(len_cmp.index.astype(str), len_cmp.B1_calls, color="#9a9a9a", label="B1 naive")
    ax[1].bar(len_cmp.index.astype(str), len_cmp.B2_calls, color="#2b2b2b", label="B2 +strand")
    ax[1].set_yscale("log")
    ax[1].set_xlabel("homopolymer length, bp")
    ax[1].set_ylabel("calls")
    ax[1].legend(frameon=False)
    ax[1].set_title("Where naive calls accumulate")
for a_ in ax:
    a_.spines[["top", "right"]].set_visible(False)
savefig(fig, "F04_classification_baselines.png")
