"""S7. Additional discoveries (blood vs tumor batch effect, Pool=1 vs Pool=2), contradictions audit, and KEY_NUMBERS.tsv export."""

import json
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, wilcoxon

from src.final import mats as M
from src.shared.common import link_result
from src.final.common import KEYFILE, OUT, RES, ROOT, key, regions, savefig

src = "results/main/samples.tsv; data/OncoPanel_Hotspot_210_Designed.bed; results/main/regions.tsv"
rep = "python -m src.final.s7_discoveries_and_audit"

# ---- 1. Blood vs Tumor systematic noise difference --------------------------------------------
t_med = M.med(M.nonref, M.ok30 & M.tumor_cols[None, :])
b_med = M.med(M.nonref, M.ok30 & M.blood_cols[None, :])
both = ~np.isnan(t_med) & ~np.isnan(b_med)
diff_bt = b_med[both] - t_med[both]
ratio_bt = np.median(b_med[both][t_med[both] > 0.005] / t_med[both][t_med[both] > 0.005])
p_bt = wilcoxon(b_med[both], t_med[both]).pvalue
frac_b_gt_t = float((diff_bt > 0).mean())

key("D_bt_frac", "discovery", "Loci where blood median noise > tumor median noise",
    "loci with blood_median > tumor_median / loci measurable in both", int((diff_bt > 0).sum()), int(both.sum()),
    frac_b_gt_t, src, rep, f"Wilcoxon paired p={p_bt:.2e}; median blood/tumor ratio {ratio_bt:.2f}x (on loci with tumor>0.5%)")
key("D_bt_diff", "discovery", "Median blood minus tumor non-ref fraction (pp)",
    "median over loci of (blood_median - tumor_median) * 100", "", int(both.sum()), float(np.median(diff_bt) * 100),
    src, rep, f"IQR {np.percentile(diff_bt,25)*100:.2f} to {np.percentile(diff_bt,75)*100:.2f} pp")

# By length
bt_rows = []
for ln in sorted(M.loci.length.unique()):
    idx = (M.loci.length.values == ln) & both
    if idx.sum() == 0:
        continue
    bt_rows.append(dict(
        length=int(ln), loci=int(idx.sum()),
        tumor_med_pct=float(np.median(t_med[idx]) * 100),
        blood_med_pct=float(np.median(b_med[idx]) * 100),
        ratio_blood_to_tumor=float(np.median(b_med[idx]) / max(np.median(t_med[idx]), 1e-9)),
        share_blood_gt_tumor=float((b_med[idx] > t_med[idx]).mean()),
    ))
BT = pd.DataFrame(bt_rows)
BT.to_csv(OUT / "blood_vs_tumor_by_length.tsv", sep="\t", index=False)
print("Blood vs Tumor by length:\n", BT.round(3).to_string(index=False))

# ---- 2. Pool=1 vs Pool=2 from BED -------------------------------------------------------------
bed = pd.read_table(ROOT / "data/OncoPanel_Hotspot_210_Designed.bed", skiprows=1, header=None,
                    names=["chrom", "start", "end", "amplicon_id", "score", "info"])
bed["pool"] = bed["info"].str.extract(r"Pool=(\d+)")[0]
R = regions().merge(bed[["amplicon_id", "pool"]], on="amplicon_id", how="left")
rk = R[R.callable_samples >= 10].copy()
p1 = rk[rk.pool == "1"].median_nonref.dropna()
p2 = rk[rk.pool == "2"].median_nonref.dropna()
p_pool = mannwhitneyu(p1, p2).pvalue if len(p1) and len(p2) else np.nan
key("D_pool", "discovery", "Pool 1 vs Pool 2 median non-ref fraction",
    "Mann-Whitney U test across ranked loci", len(p1), len(p2), float(p1.median() - p2.median()),
    src, rep, f"Pool 1 median={p1.median()*100:.3f}% (n={len(p1)}), Pool 2 median={p2.median()*100:.3f}% (n={len(p2)}), p={p_pool:.3g}")
print(f"\nPool 1 (n={len(p1)}): median={p1.median()*100:.3f}% | Pool 2 (n={len(p2)}): median={p2.median()*100:.3f}% | p={p_pool:.3g}")

# ---- 3. Assemble KEY_NUMBERS.tsv --------------------------------------------------------------
for r in pd.read_table(OUT / "oof_check.tsv").itertuples():
    tag = r.exp_id.split("_")[0]
    if tag not in {"E02", "E61", "E82"}:
        continue
    for metric in ("all_ap", "short_ap", "short_hits20"):
        value = getattr(r, metric)
        hits = metric.endswith("hits20")
        key(f"{tag}_{metric}", "ML v2", f"{tag} {metric}",
            "Expected positives among 20 short loci" if hits else "Average precision for tumor median >=5%, short means 3-5 bp",
            value if hits else "", 20 if hits else "", value,
            "results/final/oof_check.tsv", "make jury-report PY=python", "Fixed OOF predictions after model search")
for r in pd.read_table(OUT / "paired_ap.tsv").itertuples():
    key("delta_AP_" + r.subset, "ML v2", "E61 minus E82, " + r.subset,
        "Paired difference in average precision", "", "", r.E61_minus_E82,
        "results/final/paired_ap.tsv", "make jury-report PY=python",
        f"Conditional cluster bootstrap 95% CI [{r.lower:.5f}, {r.upper:.5f}], selection excluded")

rows = [json.loads(line) for line in KEYFILE.read_text().splitlines() if line.strip()]
KN = pd.DataFrame(rows).drop_duplicates("id", keep="last")
KN.to_csv(OUT / "KEY_NUMBERS.tsv", sep="\t", index=False)
link_result(OUT / "KEY_NUMBERS.tsv", ROOT / "KEY_NUMBERS.tsv")
print(f"\nWrote KEY_NUMBERS.tsv with {len(KN)} metrics.")

# ---- 4. Plot Blood vs Tumor -------------------------------------------------------------------
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].scatter(t_med[both] * 100, b_med[both] * 100, s=7, alpha=0.6, color="#2b2b2b")
ax[0].plot([0, 100], [0, 100], "r--", lw=1)
ax[0].set_xscale("symlog", linthresh=1); ax[0].set_yscale("symlog", linthresh=1)
ax[0].set_xlabel("tumor median non-ref, %"); ax[0].set_ylabel("blood median non-ref, %")
ax[0].set_title(f"Blood > tumor at {int((diff_bt>0).sum())}/{int(both.sum())} loci ({frac_b_gt_t*100:.1f}%)")

x = np.arange(len(BT))
w = 0.38
ax[1].bar(x - w / 2, BT.tumor_med_pct, w, label="tumor (38)", color="#d92030")
ax[1].bar(x + w / 2, BT.blood_med_pct, w, label="blood (29)", color="#2b2b2b")
ax[1].set_xticks(x); ax[1].set_xticklabels(BT.length)
ax[1].set_yscale("symlog", linthresh=0.5)
ax[1].set_xlabel("homopolymer length, bp"); ax[1].set_ylabel("median non-ref, %")
ax[1].legend(frameon=False); ax[1].set_title("Tissue/run batch effect across lengths")
for a_ in ax:
    a_.spines[["top", "right"]].set_visible(False)
savefig(fig, "F06_blood_vs_tumor.png")
