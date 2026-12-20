"""Post-hoc sensitivity checks. No changes to primary ranks or origin calls."""
import re
from src.shared.common import min_hp_length
from itertools import product

import numpy as np
import pandas as pd
from pyfaidx import Fasta
from sklearn.metrics import average_precision_score, precision_recall_curve

from src.shared.inputs import out, reference_path, root

SUMMARY = root / "results/main_summary"
KEY = ["chrom", "start"]


def save(frame, name):
    frame.to_csv(SUMMARY / (name + ".tsv"), sep="\t", index=False, na_rep="NA")


def context(r):
    r = r.copy()
    valid = r.median_nonref.where(r.primary_rank.notna())
    groups = valid.groupby(r.length)
    r["peers_including_self"] = groups.transform("count")
    r["length_baseline"] = groups.transform("median").where(r.peers_including_self >= 5)
    r["excess"] = valid - r.length_baseline
    r["excess_rank"] = r.excess.rank(method="min", ascending=False)
    r["pattern"] = np.select(
        [valid.isna(), r.strand_gap.gt(.20), r.direction_warning.fillna(False),
         r.strand_gap.isna(), r.length.ge(7)],
        ["unranked", "strand gap", "skewed depth", "direction unknown", "long run"],
        default="other")
    return r


def vaf_review(v):
    f = v.forward / v.forward_depth.replace(0, np.nan)
    r = v.reverse / v.reverse_depth.replace(0, np.nan)
    balanced = (v.forward_depth.ge(10) & v.reverse_depth.ge(10) &
                f.gt(0) & r.gt(0) & (f / r).between(1/3, 3))
    v = v.copy()
    v["band"] = np.select(
        [v.depth.lt(30), v.vaf.ge(.85), v.vaf.between(.30, .70), v.vaf.lt(.05)],
        ["low_depth", "near_fixed", "het_like", "low_vaf"], default="intermediate")
    v["balanced"] = balanced
    save(v.groupby(["tissue", "band", "balanced", "final_class"]).size()
         .reset_index(name="observations"), "vaf_comparison")
    cols = "gene chrom start length delta tissue depth forward forward_depth reverse reverse_depth vaf bg_rate q_value q20_depth q20_vaf detection_status final_class confidence".split()
    save(v.loc[balanced & v.band.eq("het_like"), cols].sort_values("q_value"), "balanced_het")


def sensitivity(samples, regions, v):
    s = samples[samples.depth >= 30].copy()
    reference = regions.set_index(KEY).primary_rank.dropna()
    rows = []
    for a, b in product(["B351_26", "B351_27"], ["B355", "B355_2"]):
        excluded = s["sample"].str.endswith(("-"+a, "-"+b))
        if s.loc[excluded, "sample"].nunique() != 2:
            raise ValueError("Missing replicate sensitivity inputs")
        g = s[~excluded].groupby(KEY).nonref_fraction
        m = g.median().where(g.count() >= 10).dropna()
        ranks = m.rank(ascending=False)
        overlap = reference.nsmallest(10).index.intersection(ranks.nsmallest(10).index)
        rows.append([a, b, len(m), reference.corr(ranks, method="spearman"), len(overlap)])
    save(pd.DataFrame(rows, columns="omit_a omit_b ranked spearman top10_overlap".split()), "repeat_check")
    keys = KEY + ["sample"]
    long = s[s.length >= 7].set_index(keys).copy()
    alt = v[v.length >= 7].groupby(keys).alt_count
    if not (long.reference_count + alt.sum().reindex(long.index, fill_value=0)).eq(long.depth).all():
        raise ValueError("Incomplete length distribution")
    peak = alt.max().reindex(long.index, fill_value=0)
    long["nonmodal"] = 1 - np.maximum(peak, long.reference_count) / long.depth
    save(long.reset_index().groupby(KEY + ["gene", "length"]).agg(
        n=("depth", "size"), median_nonref=("nonref_fraction", "median"),
        median_nonmodal=("nonmodal", "median")).reset_index(), "long_runs")


def ml_review(d):
    d = d.dropna(subset=["noise_tumor", "pred_hp_level", "pred_compact", "length"])
    y = d.noise_tumor >= .05
    rows, curves = [], []
    for model, score, threshold in [("length", d.length, 6), ("hp_level", d.pred_hp_level, .05),
                                    ("compact", d.pred_compact, .05)]:
        p, r, t = precision_recall_curve(y, score)
        curves.append(pd.DataFrame(dict(model=model, threshold=t, precision=p[:-1], recall=r[:-1])))
        flag = score >= threshold
        rows.append([model, threshold, len(d), y.sum(), flag.sum(), (flag & y).sum(),
                     y[flag].mean(), flag[y].mean(), average_precision_score(y, score)])
    save(pd.concat(curves), "ml_pr")
    save(pd.DataFrame(rows, columns="model threshold n positives flagged tp precision recall average_precision".split()), "ml_review")


def clipped():
    minimum = min_hp_length()
    rows = []
    path = reference_path()
    with Fasta(str(path), as_raw=True, sequence_always_upper=True) as ref:
        for line in (path.parent / "OncoPanel_Hotspot_210_Designed.bed").read_text().splitlines():
            if not line or line.startswith(("track", "#", "browser")):
                continue
            chrom, start, end, amp = line.split()[:4]
            start, end = int(start), int(end)
            seq = ref[chrom]
            for hit in re.finditer(rf"([ACGT])\1{{{minimum - 1},}}", seq[start:end]):
                a, b = start + hit.start(), start + hit.end()
                if a != start and b != end:
                    continue
                i, j = a, b
                while i and seq[i-1:i] == hit[1]:
                    i -= 1
                while j < len(seq) and seq[j:j+1] == hit[1]:
                    j += 1
                if (a, b) != (i, j):
                    rows.append([chrom, a, b, amp, hit[1], b-a, i, j, j-i])
    save(pd.DataFrame(rows, columns="chrom start end amplicon base clipped_length full_start full_end full_length".split()), "clipped_runs")


def main():
    r = context(pd.read_table(SUMMARY / "regions.tsv"))
    save(r[KEY + " gene base length primary_rank median_nonref forward_median reverse_median strand_gap pattern peers_including_self length_baseline excess excess_rank".split()].sort_values("excess_rank"), "rank_context")
    v = pd.read_table(out / "classification.tsv", low_memory=False)
    vaf_review(v)
    sensitivity(pd.read_table(out / "samples.tsv"), r, v)
    ml_review(pd.read_table(root / "results/ml/cv_predictions.tsv"))
    clipped()


if __name__ == "__main__":
    main()
