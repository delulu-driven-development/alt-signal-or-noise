"""Summarize sample QC, allele classes, region ranks and amplicons."""

import numpy as np
import pandas as pd

from src.main.observations import keys
from src.shared.inputs import root


def tissue_summary(df, keys):
    groups = df.groupby(keys).nonref_fraction
    return groups.count(), groups.median().where(groups.count() >= 10)


def sample_qc(var, df):
    qc = (
        var.assign(
            outlier=(var.q_value < 0.01) & (var.vaf >= 0.03),
            candidate=var.classification.eq("somatic_candidate"),
            biased=var.direction_qc.eq("direction imbalance")
            & (var.q_value < 0.01)
            & (var.vaf >= 0.03),
        )
        .groupby(["sample", "tissue"])[["outlier", "candidate", "biased"]]
        .sum()
        .reset_index()
    )
    qc["eligible_sites"] = qc["sample"].map(
        df[df.depth >= 100].groupby("sample").size()
    )
    hits = var[(var.q_value < 0.01) & (var.vaf >= 0.03)].drop_duplicates(
        ["sample", "chrom", "start"]
    )
    qc["outlier_loci"] = (
        qc["sample"].map(hits.groupby("sample").size()).fillna(0).astype(int)
    )
    qc["outlier_rate"] = qc.outlier_loci / qc.eligible_sites.replace(0, np.nan)
    grouped = qc.groupby("tissue").outlier_rate
    qc["qc_flag"] = qc.outlier_rate > grouped.transform(
        lambda x: x.quantile(0.75) + 3 * (x.quantile(0.75) - x.quantile(0.25))
    )
    qc = qc.sort_values("outlier_rate", ascending=False)
    return qc


def link_alleles(alleles, var, by_locus):
    """Assign IDs to both frames and return class totals by allele."""
    for frame in [alleles, var]:
        frame["allele_id"] = [
            f"HP{by_locus.at[(c, a), 'rank']}_{length + delta}"
            for c, a, length, delta in zip(
                frame.chrom, frame.start, frame.length, frame.delta
            )
        ]
    if not (alleles.allele_id.is_unique):
        raise ValueError("Invariant failed: alleles.allele_id.is_unique")
    counts = var.groupby(["allele_id", "classification"]).size().unstack(fill_value=0)
    alleles = alleles.join(counts, on="allele_id", validate="1:1")
    alleles["observations"] = counts.sum(axis=1).reindex(alleles.allele_id).values
    if not (alleles.observations.sum() == len(var)):
        raise ValueError("Invariant failed: alleles.observations.sum() == len(var)")
    alleles = alleles.join(
        by_locus[["amplicon_id", "anchor", "panel_set"]], on=["chrom", "start"]
    )
    return alleles


def rank_regions(df, original, qc, by_locus, meta):
    df.loc[df.depth < 30, "nonref_fraction"] = np.nan
    cohort = df.groupby(keys).agg(
        callable_samples=("nonref_fraction", "count"),
        median_depth=("depth", "median"),
        median_nonref=("nonref_fraction", "median"),
        p90_nonref=("nonref_fraction", lambda x: x.quantile(0.9)),
        mean_nonref=("nonref_fraction", "mean"),
        sd_nonref=("nonref_fraction", "std"),
        mad_nonref=("nonref_fraction", lambda x: (x - x.median()).abs().median()),
        iqr_nonref=("nonref_fraction", lambda x: x.quantile(0.75) - x.quantile(0.25)),
    )
    # CV is undefined at a zero mean and inflated by tiny means: flag it below 1%.
    cohort["cv_nonref"] = cohort.sd_nonref / cohort.mean_nonref.where(cohort.mean_nonref > 0)
    cohort["cv_unstable"] = (cohort.mean_nonref < 0.01) | (cohort.callable_samples < 10)
    spread = ["mean_nonref", "sd_nonref", "cv_nonref", "mad_nonref", "iqr_nonref"]
    cohort.loc[cohort.callable_samples < 10, spread] = np.nan
    for t in ["blood", "tumor"]:
        n, med = tissue_summary(df[df.tissue == t], keys)
        cohort[t + "_n"] = n
        cohort[t] = med
    cohort["primary_rank"] = cohort.median_nonref.where(
        (cohort.callable_samples >= 10)
        & cohort.index.isin(
            original[original.panel_set == "primary"].set_index(keys).index
        )
    ).rank(ascending=False, method="min")
    cohort["rank"] = cohort.median_nonref.where(cohort.callable_samples >= 10).rank(
        ascending=False, method="min"
    )
    for event in ["insertion", "deletion"]:
        cohort["median_" + event] = (
            df[df.depth >= 30].groupby(keys)[event + "_fraction"].median()
        )
    for name in ["flank7", "q20"]:
        valid = df[df[name + "_depth"] >= 30].groupby(keys)[name + "_nonref"]
        cohort[name + "_n"] = valid.count().reindex(cohort.index, fill_value=0)
        cohort[name + "_median"] = valid.median().where(valid.count() >= 10)
    # Robustness of ranking under depth changes and exclusion of flagged samples.
    for name, keep in [
        ("depth50", df.depth >= 50),
        ("without_flags", ~df["sample"].isin(qc.loc[qc.qc_flag, "sample"])),
    ]:
        subset = df[keep].groupby(keys).nonref_fraction
        cohort[name + "_n"] = subset.count().reindex(cohort.index, fill_value=0)
        cohort[name + "_median"] = subset.median().where(subset.count() >= 10)
    cohort["amplicon_id"] = (
        cohort.reset_index()[["chrom", "start"]]
        .join(by_locus.amplicon_id, on=["chrom", "start"])
        .amplicon_id.values
    )
    regions = cohort.sort_values("rank").reset_index().join(meta, on=["chrom", "start"])
    for direction in ("forward", "reverse"):
        depth_col = direction + "_depth"
        original[direction + "_fraction"] = 1 - original[direction + "_ref"] / original[
            depth_col
        ].replace(0, np.nan)
        agg = original.groupby(keys).agg(
            **{
                depth_col: (depth_col, "sum"),
                direction + "_median": (direction + "_fraction", "median"),
            }
        )
        regions = regions.join(agg, on=keys)
    regions["forward_share"] = regions.forward_depth / (
        regions.forward_depth + regions.reverse_depth
    )
    regions["strand_gap"] = (regions.forward_median - regions.reverse_median).abs()
    regions["direction_warning"] = (
        (regions.strand_gap > 0.20)
        | (regions.forward_share < 0.10)
        | (regions.forward_share > 0.90)
    )
    return regions


def amplicons(regions):
    panel = pd.read_table(
        root / "data/OncoPanel_Hotspot_210_Designed.bed",
        skiprows=1,
        header=None,
        usecols=[0, 1, 2, 3],
        names=["chrom", "start", "end", "amplicon_id"],
    )
    rows = []
    for a in panel.itertuples():
        selected = regions[
            (regions.chrom == a.chrom)
            & (regions.start < a.end)
            & (regions.end > a.start)
        ]
        scores = selected.loc[selected["rank"].notna(), "median_nonref"]
        rows.append(
            (
                a.amplicon_id,
                a.chrom,
                a.start,
                a.end,
                len(selected),
                len(scores),
                scores.median(),
                scores.max(),
            )
        )
    amps = pd.DataFrame(
        rows,
        columns=[
            "amplicon_id",
            "chrom",
            "start",
            "end",
            "overlaps",
            "ranked",
            "median_instability",
            "worst_locus",
        ],
    ).sort_values("worst_locus", ascending=False)
    return amps


UNSTABLE = 0.05  # same threshold as the ML risk classes and the panel-design summary


def categorize_regions(regions, threshold=UNSTABLE):
    """Reliability of each locus' instability call from the bootstrap and the Q20 check.

    insufficient_coverage  fewer than ten samples with ≥ 30 usable reads (not ranked)
    quality_sensitive      unstable overall, but below the threshold when only Q20 bases count
    consistently_unstable  the bootstrap 95% interval of the median lies above the threshold
    potentially_unstable   the interval reaches the threshold, the lower bound does not
    stable                 the whole interval lies below the threshold
    """
    r = regions
    unstable = r.median_nonref >= threshold
    quality = (
        unstable
        & r.q20_median.notna()
        & (r.q20_median < threshold)
        & (r.median_nonref - r.q20_median >= 0.5 * r.median_nonref)
    )
    category = np.select(
        [r["rank"].isna(), quality, r.median_lo >= threshold, r.median_hi >= threshold],
        ["insufficient_coverage", "quality_sensitive", "consistently_unstable", "potentially_unstable"],
        default="stable",
    )
    note = np.where(
        unstable & r.q20_median.isna() & r["rank"].notna(), "Q20 check not possible (fewer than ten Q20 samples)", ""
    )
    return r.assign(region_category=category, category_note=note)
