"""Optional confirmed pairs and reconciliation of the two measurement methods."""

import os

import numpy as np
import pandas as pd


def attach_normal(var, samples, path=None):
    """Require explicit FASTQ stems. A missing observation is zero only at positive depth."""
    path = path or os.getenv("ALT_PAIRS")
    var["normal_depth"] = np.nan
    var["normal_alt"] = np.nan
    if not path:
        return
    pairs = pd.read_table(path, dtype=str)
    for tissue in ("blood", "tumor"):
        known = set(samples.loc[samples.tissue == tissue, "sample"])
        if pairs[tissue].duplicated().any() or not set(pairs[tissue]) <= known:
            raise ValueError(f"Unknown or duplicate {tissue} in confirmed pair file")
    ids = var["sample"].map(pairs.set_index("tumor").blood)
    keys = ["sample", "chrom", "start"]
    normal = var[keys + ["delta"]].assign(sample=ids)
    dp = normal.join(samples.set_index(keys).depth, on=keys, validate="m:1").depth
    alt = normal.join(
        var.set_index(keys + ["delta"]).alt_count, on=keys + ["delta"], validate="m:1"
    ).alt_count
    var["normal_depth"] = dp.fillna(0).where(ids.notna())
    var["normal_alt"] = alt.fillna(0).where(dp > 0)


def reconcile(var, alignment):
    """Only exact one-base alleles are comparable with the pooled BAM length bins."""
    from pathlib import Path

    from src.shared.common import parse_fastq_name

    x = var.loc[var.review_tier.ne("none") | var.delta.abs().eq(1)].copy()
    x["id"] = x["sample"].map(
        {n: parse_fastq_name(Path(n + ".fastq"))[1] for n in x["sample"].unique()}
    )
    cols = ["id", "chrom", "start", "delta"]
    a = alignment[alignment.change.isin(["ins1", "del1"])].copy()
    a["delta"] = a.change.map({"ins1": 1, "del1": -1})
    a = a.rename(
        columns={
            "sample": "id",
            "pos": "start",
            "class": "alignment_class",
            "vaf": "alignment_vaf",
            "depth": "alignment_depth",
        }
    )
    a = a[cols + ["alignment_class", "alignment_depth", "alignment_vaf"]]
    x = x.merge(a, on=cols, how="outer", validate="1:1")
    primary = x.review_tier.fillna("none").ne("none")
    other = x.alignment_class.isin(["somatic", "germline_het", "germline_hom"])
    x["agreement"] = np.select(
        [primary & other, other],
        ["both flagged", "alignment only"],
        default="exact-flank only",
    )
    return x.loc[primary | other].copy()
