"""Build aggregate tables from a completed private report."""

import hashlib

import numpy as np
import pandas as pd


def refresh(local, data):
    for line in (local / "COMPLETE.sha256").read_text().splitlines():
        digest, name = line.split()
        if hashlib.sha256((local / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Report checksum mismatch for {name}")

    def save(frame, name):
        if "sample" in frame.columns:
            raise ValueError("Sample identifiers in aggregate export")
        frame.to_csv(data / f"{name}.tsv", sep="\t", index=False, na_rep="NA")

    from src.shared.common import link_result

    for name in ["amplicons.tsv", "alleles.tsv", "hotspots.bed"]:
        link_result(local / name, data / name)
    regions = pd.read_table(local / "regions.tsv")
    save(regions, "regions")
    qc = pd.read_table(local / "qc.tsv")
    save(qc.groupby(["tissue", "outlier"]).size().reset_index(name="count"), "burden")
    variants = pd.read_table(local / "variants.tsv", low_memory=False)
    save(
        variants.groupby("review_tier").size().reset_index(name="count"),
        "review_counts",
    )
    save(variants.groupby("classification").size().reset_index(name="count"), "classes")
    tested = variants.dropna(subset=["q_value"]).copy()
    for col in ["bg_rate", "vaf"]:
        tested[col] = (100 * tested[col]).round().astype(int)
    save(tested.groupby(["bg_rate", "vaf"]).size().reset_index(name="count"), "density")
    samples = pd.read_table(local / "samples.tsv")
    assert len(samples) == len(qc) * len(regions)
    assert (
        samples.reference_count + samples.insertion + samples.deletion == samples.depth
    ).all()
    keys = ["chrom", "start", "gene", "length"]
    totals = samples.groupby(keys).depth.sum()
    profile = (
        variants.assign(bin=variants.delta.clip(-3, 3))
        .groupby(keys + ["bin"])
        .alt_count.sum()
        .unstack(fill_value=0)
    )
    profile = profile.reindex(totals.index, fill_value=0)
    profile[0] = totals - profile.sum(axis=1)
    save(
        profile.div(totals.replace(0, np.nan), axis=0).sort_index(axis=1).reset_index(),
        "profiles",
    )
    heat = samples[samples.depth >= 30].pivot_table(
        index=["chrom", "start"],
        columns="tissue",
        values="nonref_fraction",
        aggfunc=["median", lambda x: x.quantile(0.9)],
    )
    heat.columns = ["blood50", "tumor50", "blood90", "tumor90"]
    for tissue in ["blood", "tumor"]:
        enough = (
            regions.set_index(["chrom", "start"])[tissue + "_n"].reindex(heat.index)
            >= 10
        )
        heat.loc[~enough, [tissue + "50", tissue + "90"]] = np.nan
    save(heat.reset_index(), "heat")
