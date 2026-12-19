"""Match exact population alleles and aggregate their cohort frequencies."""

from collections import defaultdict

import numpy as np
import pandas as pd

from src.main.observations import keys
from src.shared.inputs import load_sites, out, root


def normalize_alt(value):
    return "" if value == "-" else value


def load_annotations():
    tables = []
    for name, columns in [
        ("ucsc_panel", {"chrom", "start", "delta", "rsid", "population_af"}),
        (
            "population_snapshot",
            {"hp_id", "rsid", "ref_allele", "alt_allele", "delta", "gnomad_af"},
        ),
        ("gnomad_counts", {"hp_id", "change", "variant_id", "ac", "an"}),
    ]:
        table = pd.read_table(root / "results/main_summary" / f"{name}.tsv")
        if table.empty or not columns.issubset(table.columns):
            raise ValueError(f"Empty or invalid annotation table: {name}.tsv")
        tables.append(table)
    return tables


def annotate(var, df, sites, tables):
    panel, snapshot, counts = tables
    pop = counts.copy()
    matches = {
        (r.chrom, r.start, r.delta): (r.rsid, r.population_af)
        for r in panel.itertuples()
    }
    var["rsid"], var["population_af"] = zip(
        *(matches.get(k, ("", np.nan)) for k in zip(var.chrom, var.start, var.delta))
    )
    # Exact allele match only. Never transfer clinical labels across a multiallelic rsID.
    parsed = snapshot.hp_id.str.extract(r"_(chr[^_]+)_(\d+)_")
    catalog = {(r.chromosome, r.start): r for r in sites.itertuples()}
    annotations = {}
    for i, row in snapshot.iterrows():
        chrom, start = parsed.iloc[i]
        locus = catalog.get((chrom, int(start)))
        if (
            locus is None
            or row.ref_allele != locus.sequence
            or normalize_alt(row.alt_allele)
            != locus.nucleotide * (locus.length + row.delta)
        ):
            continue
        annotations[chrom, int(start), row.delta] = (row.rsid, row.gnomad_af)
    var["snapshot_rsid"], var["gnomad_af"] = zip(
        *(
            annotations.get(k, ("", np.nan))
            for k in zip(var.chrom, var.start, var.delta)
        )
    )
    parts = pop.hp_id.str.split("_", expand=True)
    pop["chrom"] = parts[1]
    pop["start"] = parts[2].astype(int)
    pop["delta"] = pop.change.str[3:].astype(int) * np.where(
        pop.change.str.startswith("del"), -1, 1
    )
    pop["combined_af"] = pop.ac / pop.an
    cols = ["ac", "an", "combined_af", "variant_id"]
    extra = var[["chrom", "start", "delta"]].join(
        pop.set_index(["chrom", "start", "delta"])[cols],
        on=["chrom", "start", "delta"],
        validate="m:1",
    )
    var[cols] = extra[cols]
    var["af_conflict"] = (var.population_af - var.combined_af).abs() > 0.10
    # Include zero-support samples in per-allele cohort denominators.
    callable_df = df[df.depth >= 30]
    denominators = callable_df.groupby(keys).agg(
        eligible=("sample", "size"), total_depth=("depth", "sum")
    )
    summary = (
        var[var.depth >= 30]
        .groupby(keys + ["delta"])
        .agg(
            positive=("sample", "size"),
            alt_reads=("alt_count", "sum"),
            max_vaf=("vaf", "max"),
        )
    )
    frame = (
        var[keys + ["delta", "rsid", "population_af", "snapshot_rsid", "gnomad_af"]]
        .drop_duplicates()
        .join(denominators, on=keys)
        .join(summary, on=keys + ["delta"])
    )
    for col in ["eligible", "total_depth", "positive", "alt_reads"]:
        frame[col] = frame[col].fillna(0).astype(int)
    frame["prevalence"] = frame.positive / frame.eligible.replace(0, np.nan)
    frame["pooled_vaf"] = frame.alt_reads / frame.total_depth.replace(0, np.nan)
    frame = frame.merge(
        var[keys + ["delta", *cols, "af_conflict"]].drop_duplicates(),
        on=keys + ["delta"],
        validate="1:1",
    )
    return frame.sort_values(["chrom", "start", "delta"])


def reference_table():
    """Cache only public rows near the designed panel. Never upload sample data."""
    import gzip
    import urllib.request

    sites = load_sites()
    out.mkdir(parents=True, exist_ok=True)
    table = out / "common.tsv"
    if not table.exists():
        bins = set()
        for line in (
            (root / "data/OncoPanel_Hotspot_210_Designed.bed").read_text().splitlines()
        ):
            if line.startswith("chr"):
                chrom, a, b, *_ = line.split()
                bins.update((chrom, k) for k in range(int(a) // 100, int(b) // 100 + 1))
        url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/snp151Common.txt.gz"
        with (
            urllib.request.urlopen(url, timeout=120) as src,
            gzip.GzipFile(fileobj=src) as records,
            table.with_suffix(".tmp").open("wb") as dest,
        ):
            for line in records:
                _, chrom, pos, _ = line.split(b"\t", 3)
                if (chrom.decode(), int(pos) // 100) in bins:
                    dest.write(line)
        table.with_suffix(".tmp").replace(table)
    if not table.stat().st_size:
        raise ValueError("Empty UCSC cache")
    lookup = defaultdict(list)
    for line in table.read_text().splitlines():
        x = line.split("\t")
        if x[11] not in ("insertion", "deletion", "in-del") or x[17] != "1":
            continue
        for allele, freq in zip(
            x[22].strip(",").split(","), x[24].strip(",").split(",")
        ):
            if not freq:
                continue
            alt = allele.replace("-", "")
            if x[6] == "-":
                alt = alt.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            lookup[x[1]].append(
                (int(x[2]), int(x[3]), x[4], x[8].replace("-", ""), alt, float(freq))
            )
    matches = {}
    for r in sites.itertuples():
        for a, b, rs, ref, alt, af in lookup[r.chromosome]:
            if (
                r.start <= a <= b <= r.end
                and ref == r.nucleotide * (b - a)
                and alt == r.nucleotide * len(alt)
                and len(alt) != len(ref)
            ):
                matches[r.chromosome, r.start, len(alt) - len(ref)] = (rs, af)
    return matches
