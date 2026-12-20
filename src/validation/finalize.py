"""Verify main exports, reconcile alignment calls, and build the jury handoff."""

import argparse

import numpy as np
import pandas as pd

from src.main.evidence import reconcile
from src.shared.inputs import out, root
from src.validation.summary import refresh

summary = root / "results/main_summary"


def validate_bed(path, alleles):
    example = root / "data/Homopolymer_Hotspots_Example.bed"
    expected = example.read_text().splitlines()[1].split("\t")
    lines = path.read_text().splitlines()
    if not lines[0].startswith("track ") or "type=bedDetail" not in lines[0]:
        raise ValueError("Expected bedDetail track")
    fields = [v.split("=")[0] for v in expected[4].split(";")]
    seen = set()
    table = alleles.set_index("allele_id")
    if not table.index.is_unique:
        raise ValueError("Duplicate allele identifiers")
    for line in lines[1:]:
        items = line.split("\t")
        if len(items) != len(expected):
            raise ValueError("Unexpected BED fields")
        chrom, start, end, key, desc, amp = items
        record = table.loc[key]
        ref = record.base * int(record.length)
        obs = record.base * int(record.length + record.delta)
        if (
            key in seen
            or [v.split("=")[0] for v in desc.split(";")] != fields
            or (chrom, int(start), int(end), amp)
            != (record.chrom, record.start, record.end, record.amplicon_id)
            or desc != f"REF={ref};OBS={obs};ANCHOR={record.anchor}"
        ):
            raise ValueError(f"BED mismatch: {key}")
        seen.add(key)
    if seen != set(table.index):
        raise ValueError("Missing BED records")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bam",
        action="store_true",
        help="Check all retained observations against indexed primary alignments",
    )
    args = parser.parse_args()
    alleles = pd.read_table(out / "alleles.tsv")
    validate_bed(out / "hotspots.bed", alleles)
    summary.mkdir(exist_ok=True)
    refresh(out, summary)
    regions = pd.read_table(out / "regions.tsv")
    keys = ["chrom", "start", "end"]
    cols = [
        "rank",
        "primary_rank",
        "callable_samples",
        "median_nonref",
        "p90_nonref",
        "technical_noise_proxy",
        "biological_signal_rate",
        "top20_probability",
        "rank_lo",
        "rank_hi",
    ]
    joined = alleles.merge(regions[keys + cols], on=keys, validate="m:1", how="left")
    if joined.callable_samples.isna().any():
        raise ValueError("Missing region")
    joined.to_csv(summary / "submission.tsv", sep="\t", index=False, na_rep="NA")
    variants = pd.read_table(out / "variants.tsv", low_memory=False)
    alignment = pd.read_table(root / "results/alignment/variants_classified.tsv", low_memory=False)
    ev = reconcile(variants, alignment)
    ev.loc[ev.agreement == "alignment only", "review_tier"] = "discordant"
    ev["population_status"] = np.select(
        [
            ev.af_conflict.eq(True),
            ev[["gnomad_af", "combined_af", "population_af"]].isna().all(axis=1),
        ],
        ["conflict", "unknown"],
        default="annotated",
    )
    ev["quality_status"] = np.select(
        [ev.q20_depth.fillna(0) < 30, ev.q20_vaf.eq(0)],
        ["insufficient depth", "no Q20 support"],
        default="Q20 support",
    )
    ev["normal_status"] = np.select(
        [ev.normal_depth.isna(), ev.normal_depth.lt(100), ev.normal_alt.gt(0)],
        ["unpaired", "insufficient depth", "shared support"],
        default="zero ALT in normal",
    )
    ev["priority"] = ev.review_tier.map(
        {"primary": 1, "discordant": 2, "secondary": 3, "technical": 4}
    )
    ev = ev.sort_values(["priority", "q_value"])
    if args.bam:
        from src.validation.bam_review import verify

        matches = verify(ev[ev["sample"].notna()])
        matches.to_csv(out / "bam_evidence.tsv", sep="\t", index=False)
        ev = ev.merge(
            matches.drop(columns="gene"),
            on=["sample", "chrom", "start", "delta"],
            how="left",
            validate="1:1",
        )
        checked = ev[ev.fastq_depth.notna() & ev.depth.notna()]
        if not (
            checked.depth.eq(checked.fastq_depth)
            & checked.alt_count.eq(checked.fastq_alt)
        ).all():
            raise ValueError("FASTQ recount differs from the exact-flank report")
    ev.to_csv(out / "evidence.tsv", sep="\t", index=False)
    print(ev.review_tier.value_counts())
    # Final classes need the reconciled evidence: detection first, origin second.
    from src.validation.final_calls import run as final_calls

    final_calls()


if __name__ == "__main__":
    main()
