"""Assemble analysis tables and publish a completed private report."""

import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory

from src.main.annotations import annotate
from src.main.cohort import (
    amplicons,
    categorize_regions,
    link_alleles,
    rank_regions,
    sample_qc,
)
from src.main.evidence import attach_normal
from src.main.observations import observations
from src.main.review import review_candidates
from src.main.screening import classify
from src.main.stability import stability_metrics
from src.main.workbook import summary_notes, write_workbook


def write_bed(out, alleles):
    with open(out / "hotspots.bed", "w") as f:
        print('track name="HP" type=bedDetail', file=f)
        for r in alleles.itertuples():
            details = f"REF={r.base * r.length};OBS={r.base * (r.length + r.delta)};ANCHOR={r.anchor}"
            print(
                r.chrom,
                r.start,
                r.end,
                r.allele_id,
                details,
                r.amplicon_id,
                sep="\t",
                file=f,
            )


def report(panel, files, samples, tables, out):
    sites = panel.sites
    df, var, tests = observations(sites, files, samples)
    alleles = annotate(var, df, sites, tables)
    attach_normal(var, df)
    classify(var, tests)
    meta = sites.rename(columns={"chromosome": "chrom"}).set_index(["chrom", "start"])[
        ["panel_set", "near_edge_5bp", "hg19_matches9", "ambiguous9"]
    ]
    var = var.join(meta, on=["chrom", "start"])
    original = df.join(meta, on=["chrom", "start"])
    qc = sample_qc(var, df)
    var = var.join(qc.set_index("sample").qc_flag, on="sample")

    # The same stable allele ID links the BED, classification and review.
    by_locus = (
        sites.rename(columns={"chromosome": "chrom"})
        .assign(anchor=panel.anchors)
        .set_index(["chrom", "start"])
    )
    alleles = link_alleles(alleles, var, by_locus)
    regions = rank_regions(df, original, qc, by_locus, meta)
    regions = regions.join(
        stability_metrics(original, var), on=["chrom", "start"], validate="1:1"
    )
    regions = categorize_regions(regions)
    amps = amplicons(regions)
    review = review_candidates(var, files)

    write_bed(out, alleles)
    alleles.to_csv(out / "alleles.tsv", sep="\t", index=False, na_rep="NA")
    original.drop(columns=["forward_fraction", "reverse_fraction"]).to_csv(
        out / "samples.tsv", sep="\t", index=False
    )
    amps.to_csv(out / "amplicons.tsv", sep="\t", index=False, na_rep="NA")
    print(var.classification.value_counts(), qc.head(3), flush=True)
    for name, frame in [("regions", regions), ("variants", var), ("qc", qc)]:
        frame.to_csv(out / (name + ".tsv"), sep="\t", index=False)
    var[var.review_tier.isin(["technical", "secondary"])].to_csv(
        out / "additional_review.tsv", sep="\t", index=False
    )
    review.to_csv(out / "review.tsv", sep="\t", index=False)
    notes = summary_notes(files, samples, sites, regions, var, alleles, review, qc)
    write_workbook(out, notes, regions, amps, review, qc, alleles, var, original)


def publish(panel, files, samples, tables, out):
    with TemporaryDirectory(dir=out.parent, prefix=".main-") as directory:
        stage = Path(directory)
        report(panel, files, samples, tables, stage)
        products = sorted(stage.iterdir())
        manifest = stage / "COMPLETE.sha256"
        manifest.write_text(
            "".join(
                f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}\n"
                for path in products
            )
        )
        (out / manifest.name).unlink(missing_ok=True)
        for path in [*products, manifest]:
            path.replace(out / path.name)
