"""Build the interpretation sheet and format the private Excel report."""

import pandas as pd


def summary_notes(files, samples, sites, regions, var, alleles, review, qc):
    best = regions.iloc[0]
    notes = [
        (
            "Screen only",
            "BH q < 0.01 does not guarantee 1% FDR. See the current null calibration table for simulated rejection rates. No confirmed somatic mutations.",
        ),
        (
            "Shared reads",
            "Two PIK3CA deletions co-occur on 20 of 1,176 jointly measurable reads. Treat them as dependent observations. MET loses all Q20 support.",
        ),
        (
            "Mapping",
            "ambiguous9 flags multiple possible hg19 matches with variable repeat length. Counts are panel measurements without genome-wide alignment.",
        ),
        (
            "AF warning",
            "UCSC and combined gnomAD differ by >10 percentage points for flagged alleles. Do not interpret these frequencies in isolation.",
        ),
        (
            "Coverage",
            f"{len(files)} samples, {sum(n for n, _ in samples):,} reads, {len(sites)} fully covered runs. {regions['rank'].count()} regions ranked.",
        ),
        (
            "Main finding",
            f"{best.gene} {best.base}{best.length} has the highest median nonreference fraction ({best.median_nonref:.2%}). Blood {best.blood:.2%}, tumor {best.tumor:.2%}.",
        ),
        (
            "Interpretation",
            "Shared signals may mix technical errors and common alleles. ERBB4 A14 has a common deletion (rs67894136).",
        ),
        (
            "Review",
            f"{sum(var.classification == 'germline_het_candidate')} possible heterozygotes. {sum(var.classification == 'uncertain_tumor_signal')} tumor signals failed direction checks. Check normal_depth and normal_alt for confirmed pairs.",
        ),
        (
            "Regions",
            "hg19 BED coordinates. Rank by median nonreference fraction at depth ≥30 across ≥10 samples. Blank rank means insufficient coverage.",
        ),
        (
            "Samples",
            "Depth counts reads with two exact 9-base flanks and a pure repeat between them. Missing fractions mean zero depth.",
        ),
        (
            "Variants",
            "One row per observed alternate length per sample. Absent lengths have zero support. VAF = alternate reads / depth. Wilson 95% intervals assume independent reads.",
        ),
        (
            "Background",
            "Leave-one-out beta-binomial by tissue, ≥10 peers. Test depth ≥100, ≥5 alternate reads, BH q<0.01. Unobserved counts included for cohort-observed lengths.",
        ),
        (
            "Germline",
            "Blood outlier VAF 30–70% with peer background <10%. A tumor-only observation cannot establish inheritance.",
        ),
        (
            "Somatic",
            "Tumor excess ≥3 points with both directions. Unpaired high VAF remains unresolved. See additional_review.tsv for secondary and technical flags.",
        ),
        (
            "Limits",
            "Noise means compatible with background. Thresholds are exploratory. Flank changes, partial reads and interrupted repeats are excluded. Blank AF means no exact match in the public subset.",
        ),
    ]
    notes.extend(
        [
            (
                "Alleles",
                "Each observed length change includes all eligible samples in the denominator, even those without support. Pooled VAF weights samples by depth.",
            ),
            (
                "Sensitivity",
                "flank7 allows shorter exact flanks. Q20 requires quality ≥20 across the repeat and adjacent bases. Both use the same FASTQ and are sensitivity checks.",
            ),
            (
                "Direction",
                "Two-sided Fisher exact test compares alternate and other reads by orientation for shortlisted variants. P-values are descriptive and unadjusted.",
            ),
            (
                "Population",
                f"{alleles.rsid.ne('').sum()} length changes match UCSC hg19 snp151Common. AF describes population alleles, not within-sample read fractions.",
            ),
            (
                "Source",
                "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/snp151Common.txt.gz",
            ),
        ]
    )
    notes.append(
        (
            "Alignment",
            "Review compares repeat lengths with 12-base flanks using edlib HW, one exact outer 8-mer and ≤2 edits. Equal best lengths are excluded. Local checks share the original reads.",
        )
    )
    for r in review[review.classification == "germline_het_candidate"].itertuples():
        notes.append(
            (
                r.gene,
                f"{r.tissue} {r.base}{r.length} to {r.base}{r.observed_length}. Primary VAF {r.vaf:.2%}, local alignment {r.aligned_vaf:.2%}. Compatible with heterozygosity.",
            )
        )
    notes.append(
        (
            "Candidate status",
            f"{sum(var.classification == 'somatic_candidate')} tumor candidates. Neither q-values nor read realignment establish somatic origin. Check matched normals and independent material.",
        )
    )
    for sample in qc[qc.qc_flag].itertuples():
        notes.append(
            (
                "Sample QC",
                f"{sample.sample} has {sample.outlier} outliers including {sample.biased} directional imbalances. Outlier burden per eligible site exceeds the tissue upper quartile plus 3 IQR.",
            )
        )
    notes.append(
        (
            "Direction QC",
            "Direction warning flags a median gap >20 percentage points or pooled orientation share outside 10–90%. Direction medians exclude samples with zero reads on that strand.",
        )
    )
    for r in regions[
        (regions.chrom == "chr3") & (regions.start == 178928155)
    ].itertuples():
        notes.append(
            (
                "PIK3CA edge",
                f"At {r.start}, median nonreference fractions differ by orientation ({r.forward_median:.1%} vs {r.reverse_median:.1%}). Forward share {r.forward_share:.1%}. The pooled estimate depends on read selection.",
            )
        )
    for r in review[review.quality_check == "no Q20 support"].itertuples():
        notes.append(
            (
                "Quality warning",
                f"{r.gene} {r.chrom} {r.start} has no alternate support among {r.q20_depth} Q20 reads. Treat as quality-sensitive. Q20 selection may also bias length estimates.",
            )
        )
    notes.extend(
        [
            (
                "Amplicons",
                "All designed intervals. Worst locus is the largest ranked median among overlapping runs. Overlapping amplicons can share a locus.",
            ),
            (
                "Sensitivity",
                "depth50 raises the ranking depth to 50. without_flags excludes QC-flagged samples. Each median still requires at least ten eligible samples.",
            ),
            (
                "Allele matching",
                "UCSC population_af and the gnomAD snapshot gnomad_af are separate sources. Missing AF is unknown. rsIDs do not transfer clinical interpretations.",
            ),
            (
                "Classification",
                "Counts per allele include every observed sample call. Low depth and unresolved signals are explicitly withheld. Review is a shortlist for follow-up only.",
            ),
        ]
    )
    return notes


def write_workbook(out, notes, regions, amps, review, qc, alleles, var, original):
    regions["locus"] = (
        regions.gene
        + " "
        + regions.base
        + regions.length.astype(str)
        + " @ "
        + regions.start.astype(str)
    )
    import xlsxwriter

    with xlsxwriter.Workbook(out / "Main.xlsx", {"constant_memory": True}) as book:
        header = book.add_format(
            {"bold": True, "bg_color": "#124559", "font_color": "white"}
        )
        pct = book.add_format({"num_format": "0.00%"})
        wrap = book.add_format({"text_wrap": True, "valign": "vcenter"})
        for name, frame in [
            (
                "Summary",
                pd.DataFrame(notes, columns=["ALT panel", "Homopolymer analysis"]),
            ),
            ("Regions", regions),
            ("Amplicons", amps),
            ("Review", review),
            ("AdditionalReview", var[var.review_tier.isin(["secondary", "technical"])]),
            ("SampleQC", qc),
            ("Alleles", alleles),
            ("Variants", var),
            ("Samples", original),
        ]:
            sheet = book.add_worksheet(name)
            sheet.freeze_panes(1, 1)
            if name == "Regions":
                j = frame.columns.get_loc("median_nonref")
                sheet.conditional_format(
                    1, j, len(frame), j, {"type": "data_bar", "bar_color": "#73CEC0"}
                )
            if name == "Summary":
                chart = book.add_chart({"type": "bar"})
                for field, color in [("blood", "#21867A"), ("tumor", "#DE7849")]:
                    j = regions.columns.get_loc(field)
                    k = regions.columns.get_loc("locus")
                    chart.add_series(
                        {
                            "name": field,
                            "categories": ["Regions", 1, k, 10, k],
                            "values": ["Regions", 1, j, 10, j],
                            "fill": {"color": color},
                        }
                    )
                chart.set_title(
                    {"name": "Top 10 regions by median nonreference fraction"}
                )
                chart.set_x_axis({"num_format": "0%", "min": 0, "max": 1})
                chart.set_y_axis({"reverse": True})
                chart.set_size({"width": 710, "height": 440})
                sheet.insert_chart("D2", chart)
            sheet.write_row(0, 0, list(frame.columns), header)
            sheet.set_row(0, 24)
            for j, col in enumerate(frame):
                fmt = (
                    pct
                    if col
                    in [
                        "aligned_vaf",
                        "q20_median",
                        "flank7_median",
                        "population_af",
                        "prevalence",
                        "pooled_vaf",
                        "max_vaf",
                        "q20_vaf",
                        "flank7_vaf",
                        "flank7_nonref",
                        "q20_nonref",
                        "median_nonref",
                        "p90_nonref",
                        "blood",
                        "tumor",
                        "median_insertion",
                        "median_deletion",
                        "vaf",
                        "blood_median",
                        "bg_rate",
                        "forward_fraction",
                        "reverse_fraction",
                        "forward_median",
                        "reverse_median",
                        "forward_share",
                        "strand_gap",
                        "outlier_rate",
                        "low95",
                        "high95",
                        "nonref_fraction",
                        "insertion_fraction",
                        "deletion_fraction",
                    ]
                    else None
                )
                sheet.set_column(
                    j,
                    j,
                    (
                        [22, 100][j]
                        if name == "Summary"
                        else max(
                            len(col) + 5,
                            34
                            if col
                            in (
                                "sample",
                                "classification",
                                "reason",
                                "locus",
                            )
                            else 13,
                        )
                    ),
                    wrap if name == "Summary" else fmt,
                )
            for k, row in enumerate(frame.itertuples(index=False, name=None), 1):
                if name == "Summary":
                    sheet.set_row(k, 44)
                sheet.write_row(k, 0, [None if pd.isna(x) else x for x in row])
            if name != "Summary":
                sheet.autofilter(0, 0, len(frame), len(frame.columns) - 1)
