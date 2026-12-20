"""Assemble the jury submission in results/submission from the aggregate result tables.

    python -m src.submission.build

  hotspots.bed             one row per observed non-reference run length (ALT example format)
  regions.tsv              panel loci: cohort statistics, rank, bootstrap CI, region category
  classification.tsv       per allele: final-class counts and the strongest call
  candidate_evidence.tsv   selected candidates with exact-flank, alignment and Q20 evidence
  final_classes.tsv        observation counts by tissue, final class and confidence

Aggregate tables and abbreviated candidate labels only. The build fails if a file contains FASTQ sample identifiers.
Also refreshes the summary block of README.md (between SUMMARY-START / SUMMARY-END markers),
so the numbers in the README always come from the same tables.
"""

from src.shared.common import link_result, min_hp_length

import pandas as pd

from src.shared.inputs import root

SUMMARY = root / "results/main_summary"
OUT = root / "results/submission"
FILES = {
    "hotspots.bed": SUMMARY / "hotspots.bed",
    "regions.tsv": SUMMARY / "regions.tsv",
    "classification.tsv": SUMMARY / "allele_classes.tsv",
    "candidate_evidence.tsv": SUMMARY / "candidate_evidence.tsv",
    "final_classes.tsv": SUMMARY / "final_classes.tsv",
}


def check_private(path):
    data = path.read_bytes()
    header = data.split(b"\n", 1)[0].split(b"\t")
    if b"IonXpress_" in data or b"sample" in header:
        raise ValueError(f"Sample-level identifiers in {path.name}")


def pct(x, d=1):
    return "—" if pd.isna(x) else f"{100 * x:.{d}f}%"


def summary_block():
    regions = pd.read_table(SUMMARY / "regions.tsv")
    classes = pd.read_table(SUMMARY / "final_classes.tsv")
    ev = pd.read_table(SUMMARY / "candidate_evidence.tsv")
    nulls = pd.read_table(SUMMARY / "null_calibration.tsv").groupby("method")[["blocks", "blocks_with_hits"]].sum()
    fn = pd.read_table(SUMMARY / "fn_metrics.tsv").set_index("signal")
    ml = root / "results/ml"
    cv = pd.read_table(ml / "cv_metrics.tsv").set_index("model").loc["compact"]
    cal = pd.read_table(ml / "calibration_metrics.tsv").set_index("method")
    chosen = cal.index[cal.chosen.astype(str).str.lower().eq("true")][0]
    prim = regions[regions.panel_set == "primary"]
    ranked = prim[prim.primary_rank.notna()].sort_values("primary_rank")
    cats = prim.region_category.value_counts()
    by_len = ranked.groupby("length").median_nonref.median()
    cls = classes.groupby("final_class").observations.sum()
    calls = ev[ev.final_class.isin(["germline", "somatic"])]
    call_text = "; ".join(
        f"{r.gene} {r.change} in {r.tissue} {r.sample_label} → **{r.final_class}** ({r.confidence}; VAF {pct(r.exact_vaf)})"
        for r in calls.itertuples()
    )
    lines = [
        "## Summary",
        "",
        f"- **Panel:** {len(prim)} complete homopolymers ≥ {min_hp_length()} bp in 210 amplicons; {len(ranked)} measurable in ≥ 10 of 67 samples.",
        f"- **Non-reference fraction by run length:** median across ranked loci {pct(by_len.get(3))} at 3 bp, "
        f"{pct(by_len.get(6))} at 6 bp, {pct(by_len.get(8))} at 8 bp, {pct(by_len.get(14))} at 14 bp.",
        f"- **Region reliability:** " + ", ".join(f"{k.replace('_', ' ')} {v}" for k, v in cats.items()) + ".",
        f"- **Classification of {int(cls.sum()):,} observed length changes:** "
        + ", ".join(f"{k} {int(v):,}" for k, v in cls.items())
        + ". Unresolved includes every low-coverage observation: low coverage is never called noise.",
        f"- **Candidate origins:** {call_text}. No matched normals are available. All four tumor candidates come from one QC-flagged sample.",
        f"- **Calibrated statistics (three null scenarios):** blocks with false BH hits "
        f"{int(nulls.loc['Fitted', 'blocks_with_hits'])}/{int(nulls.loc['Fitted', 'blocks'])} with the plug-in "
        f"background → {int(nulls.loc['Calibrated', 'blocks_with_hits'])}/{int(nulls.loc['Calibrated', 'blocks'])} "
        f"with the calibrated one (known parameters: {int(nulls.loc['Known', 'blocks_with_hits'])}/{int(nulls.loc['Known', 'blocks'])}).",
        f"- **Synthetic review retention:** {pct(fn.loc[0.05, 'review_retention'], 0)} of 5% and "
        f"{pct(fn.loc[0.10, 'review_retention'], 0)} of 10% VAF signals retained; false calls "
        f"{pct(fn.false_positive_rate_call.iloc[0], 2)}.",
        f"- **ML (bonus):** strand ρ {cv.spearman_strand:.2f} (3-mers {cv.spearman_strand_3mer:.2f}), "
        f"AUROC {cv.auroc_unstable_3_5:.2f} for ≥ 5% noise in 3–5-mers; {chosen.replace('_', ' ')} calibration "
        f"misses {pct(cal.loc[chosen, 'missed_unstable_5pct'])} of unstable cases at 5%.",
        "",
        "### Official results",
        "",
        "| File | Contents |",
        "|---|---|",
        "| [results/submission/hotspots.bed](results/submission/hotspots.bed) | Observed non-reference run lengths in the ALT example format |",
        "| [results/submission/regions.tsv](results/submission/regions.tsv) | Cohort statistics, rank, bootstrap CI and reliability category per locus |",
        "| [results/submission/classification.tsv](results/submission/classification.tsv) | Final-class counts and strongest call per allele |",
        "| [results/submission/candidate_evidence.tsv](results/submission/candidate_evidence.tsv) | Evidence for selected candidates |",
        "| [notebooks/](notebooks/) | 01 warm-up · 02 main analysis · 03 machine learning (executed) |",
        "",
        "### Top-10 unstable homopolymers",
        "",
        "| # | Gene | Run | Locus (hg19, 1-based) | Median | 95% CI | Forward | Reverse | Category |",
        "|---:|---|---|---|---:|---|---|---:|---|",
    ]
    for r in ranked.head(10).itertuples():
        lines.append(
            f"| {int(r.primary_rank)} | {r.gene} | {r.base}{int(r.length)} | {r.chrom}:{r.start + 1} | "
            f"{pct(r.median_nonref)} | {pct(r.median_lo)}–{pct(r.median_hi)} | "
            f"{pct(r.forward_median)} | {pct(r.reverse_median)} | {r.region_category.replace('_', ' ')} |"
        )
    return "\n".join(lines) + "\n"


def update_readme():
    path = root / "README.md"
    text = path.read_text()
    start, end = "<!-- SUMMARY-START -->", "<!-- SUMMARY-END -->"
    if start not in text or end not in text:
        raise ValueError("README.md has no summary markers")
    head, rest = text.split(start, 1)
    _, tail = rest.split(end, 1)
    path.write_text(head + start + "\n" + summary_block() + end + tail)


def validate_submission(folder):
    """Cross-check the ALT bedDetail, region and observation units before delivery."""
    variants = pd.read_table(folder / "classification.tsv").set_index("allele_id")
    if not variants.index.is_unique or variants.index.hasnans:
        raise ValueError("Missing or duplicate allele identifier")
    regions = pd.read_table(folder / "regions.tsv")
    keys = ["chrom", "start", "end"]
    if regions.duplicated(keys).any() or not pd.MultiIndex.from_frame(variants[keys]).isin(
            pd.MultiIndex.from_frame(regions[keys])).all():
        raise ValueError("Missing or duplicate region coordinates")
    totals = pd.read_table(folder / "final_classes.tsv").groupby("final_class").observations.sum()
    counts = variants[["final_noise", "final_germline", "final_somatic", "final_unresolved"]]
    if not counts.sum(axis=1).eq(variants.observations).all() or not counts.sum().sort_index().equals(
            totals.add_prefix("final_").reindex(counts.columns, fill_value=0).sort_index()):
        raise ValueError("Inconsistent observation counts")
    expected = {}
    for allele, row in variants.iterrows():
        ref = row.base * row.length
        obs = row.base * (row.length + row.delta)
        if row.end - row.start != len(ref) or row.length + row.delta < 0 or not row.delta:
            raise ValueError(f"Invalid length for {allele}")
        expected[allele] = [row.chrom, str(row.start), str(row.end), allele,
                            f"REF={ref};OBS={obs};ANCHOR={row.anchor}", row.amplicon_id]
    with (folder / "hotspots.bed").open() as bed:
        if "type=bedDetail" not in bed.readline():
            raise ValueError("Missing bedDetail header")
        for n, line in enumerate(bed, 2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 6 or expected.pop(fields[3], None) != fields:
                raise ValueError(f"BED mismatch at line {n}")
    if expected:
        raise ValueError(f"Missing BED alleles: {len(expected)}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for name, src in FILES.items():
        link_result(src, OUT / name)
    validate_submission(OUT)
    for path in OUT.iterdir():
        if path.suffix in (".tsv", ".bed"):
            check_private(path)
    update_readme()
    print("->", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()
