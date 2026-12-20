"""Private read-ID concordance for shortlisted single-end samples."""

import argparse
import re
from pathlib import Path

import pandas as pd
import pysam

from src.shared.inputs import reference_path, fastq_files, out, root


def compare_ids(row, fastq, genome, bam):
    a, b = row.start, row.end
    left = genome.fetch(row.chrom, a - 9, a).upper()
    right = genome.fetch(row.chrom, b, b + 9).upper()
    pattern = re.compile(left + "(" + row.base + "*)" + right)
    reverse = str.maketrans("ACGT", "TGCA")
    exact, alt = set(), set()
    with pysam.FastxFile(str(fastq)) as reads:
        for read in reads:
            seq = read.sequence
            match = pattern.search(seq) or pattern.search(seq.translate(reverse)[::-1])
            if match:
                if read.name in exact:
                    raise ValueError("Duplicate matching FASTQ ID")
                exact.add(read.name)
                if len(match[1]) == row.observed_length:
                    alt.add(read.name)
    if (len(exact), len(alt)) != (row.depth, row.alt_count):
        raise ValueError("FASTQ counts disagree with candidate table")
    overlap, spanning, anchored, local_alt = set(), set(), set(), set()
    for read in bam.fetch(row.chrom, a, b):
        if read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        name = read.query_name
        overlap.add(name)
        positions = {r: q for q, r in read.get_aligned_pairs(matches_only=True)}
        if a - 9 not in positions or b + 8 not in positions:
            continue
        spanning.add(name)
        seq = read.query_sequence[positions[a - 9] : positions[b + 8] + 1]
        match = pattern.fullmatch(seq)
        if match:
            anchored.add(name)
            if len(match[1]) == row.observed_length:
                local_alt.add(name)
    return {
        "sample": row.sample,
        "gene": row.gene,
        "chrom": row.chrom,
        "start": a,
        "delta": row.delta,
        "primary_overlap": len(overlap),
        "spanning": len(spanning),
        "exact_at_locus": len(anchored),
        "fastq_depth": len(exact),
        "fastq_alt": len(alt),
        "alt_at_locus": len(local_alt & alt),
        "alt_outside_overlap": len(alt - overlap),
        "alt_overlap_unresolved": len((alt & overlap) - local_alt),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("table", type=Path, nargs="?", default=out / "review.tsv")
    args = parser.parse_args()
    table = pd.read_table(args.table)
    rows = verify(table[table.classification.str.endswith("_candidate")])
    out.mkdir(exist_ok=True)
    rows.to_csv(out / "bam_review.tsv", sep="\t", index=False)


def verify(table):
    files = fastq_files()
    rows = []
    with pysam.FastaFile(str(reference_path())) as genome:
        for row in table.itertuples():
            (fastq,) = [
                p
                for p in files
                if row.sample
                in (p.stem, p.stem.split("-", 1)[-1].removesuffix("_HS_v2"))
            ]
            name = fastq.stem.split("-", 1)[-1].removesuffix("_HS_v2")
            with pysam.AlignmentFile(
                str(root / "results/bam" / (name + ".bam"))
            ) as bam:
                rows.append(compare_ids(row, fastq, genome, bam))
    if not rows:
        raise ValueError("No candidates")
    return pd.DataFrame(rows)


if __name__ == "__main__":
    main()
