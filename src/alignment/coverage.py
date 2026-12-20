"""F2 · Amplicon coverage and alignment QC.

    python -m src.alignment.coverage

results/alignment/coverage.tsv: sample × amplicon: read count, mean depth,
fraction of reads extending beyond the amplicon by > `edge_slop` bp (a sign of untrimmed primers).
results/alignment/sample_qc.tsv: per sample: reads, mapped, on-target, median depth, number of "failed" amplicons.
"""

import multiprocessing as mp

import numpy as np
import pandas as pd
import pysam

from src.shared.common import (
    data_path,
    list_samples,
    load_config,
    out_dir,
    rel,
    write_tsv,
)

EDGE_SLOP = 5
FAILED_FRACTION = 0.2  # an amplicon "failed" if its depth is < 20% of the sample median


def read_panel(path) -> pd.DataFrame:
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith(("track", "browser", "#")) or not line.strip():
                continue
            chrom, start, end, amp = line.split("\t")[:4]
            rows.append((chrom, int(start), int(end), amp))
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "amplicon_id"])


def sample_coverage(args) -> pd.DataFrame:
    sample, bam_path, panel, min_mapq = args
    rows = []
    with pysam.AlignmentFile(str(bam_path)) as bam:
        for a in panel.itertuples():
            n = beyond = 0
            for r in bam.fetch(a.chrom, a.start, a.end):
                if r.is_secondary or r.is_supplementary or r.mapping_quality < min_mapq:
                    continue
                n += 1
                if r.reference_start < a.start - EDGE_SLOP or r.reference_end > a.end + EDGE_SLOP:
                    beyond += 1
            cov = bam.count_coverage(a.chrom, a.start, a.end, quality_threshold=0, read_callback="nofilter")
            depth = np.sum(cov, axis=0)
            rows.append(
                {
                    "sample": sample.sample,
                    "group": sample.group,
                    "amplicon_id": a.amplicon_id,
                    "reads": n,
                    "mean_depth": round(float(depth.mean()), 1),
                    "min_depth": int(depth.min()),
                    "frac_beyond_edge": round(beyond / n, 4) if n else np.nan,
                }
            )
    return pd.DataFrame(rows)


def main() -> None:
    cfg = load_config()
    panel = read_panel(data_path(cfg, "panel_bed"))
    samples = [s for s in list_samples(cfg) if s.bam(cfg).exists()]
    jobs = [(s, s.bam(cfg), panel, cfg["counting"]["min_mapq"]) for s in samples]
    with mp.get_context("fork").Pool(cfg["align"]["workers"]) as pool:
        cov = pd.concat(pool.map(sample_coverage, jobs), ignore_index=True)

    med = cov.groupby("sample").mean_depth.transform("median")
    cov["failed"] = cov.mean_depth < FAILED_FRACTION * med
    main_dir = out_dir(cfg, "main_dir")
    write_tsv(cov, main_dir / "coverage.tsv")

    align_qc = pd.read_csv(rel(cfg["outputs"]["main_dir"]) / "align_qc.tsv", sep="\t")
    per_sample = cov.groupby(["sample", "group"]).agg(
        reads_on_amplicons=("reads", "sum"),
        median_amplicon_depth=("mean_depth", "median"),
        failed_amplicons=("failed", "sum"),
        frac_beyond_edge=("frac_beyond_edge", "median"),
    )
    qc = align_qc.merge(per_sample.reset_index(), on=["sample", "group"], how="left")
    # A read touching two neighbouring amplicons is counted twice, so we clip to 1.
    qc["on_target_frac"] = (qc.reads_on_amplicons / qc.mapped).clip(upper=1).round(4)
    write_tsv(qc, main_dir / "sample_qc.tsv")

    print(qc.groupby("group")[["reads", "mapped_frac", "on_target_frac", "median_amplicon_depth", "failed_amplicons"]]
          .median().to_string())
    print(f"Median fraction of reads beyond the amplicon by > {EDGE_SLOP} bp: {cov.frac_beyond_edge.median():.3f}")


if __name__ == "__main__":
    main()
