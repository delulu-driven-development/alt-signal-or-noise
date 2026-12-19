"""Locate the ALT cohort and validate its inputs before counting reads."""

import os
from collections import Counter
from pathlib import Path

import pandas as pd

root = Path(__file__).resolve().parents[2]
out = root / "results/main"


def fastq_files():
    fastq_dir = Path(os.environ.get("ALT_FASTQ_DIR", root / "data"))
    return sorted(fastq_dir.glob("*/*.fastq"))


def check_inputs(paths):
    if Counter(p.parent.name for p in paths) != {"blood": 29, "tumor": 38}:
        raise ValueError("Expected 29 blood and 38 tumor FASTQ files")
    if len({p.stem for p in paths}) != len(paths):
        raise ValueError("Expected distinct FASTQ sample names")
    for f in paths:
        with f.open("rb") as stream:
            if stream.read(1) != b"@":
                raise ValueError("Missing FASTQ payload. Check Git LFS.")


def load_sites():
    sites = pd.read_csv(root / "results/warmup/homopolymers.csv")
    sites = pd.concat(
        [
            sites.assign(panel_set="primary"),
            pd.read_csv(root / "results/warmup/homopolymers_additional.csv").assign(
                panel_set="boundary"
            ),
        ],
        ignore_index=True,
    )
    sites = sites.merge(
        pd.read_table(root / "results/main_summary/flank_audit.tsv"),
        on=["chromosome", "start", "end"],
        how="left",
        validate="1:1",
    )
    if sites.hg19_matches9.isna().any():
        raise ValueError("Refresh hg19 flank audit")
    sites["ambiguous9"] = sites.hg19_matches9 > 1
    sites["near_edge_5bp"] = sites.in_primer
    sites["rank"] = sites.index + 1
    return sites
