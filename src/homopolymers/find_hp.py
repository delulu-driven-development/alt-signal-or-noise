"""Find maximal reference runs fully contained in one BED amplicon."""

import argparse
import re
from pathlib import Path

import pandas as pd
import yaml
from pyfaidx import Fasta

CONFIG = Path(__file__).resolve().parents[2] / "config/config.yaml"
RUN = re.compile(r"([ACGT])\1*")


def catalogue(bed, genome, min_length):
    rows = []
    with bed.open() as intervals:
        for line in intervals:
            fields = line.split()
            if not fields or fields[0].startswith("#") or fields[0] in {"track", "browser"}:
                continue
            chrom = fields[0]
            start, end = map(int, fields[1:3])
            ref = genome[chrom]
            if not 0 <= start < end <= len(ref):
                raise ValueError(f"Invalid interval: {line.strip()}")
            name = fields[3] if len(fields) > 3 else f"{chrom}:{start}-{end}"
            # One base on either side exposes any run truncated by the BED interval.
            offset = max(0, start - 1)
            seq = str(ref[offset:min(end + 1, len(ref))]).upper()
            for match in RUN.finditer(seq):
                left, right = offset + match.start(), offset + match.end()
                if start <= left and right <= end and right - left >= min_length:
                    rows.append((chrom, left, right, match[1], right - left, name))

    keys = ["chromosome", "start", "end", "nucleotide", "length"]
    frame = pd.DataFrame(rows, columns=[*keys, "amplicon_id"])
    frame = frame.groupby(keys, as_index=False).amplicon_id.agg(
        lambda names: ",".join(sorted(set(names)))
    )
    frame.insert(0, "rank", frame.length.rank(method="dense", ascending=False).astype(int))
    return frame.sort_values(["rank", "chromosome", "start"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bed", type=Path, required=True)
    parser.add_argument("--ref", required=True)
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    minimum = yaml.safe_load(CONFIG.read_text())["homopolymers"]["min_length"]
    with Fasta(args.ref, as_raw=True) as genome:
        frame = catalogue(args.bed, genome, minimum)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
