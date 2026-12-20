"""Review shortlisted alleles by local alignment and quality sensitivity."""

from collections import Counter

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from src.shared.inputs import reference_path


def align_review(review, files):
    """Independent local haplotype competition on shortlisted sample/locus pairs."""
    import edlib

    paths = {p.stem: p for p in files}
    result = []
    with Fasta(str(reference_path())) as genome:
        for row in review.itertuples():
            chrom = genome[row.chrom]
            left = str(chrom[row.start - 12 : row.start]).upper()
            right = str(chrom[row.end : row.end + 12]).upper()
            templates = [
                left + row.base * l + right
                for l in range(max(row.length, row.observed_length) + 5)
            ]
            hits = Counter()
            ties = 0
            with paths[row.sample].open() as stream:
                for header in stream:
                    seq = next(stream).strip()
                    next(stream)
                    next(stream)
                    best = 3
                    winners = set()
                    for read in (seq, seq.translate(COMPLEMENT)[::-1]):
                        if left[:8] not in read and right[-8:] not in read:
                            continue
                        for length, template in enumerate(templates):
                            distance = edlib.align(
                                template, read, mode="HW", k=min(2, best)
                            )["editDistance"]
                            if distance < 0:
                                continue
                            if distance < best:
                                winners.clear()
                                best = distance
                            winners.add(length)
                    if len(winners) == 1:
                        hits[winners.pop()] += 1
                    elif winners:
                        ties += 1
            depth = sum(hits.values())
            alt = hits[row.observed_length]
            result.append((depth, alt, alt / depth if depth else np.nan, ties))
    return review.join(
        pd.DataFrame(
            result,
            index=review.index,
            columns=["aligned_depth", "aligned_alt", "aligned_vaf", "alignment_ties"],
        )
    )


COMPLEMENT = str.maketrans("ACGT", "TGCA")


def review_candidates(var, files):
    review = var[var.classification.str.endswith("_candidate")]
    review = align_review(review, files)
    review["quality_check"] = np.select(
        [review.q20_depth < 30, review.q20_vaf == 0],
        ["insufficient Q20 depth", "no Q20 support"],
        default="Q20 support",
    )
    review["interpretation"] = np.select(
        [
            review.quality_check.eq("no Q20 support"),
            review.qc_flag,
            review.classification.eq("germline_het_candidate"),
        ],
        [
            "quality-sensitive, verify independently",
            "sample QC warning, verify independently",
            "heterozygous pattern, unconfirmed",
        ],
        default="unconfirmed tumor candidate",
    )
    return review
