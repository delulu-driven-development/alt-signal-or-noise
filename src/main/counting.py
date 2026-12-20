"""Build exact flank patterns and count primary, relaxed and Q20 reads."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cache

import ahocorasick
import pandas as pd
from pyfaidx import Fasta

from src.shared.inputs import load_sites, reference_path


@dataclass
class Panel:
    sites: pd.DataFrame
    anchors: list[str]
    matcher: ahocorasick.Automaton


@cache
def panel():
    """Build the matcher once per worker, only when reads are needed."""
    sites = load_sites()
    anchors = []
    patterns = defaultdict(list)
    with Fasta(str(reference_path())) as genome:
        for i, r in sites.iterrows():
            chrom = genome[r.chromosome]
            left = str(chrom[r.start - 9 : r.start]).upper()
            right = str(chrom[r.end : r.end + 9]).upper()
            if not (str(chrom[r.start : r.end]).upper() == r.sequence):
                raise ValueError(
                    "Invariant failed: str(chrom[r.start : r.end]).upper() == r.sequence"
                )
            anchors.append(left[-1])
            for d in (0, 1):

                def orient(s, d=d):
                    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1] if d else s

                a, b = (orient(right), orient(left)) if d else (left, right)
                patterns[a[-7:]].append((i, d, orient(r.nucleotide), a, b))
    matcher = ahocorasick.Automaton()
    for flank, options in patterns.items():
        matcher.add_word(flank, options)
    matcher.make_automaton()
    return Panel(sites, anchors, matcher)


def count(path):
    counts = Counter()
    matcher = panel().matcher
    reads = 0
    with path.open(encoding="ascii") as stream:
        for header in stream:
            seq = stream.readline().rstrip()
            plus = stream.readline()
            quality = stream.readline().rstrip()
            if not (
                header.startswith("@")
                and plus.startswith("+")
                and seq
                and len(seq) == len(quality)
            ):
                raise ValueError((path, reads))
            reads += 1
            seen = set()
            for end, options in matcher.iter(seq):
                for i, direction, base, left, right in options:
                    j = end + 1
                    while j < len(seq) and seq[j] == base:
                        j += 1
                    if not seq.startswith(right[:7], j):
                        continue
                    # Direction codes 0/1 primary, 2/3 relaxed, 4/5 Q20.
                    for group in (2, 0, 4):
                        if group == 0 and (
                            end < 8
                            or seq[end - 8 : end + 1] != left
                            or not seq.startswith(right, j)
                        ):
                            break
                        if group == 4 and min(quality[end : j + 1]) < "5":
                            break
                        if (i, group) not in seen:
                            counts[i, direction + group, j - end - 1] += 1
                            seen.add((i, group))
    if not reads:
        raise ValueError(path)
    print(path.name, reads, flush=True)
    return reads, counts


def primary_depth(c, i):
    return sum(n for (k, d, l), n in c.items() if k == i and d < 2)
