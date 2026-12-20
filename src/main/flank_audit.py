"""Count paired 9-base flanks on both hg19 strands, allowing any run length."""
from collections import defaultdict
import ahocorasick
import pandas as pd
from pyfaidx import Fasta
from src.shared.inputs import reference_path, root


def reverse(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def audit():
    sites = pd.read_csv(root / "results/warmup/homopolymers.csv")
    patterns = defaultdict(list)
    counts = [0] * len(sites)
    with Fasta(str(reference_path()), as_raw=True, sequence_always_upper=True) as ref:
        for i, r in sites.iterrows():
            chrom = ref[r.chromosome]
            a, b = chrom[r.start-9:r.start], chrom[r.end:r.end+9]
            patterns[a].append((i, r.nucleotide, b))
            patterns[reverse(b)].append((i, reverse(r.nucleotide), reverse(a)))
        matcher = ahocorasick.Automaton()
        for prefix, options in patterns.items():
            matcher.add_word(prefix, options)
        matcher.make_automaton()
        for name in ref.keys():
            seq = ref[name][:]
            for end, options in matcher.iter(seq):
                for i, base, suffix in options:
                    j = end + 1
                    while j < len(seq) and seq[j] == base:
                        j += 1
                    if seq.startswith(suffix, j):
                        counts[i] += 1
    if not all(counts):
        raise ValueError("Missing reference placement")
    sites[["chromosome", "start", "end"]].assign(hg19_matches9=counts).to_csv(
        root / "results/main_summary/flank_audit.tsv", sep="\t", index=False)


if __name__ == "__main__":
    audit()
