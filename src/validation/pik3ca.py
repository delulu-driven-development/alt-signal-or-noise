"""Post-hoc B340 review. Count both PIK3CA sites on individual FASTQ reads."""
import re
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

import pandas as pd
from pyfaidx import Fasta

from src.shared.inputs import reference_path, check_inputs, fastq_files, root


def reverse(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def patterns(ref):
    # hg19 chr3, zero-based. Include exactly nine bases on either side.
    result = []
    for start, run in [(178916780, "CCCCC"), (178916856, "TTTTTT")]:
        end = start + len(run)
        if ref[start:end] != run:
            raise ValueError("PIK3CA reference mismatch")
        result.append((ref[start-9:start], run[0], ref[end:end+9]))
    return [(a, re.compile(a + "(" + b + "*)" + c)) for a, b, c in result]


def joint(seq, anchors):
    hits = []
    for left, pattern in anchors:
        if left not in seq:
            return None
        matches = list(pattern.finditer(seq))
        if len(matches) != 1:
            return None
        hits.append(matches[0])
    if hits[0].end() > hits[1].start():
        return None
    return len(hits[0][1]) == 4, len(hits[1][1]) == 5


def scan(args):
    path, anchors = args
    counts = Counter()
    first = anchors[0][0]
    rev = reverse(first)
    with path.open("rb") as stream:
        for header in stream:
            seq = stream.readline().strip().decode("ascii")
            if not (header.startswith(b"@") and stream.readline().startswith(b"+")
                    and seq and len(stream.readline().strip()) == len(seq)):
                raise ValueError(path)
            if first not in seq and rev not in seq:
                continue
            f = joint(seq, anchors) if first in seq else None
            r = joint(reverse(seq), anchors) if rev in seq else None
            if (f is None) != (r is None):
                counts["F" if f else "R", *(f or r)] += 1
    for strand in ("F", "R"):
        cells = [counts[strand, c, t] for c, t in
                     [(False, False), (True, False), (False, True), (True, True)]]
        counts[strand] = [path.stem, path.parent.name, strand, *cells]
    return counts["F"], counts["R"]


def main():
    paths = fastq_files()
    check_inputs(paths)
    with Fasta(str(reference_path()),
               as_raw=True, sequence_always_upper=True) as fasta:
        anchors = patterns(fasta["chr3"])
    with ProcessPoolExecutor(max_workers=6) as pool:
        pairs = pool.map(scan, [(p, anchors) for p in paths])
        frame = pd.DataFrame([row for pair in pairs for row in pair],
                             columns="sample tissue strand neither c_only t_only both".split())
    frame["joint_depth"] = frame.iloc[:, 3:].sum(axis=1)
    frame["expected_if_independent"] = ((frame.c_only + frame.both) * (frame.t_only + frame.both)
                                         / frame.joint_depth.replace(0, float("nan")))
    report(frame)


def report(frame):
    frame = frame.copy()
    frame["group"] = frame["tissue"].where(~frame["sample"].str.endswith("-B340"), "B340")
    if frame.loc[frame.group == "B340", "sample"].nunique() != 1:
        raise ValueError("Expected one B340 sample")
    frame["callable_samples"] = (frame.joint_depth > 0).astype(int)
    frame = frame.groupby(["group", "strand"]).sum(numeric_only=True, min_count=1).reset_index()
    frame.to_csv(root / "results/main_summary/pik3ca_joint.tsv", sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    main()
