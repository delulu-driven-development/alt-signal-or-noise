"""Independent release checks. Run from repository root."""

import re
from src.shared.common import min_hp_length
from pathlib import Path


import pandas as pd
from pyfaidx import Fasta
from sklearn.metrics import average_precision_score


def read(name):
    return pd.read_csv(Path("results") / (name + ".tsv"), sep="\t", low_memory=False)


def require(ok, label):
    if not ok:
        raise ValueError(label)


def panel():
    minimum = min_hp_length()
    w = read("warmup/homopolymers")
    ref = Fasta("data/hg19.fasta", rebuild=False)
    expected = set()
    for line in (
        Path("data/OncoPanel_Hotspot_210_Designed.bed").read_text().splitlines()[1:]
    ):
        chrom, left, right, *_ = line.split()
        a, b = int(left), int(right)
        seq = str(ref[chrom][a - 1 : b + 1]).upper()
        for m in re.finditer(rf"([ACGT])\1{{{minimum - 1},}}", seq):
            if m.start() and m.end() < len(seq):
                expected.add((chrom, a + m.start() - 1, a + m.end() - 1, m[0][0]))
    keys = ["chromosome", "start", "end", "nucleotide"]
    require(
        expected == set(map(tuple, w[keys].values)) and len(expected) == len(w),
        "hg19 mismatch",
    )
    require(
        w.length.is_monotonic_decreasing and (w.end - w.start == w.length).all(),
        "length",
    )
    for data in [
        pd.read_csv("results/warmup/homopolymers.csv"),
        pd.read_excel("results/warmup/homopolymers.xlsx"),
    ]:
        pd.testing.assert_frame_equal(
            w[keys + ["length"]], data[keys + ["length"]], check_dtype=False
        )
    print(
        "Panel",
        len(w),
        w.amplicon_id.nunique(),
        w.length.value_counts().sort_index().to_dict(),
    )
    return w


def cohort(w):
    s = read("main/samples")
    keys = ["chrom", "start", "end", "base"]
    require(
        not s.duplicated(keys + ["sample"]).any()
        and len(s) == len(w) * s["sample"].nunique()
        and set(map(tuple, s[keys].drop_duplicates().values))
        == set(map(tuple, w[["chromosome", "start", "end", "nucleotide"]].values)),
        "grid",
    )
    require((s.depth == s.forward_depth + s.reverse_depth).all(), "strand counts")
    print(
        "Grid",
        len(s),
        "zero",
        sum(s.depth == 0),
        "1–29",
        sum(s.depth.between(1, 29)),
        ">=30",
        sum(s.depth >= 30),
        "Q20 >=30",
        sum(s.q20_depth >= 30),
    )
    v = read("main/classification")
    naive = (v.depth >= 30) & (v.alt_count >= 5) & (v.vaf >= 0.05)
    b1 = naive & ((v.vaf <= 0.70) | (v.vaf >= 0.85))
    calls = v.final_class.isin(["somatic", "germline", "somatic_like", "germline_like"])
    print(
        "VAF only / B1 / final / intersection",
        naive.sum(),
        b1.sum(),
        calls.sum(),
        (calls & b1).sum(),
        v.final_class.value_counts().to_dict(),
    )


def evaluate():
    t = read("final/locus_master").dropna(subset=["noise_tumor"]).copy()
    t.index = t.chrom + "_" + t.start.astype(str) + "_" + t.base + t.length.astype(str)
    y = t.noise_tumor.ge(0.05)
    print(pd.crosstab(t.length.le(5), y))
    log = read("ml_v2/experiment_log").set_index("exp_id")
    report = []
    for p in sorted(Path("results/ml_v2/oof").glob("*.tsv")):
        scores = pd.read_csv(p, sep="\t").set_index("hp_id_ml").score
        require(scores.index.is_unique and set(scores.index) == set(t.index), p.name)
        row = {"exp_id": p.stem}
        for group, mask in [("all", t.length >= min_hp_length()), ("short", t.length <= 5)]:
            target = y[mask]
            score = scores.loc[target.index]
            cutoff = score.nlargest(20).min()
            tied = score == cutoff
            row[group + "_ap"] = average_precision_score(target, score)
            row[group + "_hits20"] = (
                target[score > cutoff].sum()
                + (20 - (score > cutoff).sum()) * target[tied].mean()
            )
        report.append(row)
    out = pd.DataFrame(report).set_index("exp_id")
    print(out.loc[out.index.str.startswith(("E02", "E61", "E82"))])
    print("OOF / logged", len(out), len(log))
    require(
        log.index.is_unique and set(out.index) == set(log.index), "experiment coverage"
    )
    errors = (out - log.loc[out.index, out.columns]).abs()
    for col in errors:
        require(errors[col].le(0.005 if "hits" in col else 0.00005).all(), col)
    out.to_csv("results/final/oof_check.tsv", sep="\t")


if __name__ == "__main__":
    cohort(panel())
    evaluate()
