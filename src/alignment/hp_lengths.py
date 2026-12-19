"""F5 · Length of every homopolymer in every read of every sample.

    python -m src.alignment.hp_lengths

How it is measured (independent of where the aligner placed the indel):
1. Find the read position aligned to the last base before the homopolymer (ref start-1).
2. The `anchor_len` read bases ending there must match hg19 exactly (left anchor).
3. From the next base, count how many times in a row the homopolymer nucleotide occurs: this is length L.
4. The next `anchor_len` read bases must match hg19 right after the homopolymer (right anchor).
   If not (substitution, complex event), the read goes to `n_other`. If the read ends earlier, it is not counted.
5. Both anchors must be aligned (not soft-clipped), and the end of the run must match the position where
   the aligner placed the first base after the homopolymer; otherwise a substitution in the run masquerades
   as an indel -> `n_other`.

Output results/alignment/hp_metrics.tsv: one row per (sample, homopolymer):
depth = n_m2 + n_m1 + n_0 + n_p1 + n_p2 (reads with both anchors), also per strand (_fwd / _rev).
"""

import multiprocessing as mp
import time

import pandas as pd
import pysam

from src.shared.common import (
    LENGTH_BINS,
    data_path,
    list_samples,
    load_catalog,
    load_config,
    out_dir,
    write_tsv,
)

_MATCH_OPS = {0, 7, 8}  # M, =, X
_REF_OPS = {0, 2, 3, 7, 8}  # operators that advance the reference position
_QUERY_OPS = {0, 1, 4, 7, 8}  # operators that advance the read position


def query_pos_at(read: pysam.AlignedSegment, ref_pos: int) -> int | None:
    """Position in query_sequence aligned to ref_pos (M/=/X only; deletion or clip -> None)."""
    rpos, qpos = read.reference_start, 0
    for op, length in read.cigartuples:
        if op in _MATCH_OPS and rpos <= ref_pos < rpos + length:
            return qpos + (ref_pos - rpos)
        if op in _REF_OPS:
            rpos += length
            if rpos > ref_pos:
                return None
        if op in _QUERY_OPS:
            qpos += length
    return None


def measure_run(seq: str, q_left: int, base: str, left: str, right: str) -> int | None | str:
    """Length of the `base` run in the read after the left anchor ending at q_left.

    Returns the length, "other" (anchors did not match) or None (the read does not cover the right anchor).
    """
    a = len(left)
    if q_left - a + 1 < 0 or seq[q_left - a + 1 : q_left + 1] != left:
        return "other"
    i = q_left + 1
    n = len(seq)
    while i < n and seq[i] == base:
        i += 1
    if i + len(right) > n:
        return None
    if seq[i : i + len(right)] != right:
        return "other"
    return i - q_left - 1


def length_bin(delta: int) -> str:
    if delta <= -2:
        return "m2"
    if delta >= 2:
        return "p2"
    return {-1: "m1", 0: "0", 1: "p1"}[delta]


def observe_read(read: pysam.AlignedSegment, hp: dict, min_mapq: int) -> str | None:
    """Length-change bin ("m1", "0", ...), "other", or None if the read is not counted."""
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.mapping_quality < min_mapq:
        return None
    a = len(hp["left"])
    q = query_pos_at(read, hp["start"] - 1)
    q_right = query_pos_at(read, hp["end"])
    # Both anchors must be aligned to hg19, not lie in a soft-clip. Otherwise a read that
    # ends at the amplicon boundary (primer trimmed) "finds" the right anchor in its tail:
    # PIK3CA T6 at the edge gave 48% false deletions instead of 13%.
    if (q is None or q_right is None or query_pos_at(read, hp["start"] - a) is None
            or query_pos_at(read, hp["end"] + a - 1) is None):
        return None
    res = measure_run(read.query_sequence, q, hp["base"], hp["left"], hp["right"])
    if res is None or res == "other":
        return res
    # The end of the run in the read must match where the aligner placed the first base after
    # the homopolymer. Otherwise it is a substitution, not an indel (FGFR3 S249C: CCCC -> GCCC gives L=0
    # and a chance match of the right anchor "GC").
    if q_right != q + 1 + res:
        return "other"
    return length_bin(res - hp["length"])


def count_sample(args) -> pd.DataFrame:
    sample, bam_path, hps, min_mapq = args
    rows = []
    with pysam.AlignmentFile(str(bam_path)) as bam:
        for hp in hps:
            counts = {f"n_{b}_{s}": 0 for b in LENGTH_BINS + ["other"] for s in ("fwd", "rev")}
            anchor_pos = hp["start"] - 1
            for read in bam.fetch(hp["chrom"], anchor_pos, anchor_pos + 1):
                key = observe_read(read, hp, min_mapq)
                if key is not None:
                    counts[f"n_{key}_{'rev' if read.is_reverse else 'fwd'}"] += 1
            rows.append({"sample": sample.sample, "group": sample.group, "hp_id": hp["hp_id"], **counts})
    df = pd.DataFrame(rows)
    for b in LENGTH_BINS + ["other"]:
        df[f"n_{b}"] = df[f"n_{b}_fwd"] + df[f"n_{b}_rev"]
    df["depth"] = df[[f"n_{b}" for b in LENGTH_BINS]].sum(axis=1)
    df["depth_fwd"] = df[[f"n_{b}_fwd" for b in LENGTH_BINS]].sum(axis=1)
    df["depth_rev"] = df[[f"n_{b}_rev" for b in LENGTH_BINS]].sum(axis=1)
    return df


def main() -> None:
    cfg = load_config()
    anchor = cfg["counting"]["anchor_len"]
    cat = load_catalog(cfg)
    with pysam.FastaFile(str(data_path(cfg, "reference"))) as fa:
        hps = [
            {
                "hp_id": r.hp_id,
                "chrom": r.chrom,
                "start": int(r.start),
                "end": int(r.end),
                "base": r.base,
                "length": int(r.length),
                "left": fa.fetch(r.chrom, r.start - anchor, r.start).upper(),
                "right": fa.fetch(r.chrom, r.end, r.end + anchor).upper(),
            }
            for r in cat.itertuples()
        ]
    # Sanity check: the catalogue and the reference agree.
    with pysam.FastaFile(str(data_path(cfg, "reference"))) as fa:
        bad = [h["hp_id"] for h in hps if fa.fetch(h["chrom"], h["start"], h["end"]).upper() != h["base"] * h["length"]]
    if bad:
        raise SystemExit(f"Catalogue does not match hg19: {bad[:5]}")

    samples = [s for s in list_samples(cfg) if s.bam(cfg).exists()]
    print(f"Homopolymers: {len(hps)}, samples with BAM: {len(samples)}, anchor: {anchor} bp")
    t = time.time()
    jobs = [(s, s.bam(cfg), hps, cfg["counting"]["min_mapq"]) for s in samples]
    with mp.get_context("fork").Pool(cfg["align"]["workers"]) as pool:
        parts = pool.map(count_sample, jobs)
    df = pd.concat(parts, ignore_index=True)
    lead = ["sample", "group", "hp_id", "depth", *[f"n_{b}" for b in LENGTH_BINS], "n_other", "depth_fwd", "depth_rev"]
    df = df[lead + [c for c in df.columns if c not in lead]]
    print(f"Counted in {time.time() - t:.0f} s")
    write_tsv(df, out_dir(cfg, "main_dir") / "hp_metrics.tsv")


if __name__ == "__main__":
    main()
