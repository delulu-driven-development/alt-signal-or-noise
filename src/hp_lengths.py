"""F5 · Довжина кожного гомополімера в кожному риді кожного зразка.

    python src/hp_lengths.py

Як міряється (не залежить від того, куди вирівнювач поставив індел):
1. Знаходимо позицію в риді, вирівняну на останню базу перед гомополімером (ref start-1).
2. `anchor_len` баз рида, що закінчуються там, мають точно збігатися з hg19 (лівий якір).
3. Від наступної бази рахуємо, скільки разів поспіль іде нуклеотид гомополімера — це довжина L.
4. Наступні `anchor_len` баз рида мають збігатися з hg19 одразу після гомополімера (правий якір).
   Якщо ні (заміна, складна подія) — рид іде в `n_other`. Якщо рид закінчився раніше — не рахується.
5. Обидва якорі мають бути вирівняні (не soft-clip), а кінець серії — збігатися з позицією, куди
   вирівнювач поставив першу базу після гомополімера; інакше заміна в серії маскується під індел
   -> `n_other`.

Вихід results/alignment/hp_metrics.tsv: один рядок на (зразок, гомополімер):
depth = n_m2 + n_m1 + n_0 + n_p1 + n_p2 (риди з обома якорями), окремо по ланцюгах (_fwd / _rev).
"""

import multiprocessing as mp
import time

import pandas as pd
import pysam

from common import LENGTH_BINS, data_path, list_samples, load_catalog, load_config, out_dir, write_tsv

_MATCH_OPS = {0, 7, 8}  # M, =, X
_REF_OPS = {0, 2, 3, 7, 8}  # оператори, що просувають позицію в референсі
_QUERY_OPS = {0, 1, 4, 7, 8}  # оператори, що просувають позицію в риді


def query_pos_at(read: pysam.AlignedSegment, ref_pos: int) -> int | None:
    """Позиція в query_sequence, вирівняна на ref_pos (лише M/=/X; делеція чи кліп -> None)."""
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
    """Довжина серії `base` у риді після лівого якоря, що закінчується на q_left.

    Повертає довжину, "other" (якорі не збіглися) або None (рид не покриває правий якір).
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
    """Бін зміни довжини ("m1", "0", ...), "other" або None, якщо рид не рахується."""
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.mapping_quality < min_mapq:
        return None
    a = len(hp["left"])
    q = query_pos_at(read, hp["start"] - 1)
    q_right = query_pos_at(read, hp["end"])
    # Обидва якорі мають бути вирівняні на hg19, а не лежати в soft-clip. Інакше рид, що
    # закінчується на межі амплікона (праймер обрізано), «знаходить» правий якір у хвості:
    # PIK3CA T6 на краю давав 48% хибних делецій замість 13%.
    if (q is None or q_right is None or query_pos_at(read, hp["start"] - a) is None
            or query_pos_at(read, hp["end"] + a - 1) is None):
        return None
    res = measure_run(read.query_sequence, q, hp["base"], hp["left"], hp["right"])
    if res is None or res == "other":
        return res
    # Кінець серії в риді має збігатися з тим, куди вирівнювач поставив першу базу після
    # гомополімера. Інакше це заміна, а не індел (FGFR3 S249C: CCCC -> GCCC дає L=0
    # і випадковий збіг правого якоря "GC").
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
    # Санітарна перевірка: каталог і референс узгоджені.
    with pysam.FastaFile(str(data_path(cfg, "reference"))) as fa:
        bad = [h["hp_id"] for h in hps if fa.fetch(h["chrom"], h["start"], h["end"]).upper() != h["base"] * h["length"]]
    if bad:
        raise SystemExit(f"Каталог не збігається з hg19: {bad[:5]}")

    samples = [s for s in list_samples(cfg) if s.bam(cfg).exists()]
    print(f"Гомополімерів: {len(hps)}, зразків з BAM: {len(samples)}, якір: {anchor} bp")
    t = time.time()
    jobs = [(s, s.bam(cfg), hps, cfg["counting"]["min_mapq"]) for s in samples]
    with mp.get_context("fork").Pool(cfg["align"]["workers"]) as pool:
        parts = pool.map(count_sample, jobs)
    df = pd.concat(parts, ignore_index=True)
    lead = ["sample", "group", "hp_id", "depth", *[f"n_{b}" for b in LENGTH_BINS], "n_other", "depth_fwd", "depth_rev"]
    df = df[lead + [c for c in df.columns if c not in lead]]
    print(f"Підраховано за {time.time() - t:.0f} с")
    write_tsv(df, out_dir(cfg, "main_dir") / "hp_metrics.tsv")


if __name__ == "__main__":
    main()
