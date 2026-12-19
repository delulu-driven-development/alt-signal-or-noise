"""F1 · FASTQ -> відсортований та проіндексований BAM (minimap2 через mappy, pysam).

    python src/align.py index      # один раз: індекс minimap2 для hg19 (~5 хв, ~8 ГБ RAM)
    python src/align.py map        # усі зразки; вже готові BAM пропускаються

Дублікати не позначаються: в ампліконному секвенуванні однакові риди — норма.
Ion Torrent вже обрізає адаптери та низьку якість, тому окремий trimming не робиться.
У BAM пишуться лише первинні вирівнювання; статистика по зразку — у <sample>.qc.tsv.
"""

import argparse
import multiprocessing as mp
import time
from pathlib import Path

import mappy
import pandas as pd
import pysam

from common import Sample, data_path, list_samples, load_config, out_dir, write_tsv

_ALIGNER: mappy.Aligner | None = None
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def index_path(cfg: dict) -> Path:
    ref = data_path(cfg, "reference")
    return ref.with_name(f"{ref.name}.{cfg['align']['preset']}.mmi")


def build_index(cfg: dict) -> Path:
    mmi = index_path(cfg)
    if mmi.exists():
        print(f"Індекс уже є: {mmi}")
        return mmi
    ref = data_path(cfg, "reference")
    t = time.time()
    print(f"Будую індекс minimap2 ({cfg['align']['preset']}) для {ref} ...", flush=True)
    aln = mappy.Aligner(
        str(ref), preset=cfg["align"]["preset"], n_threads=cfg["align"]["index_threads"], fn_idx_out=str(mmi)
    )
    if not aln:
        raise SystemExit("Не вдалося побудувати індекс")
    print(f"-> {mmi} ({time.time() - t:.0f} с)")
    return mmi


def bam_header(cfg: dict) -> pysam.AlignmentHeader:
    ref = data_path(cfg, "reference")
    fai = ref.with_name(ref.name + ".fai")
    sq = []
    with open(fai) as f:
        for line in f:
            name, length = line.split("\t")[:2]
            sq.append({"SN": name, "LN": int(length)})
    return pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": sq, "PG": [{"ID": "minimap2", "PN": "mappy", "VN": "2.31"}]}
    )


def to_segment(header, tid, name, seq, qual, hit) -> pysam.AlignedSegment:
    n = len(seq)
    a = pysam.AlignedSegment(header)
    a.query_name = name
    if hit.strand == 1:
        clip_l, clip_r = hit.q_st, n - hit.q_en
        a.flag = 0
    else:
        seq = seq.translate(_COMP)[::-1]
        qual = qual[::-1]
        clip_l, clip_r = n - hit.q_en, hit.q_st
        a.flag = 16
    cigar = [(op, length) for length, op in hit.cigar]
    if clip_l:
        cigar.insert(0, (4, clip_l))
    if clip_r:
        cigar.append((4, clip_r))
    a.query_sequence = seq
    a.query_qualities = pysam.qualitystring_to_array(qual)
    a.reference_id = tid[hit.ctg]
    a.reference_start = hit.r_st
    a.mapping_quality = hit.mapq
    a.cigartuples = cigar
    a.set_tag("NM", hit.NM)
    return a


def map_sample(args: tuple[Sample, dict]) -> dict:
    sample, cfg = args
    out = sample.bam(cfg)
    tmp = out.with_suffix(".unsorted.bam")
    header = bam_header(cfg)
    tid = {sq["SN"]: i for i, sq in enumerate(header.to_dict()["SQ"])}
    buf = mappy.ThreadBuffer()
    n = mapped = bases = 0
    t = time.time()
    with pysam.AlignmentFile(str(tmp), "wb", header=header) as bam:
        for name, seq, qual in mappy.fastx_read(str(sample.fastq), read_comment=False):
            n += 1
            bases += len(seq)
            for hit in _ALIGNER.map(seq, buf=buf):
                if hit.is_primary:
                    bam.write(to_segment(header, tid, name, seq, qual, hit))
                    mapped += 1
                    break
    pysam.sort("-o", str(out), "-@", "2", str(tmp))
    pysam.index(str(out))
    tmp.unlink()
    qc = {
        "sample": sample.sample,
        "group": sample.group,
        "barcode": sample.barcode,
        "reads": n,
        "mapped": mapped,
        "mapped_frac": round(mapped / n, 4) if n else 0,
        "mean_read_len": round(bases / n, 1) if n else 0,
    }
    pd.DataFrame([qc]).to_csv(out.with_suffix(".qc.tsv"), sep="\t", index=False)
    print(f"  {sample.sample:12s} {n:>8d} ридів, {qc['mapped_frac']:.1%} вирівняно, {time.time() - t:.0f} с", flush=True)
    return qc


def map_all(cfg: dict, only: list[str] | None) -> None:
    global _ALIGNER
    samples = [s for s in list_samples(cfg) if not only or s.sample in only]
    todo = [s for s in samples if not (s.bam(cfg).exists() and s.bam(cfg).with_suffix(".bam.bai").exists())]
    print(f"Зразків: {len(samples)}, до вирівнювання: {len(todo)}")
    if todo:
        mmi = index_path(cfg)
        if not mmi.exists():
            raise SystemExit("Немає індексу. Спершу: python src/align.py index")
        _ALIGNER = mappy.Aligner(str(mmi), preset=cfg["align"]["preset"])
        # fork: індекс (~8 ГБ) спільний для всіх процесів, без копіювання
        with mp.get_context("fork").Pool(cfg["align"]["workers"]) as pool:
            for _ in pool.imap_unordered(map_sample, [(s, cfg) for s in todo]):
                pass
    qc = pd.concat(
        [pd.read_csv(s.bam(cfg).with_suffix(".qc.tsv"), sep="\t") for s in samples if s.bam(cfg).exists()],
        ignore_index=True,
    )
    write_tsv(qc.sort_values(["group", "sample"]), out_dir(cfg, "main_dir") / "align_qc.tsv")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["index", "map"])
    ap.add_argument("--samples", nargs="*", help="лише ці зразки")
    args = ap.parse_args(argv)
    cfg = load_config()
    if args.step == "index":
        build_index(cfg)
    else:
        map_all(cfg, args.samples)


if __name__ == "__main__":
    main()
