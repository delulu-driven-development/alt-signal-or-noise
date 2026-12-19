"""ML · Розширений каталог (серії ≥ 3 bp) і довжини в ридах для нього — більше прикладів для моделі шуму.

    python src/ml_counts.py

Каталог будується з BED панелі та hg19 тими ж правилами, що й ознаки моделі (ml_features), а
вимірювання довжини — тією ж функцією, що й main task (hp_lengths.count_sample), тому для серій
≥ 3 bp числа збігаються з results/alignment/hp_metrics.tsv.

Виходи: results/ml/catalog_ml.tsv, results/alignment/hp_metrics_ml.tsv (дані по зразках, приватно).
"""

import multiprocessing as mp
import time

import pandas as pd
import pysam

from common import data_path, list_samples, load_config, out_dir, write_tsv
from coverage import read_panel
from hp_lengths import count_sample
from ml_features import BASES, panel_features

MIN_LENGTH = 3


def ml_catalog(cfg: dict) -> pd.DataFrame:
    panel = read_panel(data_path(cfg, "panel_bed"))
    with pysam.FastaFile(str(data_path(cfg, "reference"))) as fa:
        cat = panel_features(panel, lambda c, s, e: fa.fetch(c, s, e), min_length=MIN_LENGTH)
    cat["base_letter"] = cat.base.map(lambda i: BASES[i])
    cat["hp_id"] = cat.chrom + "_" + cat.start.astype(str) + "_" + cat.base_letter + cat.length.astype(str)
    return cat[["hp_id", "chrom", "start", "end", "base_letter", "length", "amplicon_id"]].rename(
        columns={"base_letter": "base"})


def main() -> None:
    cfg = load_config()
    ml_dir = out_dir(cfg, "main_dir").parent / "ml"
    ml_dir.mkdir(parents=True, exist_ok=True)
    cat = ml_catalog(cfg)
    write_tsv(cat, ml_dir / "catalog_ml.tsv")

    anchor = cfg["counting"]["anchor_len"]
    with pysam.FastaFile(str(data_path(cfg, "reference"))) as fa:
        hps = [{"hp_id": r.hp_id, "chrom": r.chrom, "start": int(r.start), "end": int(r.end), "base": r.base,
                "length": int(r.length), "left": fa.fetch(r.chrom, r.start - anchor, r.start).upper(),
                "right": fa.fetch(r.chrom, r.end, r.end + anchor).upper()} for r in cat.itertuples()]
    samples = [s for s in list_samples(cfg) if s.bam(cfg).exists()]
    print(f"Серій ≥ {MIN_LENGTH} bp: {len(hps)}, зразків: {len(samples)}")
    t = time.time()
    jobs = [(s, s.bam(cfg), hps, cfg["counting"]["min_mapq"]) for s in samples]
    with mp.get_context("fork").Pool(cfg["align"]["workers"]) as pool:
        df = pd.concat(pool.map(count_sample, jobs), ignore_index=True)
    print(f"Підраховано за {time.time() - t:.0f} с")
    keep = ["sample", "group", "hp_id", "depth", "depth_fwd", "depth_rev", "n_0_fwd", "n_0_rev", "n_other"]
    write_tsv(df[keep], out_dir(cfg, "main_dir") / "hp_metrics_ml.tsv")  # дані по зразках — приватно


if __name__ == "__main__":
    main()
