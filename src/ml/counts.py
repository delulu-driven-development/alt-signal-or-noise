"""ML · Extended catalogue (runs ≥ homopolymers.min_length bp) and read lengths for it: more examples for the noise model.

    python -m src.ml.counts

The catalogue is built from the panel BED and hg19 with the same rules as the model features (features.py),
and lengths are measured with the same function as in the main task (hp_lengths.count_sample), so for runs
of the same minimum length the numbers match results/alignment/hp_metrics.tsv.

Outputs: results/ml/catalog_ml.tsv, results/alignment/hp_metrics_ml.tsv (per-sample data, private).
"""

import multiprocessing as mp
import time

import pandas as pd
import pysam

from src.alignment.coverage import read_panel
from src.alignment.hp_lengths import count_sample
from src.ml.features import BASES, panel_features
from src.shared.common import data_path, list_samples, load_config, out_dir, write_tsv


def ml_catalog(cfg: dict) -> pd.DataFrame:
    panel = read_panel(data_path(cfg, "panel_bed"))
    with pysam.FastaFile(str(data_path(cfg, "reference"))) as fa:
        cat = panel_features(panel, lambda c, s, e: fa.fetch(c, s, e), min_length=cfg["homopolymers"]["min_length"])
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
    print(f"Runs ≥ {cfg['homopolymers']['min_length']} bp: {len(hps)}, samples: {len(samples)}")
    t = time.time()
    jobs = [(s, s.bam(cfg), hps, cfg["counting"]["min_mapq"]) for s in samples]
    with mp.get_context("fork").Pool(cfg["align"]["workers"]) as pool:
        df = pd.concat(pool.map(count_sample, jobs), ignore_index=True)
    print(f"Counted in {time.time() - t:.0f} s")
    keep = ["sample", "group", "hp_id", "depth", "depth_fwd", "depth_rev", "n_0_fwd", "n_0_rev", "n_other"]
    write_tsv(df[keep], out_dir(cfg, "main_dir") / "hp_metrics_ml.tsv")  # per-sample data: private


if __name__ == "__main__":
    main()
