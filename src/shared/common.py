"""Shared by the main task scripts: config, paths, sample list, table schemas."""

import os
import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config" / "config.yaml"

# Bins of the homopolymer length change in a read relative to hg19.
# m2 = -2 and shorter, p2 = +2 and longer.
LENGTH_BINS = ["m2", "m1", "0", "p1", "p2"]
ALT_BINS = ["m2", "m1", "p1", "p2"]
BIN_DELTA = {"m2": -2, "m1": -1, "0": 0, "p1": 1, "p2": 2}


def load_config(path: Path = CONFIG) -> dict:
    with open(path) as f:
        cfg = yaml.safe_load(f)
    cfg["data_dir"] = os.environ.get("ALT_DATA_DIR", cfg["data_dir"])
    return cfg


def rel(path: str | Path) -> Path:
    p = Path(path)
    return p if p.is_absolute() else ROOT / p


def data_path(cfg: dict, key: str) -> Path:
    return rel(cfg["data_dir"]) / cfg["inputs"][key]


def out_dir(cfg: dict, key: str) -> Path:
    p = rel(cfg["outputs"][key])
    p.mkdir(parents=True, exist_ok=True)
    return p


@dataclass(frozen=True)
class Sample:
    sample: str  # B301, VP_4251
    group: str  # tumor / blood
    barcode: str  # IonXpress_001 (repeats across groups)
    fastq: Path

    def bam(self, cfg: dict) -> Path:
        return out_dir(cfg, "bam_dir") / f"{self.sample}.bam"


def parse_fastq_name(path: Path) -> tuple[str, str]:
    """IonXpress_001-VP_4251_HS_v2.fastq -> ("IonXpress_001", "VP_4251")."""
    stem = path.name.split(".")[0]
    barcode, _, name = stem.partition("-")
    name = re.sub(r"_HS_v\d+$", "", name)
    return barcode, name


def list_samples(cfg: dict) -> list[Sample]:
    samples = []
    for group, sub in cfg["inputs"]["fastq_groups"].items():
        for fq in sorted((rel(cfg["data_dir"]) / sub).glob("*.fastq*")):
            if fq.stat().st_size < 1024 and fq.read_text(errors="ignore").startswith("version https://git-lfs"):
                raise SystemExit(f"{fq} is a Git LFS pointer. Run `git lfs pull` or set DATA=data/raw.")
            barcode, name = parse_fastq_name(fq)
            samples.append(Sample(name, group, barcode, fq))
    names = [s.sample for s in samples]
    dup = {n for n in names if names.count(n) > 1}
    if dup:
        raise SystemExit(f"Duplicate sample names: {sorted(dup)}")
    return samples


def samples_table(cfg: dict) -> pd.DataFrame:
    return pd.DataFrame(
        [{"sample": s.sample, "group": s.group, "barcode": s.barcode, "fastq": str(s.fastq)} for s in list_samples(cfg)]
    )


def load_catalog(cfg: dict) -> pd.DataFrame:
    """Homopolymer catalogue from the warm-up; start/end is the full run in hg19, 0-based."""
    cat = pd.read_csv(rel(cfg["catalog"]), sep="\t")
    cat["set"] = "primary"
    if cfg["counting"].get("include_additional"):
        extra = pd.read_csv(rel(cfg["catalog_additional"]), sep="\t").drop(columns="reason")
        extra["set"] = "additional"
        cat = pd.concat([cat, extra], ignore_index=True)
    cat = cat.rename(columns={"chromosome": "chrom", "nucleotide": "base"})
    cat["hp_id"] = cat.gene + "_" + cat.chrom + "_" + cat.start.astype(str) + "_" + cat.base + cat.length.astype(str)
    return cat


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)
    print(f"-> {path.relative_to(ROOT)} ({len(df)} rows)")
