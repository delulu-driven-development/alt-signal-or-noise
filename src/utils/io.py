"""Спільне читання/запис таблиць і конфігу, щоб схема колонок була однаковою в усіх скриптах."""

from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = ROOT / "config" / "config.yaml"

HP_CATALOG_COLUMNS = [
    "hp_id",
    "chrom",
    "start",  # 0-based, включно
    "end",  # 0-based, не включно
    "locus",  # 1-based для IGV
    "base",
    "length",
    "gene",
    "amplicon_id",
    "dist_to_edge",
    "in_primer",
    "hotspot_ids",
]


def load_config(path: str | Path = DEFAULT_CONFIG) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


def resolve(path: str | Path) -> Path:
    """Шлях з конфігу відносно кореня репозиторію."""
    p = Path(path)
    return p if p.is_absolute() else ROOT / p


def _bed_header_lines(path: str | Path) -> int:
    """Кількість службових рядків (`track`, `browser`, `#`) на початку BED."""
    n = 0
    with open(path) as f:
        for line in f:
            if not line.startswith(("track", "browser", "#")):
                break
            n += 1
    return n


def read_panel_bed(path: str | Path) -> pd.DataFrame:
    """BED ампліконів: chrom, start, end, amplicon_id, info (Pool=..., SUBMITTED_REGION=...)."""
    df = pd.read_csv(
        path,
        sep="\t",
        skiprows=_bed_header_lines(path),
        header=None,
        usecols=[0, 1, 2, 3, 5],
        names=["chrom", "start", "end", "amplicon_id", "info"],
        dtype={"chrom": str, "start": int, "end": int, "amplicon_id": str, "info": str},
    )
    return df


def read_hotspots_bed(path: str | Path) -> pd.DataFrame:
    """BED hotspot-ів CHPv2: chrom, start, end, hotspot_id, info (REF/OBS/ANCHOR), region, gene."""
    df = pd.read_csv(
        path,
        sep="\t",
        skiprows=_bed_header_lines(path),
        header=None,
        names=["chrom", "start", "end", "hotspot_id", "info", "region"],
        dtype={"chrom": str, "start": int, "end": int, "hotspot_id": str, "info": str, "region": str},
        skip_blank_lines=True,
    )
    # CHP2_BRAF_2 -> BRAF
    df["gene"] = df["region"].str.replace(r"^CHP2_", "", regex=True).str.replace(r"_\d+$", "", regex=True)
    return df


def write_tsv(df: pd.DataFrame, path: str | Path, columns: list[str] | None = None) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if columns is not None:
        df = df[columns]
    df.to_csv(path, sep="\t", index=False)


def read_hp_catalog(path: str | Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype={"chrom": str, "hotspot_ids": str}, keep_default_na=False)
