"""F4 · Розминка: каталог гомополімерів панелі.

Читає BED ампліконів і hg19, знаходить усі серії з >= `min_length` однакових
нуклеотидів, що перекривають амплікон, і пише таблицю, відсортовану за довжиною.

    uv run python -m src.homopolymers.find_hp

Нюанси:
- Серія на краю амплікона не обрізається межею BED: послідовність береться з
  запасом `edge_pad` баз, тож довжина завжди відповідає референсу.
- Гомополімери ближче за `primer_zone_bp` до краю амплікона (або ті, що виходять
  за його межі) позначаються `in_primer=True` — їх довжину в ридах міряти ненадійно.
- Ген береться з hotspot-BED (CHP2_<GENE>_<n>), що перекриває амплікон.
- `hotspot_ids` — відомі COSMIC/dbSNP варіанти з hotspot-BED, що зачіпають гомополімер.
"""

import argparse
import re
import sys
from dataclasses import dataclass

import pandas as pd

from src.utils.genome import Reference, locus_str
from src.utils.io import (
    HP_CATALOG_COLUMNS,
    load_config,
    read_hotspots_bed,
    read_panel_bed,
    resolve,
    write_tsv,
)


@dataclass(frozen=True)
class Run:
    start: int  # 0-based у межах переданої послідовності
    end: int
    base: str

    @property
    def length(self) -> int:
        return self.end - self.start


def find_runs(seq: str, min_length: int = 4) -> list[Run]:
    """Усі максимальні серії однакових A/C/G/T довжиною >= min_length. N ігнорується."""
    if min_length < 2:
        raise ValueError("min_length must be >= 2")
    pattern = re.compile(rf"([ACGT])\1{{{min_length - 1},}}")
    return [Run(m.start(), m.end(), m.group(1)) for m in pattern.finditer(seq.upper())]


def amplicon_genes(panel: pd.DataFrame, hotspots: pd.DataFrame) -> dict[str, str]:
    """amplicon_id -> ген за перекриттям з hotspot-регіонами."""
    genes = {}
    for amp in panel.itertuples():
        hits = hotspots[(hotspots.chrom == amp.chrom) & (hotspots.start < amp.end) & (hotspots.end > amp.start)]
        names = sorted(set(hits.gene))
        genes[amp.amplicon_id] = ",".join(names) if names else "."
    return genes


def overlapping_hotspots(hotspots: pd.DataFrame, chrom: str, start: int, end: int) -> str:
    """ID hotspot-ів, що зачіпають [start, end).

    Інсерції в BED мають start == end (точка між базами); вони враховуються, якщо
    точка лежить усередині серії або прямо на її краю — це і є подовження серії.
    """
    hs = hotspots[hotspots.chrom == chrom]
    is_ins = hs.start == hs.end
    overlap = (hs.start < end) & (hs.end > start)
    ins_hit = is_ins & (hs.start >= start) & (hs.start <= end)
    hit = hs[overlap | ins_hit]
    ids = list(dict.fromkeys(hit.hotspot_id))
    return ",".join(ids) if ids else "."


def build_catalog(
    panel: pd.DataFrame,
    hotspots: pd.DataFrame,
    ref: Reference,
    min_length: int = 4,
    edge_pad: int = 30,
    primer_zone_bp: int = 5,
) -> pd.DataFrame:
    genes = amplicon_genes(panel, hotspots)
    rows = {}
    for amp in panel.itertuples():
        win_start = max(0, amp.start - edge_pad)
        seq = ref.fetch(amp.chrom, win_start, amp.end + edge_pad)
        for run in find_runs(seq, min_length):
            start, end = win_start + run.start, win_start + run.end
            if end <= amp.start or start >= amp.end:
                continue  # серія повністю в запасі, не в амплікoні
            dist = min(start - amp.start, amp.end - end)  # < 0, якщо виходить за межі
            key = (amp.chrom, start, end)
            prev = rows.get(key)
            # Якщо ампліконі перекриваються, лишаємо той, де гомополімер далі від краю.
            if prev is not None and prev["dist_to_edge"] >= dist:
                continue
            gene = genes[amp.amplicon_id]
            rows[key] = {
                "hp_id": f"{gene}_{amp.chrom}_{start}_{run.base}{run.length}",
                "chrom": amp.chrom,
                "start": start,
                "end": end,
                "locus": locus_str(amp.chrom, start, end),
                "base": run.base,
                "length": run.length,
                "gene": gene,
                "amplicon_id": amp.amplicon_id,
                "dist_to_edge": dist,
                "in_primer": dist < primer_zone_bp,
            }

    df = pd.DataFrame(list(rows.values()), columns=[c for c in HP_CATALOG_COLUMNS if c != "hotspot_ids"])
    df["hotspot_ids"] = [overlapping_hotspots(hotspots, r.chrom, r.start, r.end) for r in df.itertuples()]
    df["_chrom_order"] = df.chrom.map(_chrom_order)
    df = df.sort_values(["length", "_chrom_order", "start"], ascending=[False, True, True])
    return df.drop(columns="_chrom_order").reset_index(drop=True)


def _chrom_order(chrom: str) -> int:
    c = chrom.removeprefix("chr")
    return int(c) if c.isdigit() else {"X": 23, "Y": 24, "M": 25, "MT": 25}.get(c, 99)


def write_bed(df: pd.DataFrame, path) -> None:
    """BED6 для IGV/bedtools: name = hp_id, score = довжина."""
    bed = df.sort_values(["chrom", "start"], key=lambda s: s.map(_chrom_order) if s.name == "chrom" else s)
    with open(path, "w") as f:
        f.write('track name="homopolymers" description="Homopolymers >=4 in 210-amplicon panel"\n')
        f.writelines(f"{r.chrom}\t{r.start}\t{r.end}\t{r.hp_id}\t{r.length}\t.\n" for r in bed.itertuples())


def summarize(df: pd.DataFrame, n_amplicons: int) -> str:
    lines = [
        (
            f"Гомополімерів: {len(df)} у {df.amplicon_id.nunique()}/{n_amplicons} ампліконах, "
            f"{df.gene.nunique()} генах; у зоні праймерів: {int(df.in_primer.sum())}; "
            f"з відомими hotspot-ами: {int((df.hotspot_ids != '.').sum())}"
        ),
        "За довжиною: " + ", ".join(f"{k}: {v}" for k, v in df.length.value_counts().sort_index().items()),
        "За нуклеотидом: " + ", ".join(f"{k}: {v}" for k, v in df.base.value_counts().sort_index().items()),
        "Топ-10 найдовших:",
        df.head(10)[["hp_id", "locus", "base", "length", "gene", "in_primer", "hotspot_ids"]].to_string(index=False),
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    cfg = load_config()
    paths, hp_cfg = cfg["paths"], cfg["homopolymers"]

    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bed", default=paths["panel_bed"], help="BED ампліконів")
    ap.add_argument("--hotspots", default=paths["hotspots_bed"], help="BED hotspot-ів (для генів)")
    ap.add_argument("--ref", default=paths["reference"], help="hg19 FASTA")
    ap.add_argument("-o", "--out", default=paths["hp_catalog"], help="вихідна TSV")
    ap.add_argument("--out-bed", default=paths["hp_catalog_bed"], help="вихідний BED")
    ap.add_argument("--min-length", type=int, default=hp_cfg["min_length"])
    args = ap.parse_args(argv)

    panel = read_panel_bed(resolve(args.bed))
    hotspots = read_hotspots_bed(resolve(args.hotspots))
    ref = Reference(resolve(args.ref))

    df = build_catalog(
        panel,
        hotspots,
        ref,
        min_length=args.min_length,
        edge_pad=hp_cfg["edge_pad"],
        primer_zone_bp=hp_cfg["primer_zone_bp"],
    )
    write_tsv(df, resolve(args.out), HP_CATALOG_COLUMNS)
    write_bed(df, resolve(args.out_bed))
    print(summarize(df, len(panel)), file=sys.stderr)
    print(f"\n-> {args.out}\n-> {args.out_bed}", file=sys.stderr)


if __name__ == "__main__":
    main()
