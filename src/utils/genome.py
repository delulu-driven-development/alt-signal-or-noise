"""Робота з референсом hg19 і перерахунок координат.

Усередині проєкту координати 0-based, напіввідкриті `[start, end)` (як у BED).
VCF, gnomAD і dbSNP рахують з 1 — перерахунок лише через функції нижче.
"""

from pathlib import Path

from pyfaidx import Fasta


class Reference:
    """Тонка обгортка над pyfaidx: повертає послідовність у верхньому регістрі.

    При першому відкритті pyfaidx створює індекс `<fasta>.fai` поряд із файлом
    (для повного hg19 це займає ~1 хв).
    """

    def __init__(self, path: str | Path):
        self._fa = Fasta(str(path), as_raw=True, sequence_always_upper=True)

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """Послідовність `[start, end)` у 0-based координатах; межі обрізаються по хромосомі."""
        start = max(0, start)
        end = min(len(self._fa[chrom]), end)
        return self._fa[chrom][start:end]

    def chrom_length(self, chrom: str) -> int:
        return len(self._fa[chrom])


def bed_to_vcf_pos(start: int) -> int:
    """0-based start (BED) -> 1-based POS (VCF)."""
    return start + 1


def vcf_to_bed_start(pos: int) -> int:
    """1-based POS (VCF) -> 0-based start (BED)."""
    return pos - 1


def locus_str(chrom: str, start: int, end: int) -> str:
    """Людиночитний 1-based локус для IGV/UCSC: `chr7:140453132-140453134`."""
    return f"{chrom}:{start + 1}-{end}"
