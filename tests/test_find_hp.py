import pandas as pd
import pytest

from src.homopolymers.find_hp import Run, build_catalog, find_runs, overlapping_hotspots


class FakeReference:
    """Референс у пам'яті з тим самим інтерфейсом, що й src.utils.genome.Reference."""

    def __init__(self, seqs: dict[str, str]):
        self.seqs = seqs

    def fetch(self, chrom: str, start: int, end: int) -> str:
        return self.seqs[chrom][max(0, start) : end]


def test_find_runs_basic():
    #          0123456789012345678
    seq = "CAAAAGTTTCCCCCGNNNN"
    assert find_runs(seq, 4) == [Run(1, 5, "A"), Run(9, 14, "C")]


def test_find_runs_threshold_and_case():
    assert find_runs("acgtttacg", 4) == []
    assert find_runs("acgtttacg", 3) == [Run(3, 6, "T")]
    assert find_runs("ggggaaaa", 4) == [Run(0, 4, "G"), Run(4, 8, "A")]


def test_find_runs_ignores_n():
    assert find_runs("NNNNNNNN", 4) == []


def test_find_runs_rejects_bad_min_length():
    with pytest.raises(ValueError):
        find_runs("AAAA", 1)


def _panel(rows):
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "amplicon_id", "info"])


def _hotspots(rows):
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "hotspot_id", "info", "region", "gene"])


def test_build_catalog_full_length_at_edge_and_primer_flag():
    #           0         1         2         3
    #           0123456789012345678901234567890123456789
    chr1 = "GCGCTTTTTTGCAGCAGCAAAAGCGCGCGGGGGGGCGC"
    # Амплікон [7, 32): T-серія 4..10 обрізана лівою межею, G-серія 28..35 — правою.
    panel = _panel([("chr1", 7, 32, "AMP1", "Pool=1")])
    hotspots = _hotspots([("chr1", 18, 22, "COSM1", "REF=AAAA;OBS=AAA", "CHP2_GENE_1", "GENE")])
    df = build_catalog(panel, hotspots, FakeReference({"chr1": chr1}), min_length=4, edge_pad=10, primer_zone_bp=2)

    by_base = {r.base: r for r in df.itertuples()}
    assert set(by_base) == {"T", "A", "G"}

    t = by_base["T"]
    assert (t.start, t.end, t.length) == (4, 10, 6)  # повна довжина, не обрізана BED
    assert t.dist_to_edge < 0 and t.in_primer

    a = by_base["A"]
    assert (a.start, a.end, a.length) == (18, 22, 4)
    assert a.dist_to_edge == 10 and not a.in_primer
    assert a.hotspot_ids == "COSM1"
    assert a.gene == "GENE" and a.amplicon_id == "AMP1"
    assert a.locus == "chr1:19-22"

    g = by_base["G"]
    assert g.length == 7 and g.in_primer

    # Сортування за довжиною (спадання).
    assert list(df.length) == [7, 6, 4]


def test_runs_outside_amplicon_are_dropped():
    chr1 = "AAAAAAGCGCGCGCGCGCGCTTTTT"
    panel = _panel([("chr1", 8, 16, "AMP1", "Pool=1")])
    df = build_catalog(panel, _hotspots([]), FakeReference({"chr1": chr1}), edge_pad=10)
    assert df.empty


def test_overlapping_amplicons_deduplicated():
    chr1 = "GCGCGCGCGCAAAAAGCGCGCGCGCGC"
    panel = _panel([("chr1", 0, 16, "AMP1", "."), ("chr1", 8, 27, "AMP2", ".")])
    df = build_catalog(panel, _hotspots([]), FakeReference({"chr1": chr1}), edge_pad=0, primer_zone_bp=3)
    assert len(df) == 1
    # Лишається амплікон, де гомополімер далі від краю: AMP1 -> 1, AMP2 -> 2.
    assert df.iloc[0].amplicon_id == "AMP2"


def test_insertion_hotspot_at_run_end():
    hs = _hotspots(
        [
            ("chr1", 22, 22, "INS_END", "REF=;OBS=A", "CHP2_G_1", "G"),
            ("chr1", 30, 30, "INS_FAR", "REF=;OBS=A", "CHP2_G_1", "G"),
        ]
    )
    assert overlapping_hotspots(hs, "chr1", 18, 22) == "INS_END"
