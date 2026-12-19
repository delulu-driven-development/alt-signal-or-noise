"""Biological Consequence Annotation Layer: hand-checkable cases on a synthetic genome."""

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.bio.consequence import Transcript, consequence, locate, revcomp, translate  # noqa: E402

UTR5, UTR3 = "CCGCT", "CGCCG"
# M  A  K  K  L  D  C  *        run AAAAA starts at the first base of codon 3
CDS_K = "ATG" "GCC" "AAA" "AAG" "CTG" "GAC" "TGC" "TGA"
# M  V  L  A  K  *              run TTTT starts at the second base of codon 2
CDS_T = "ATG" "GTT" "TTA" "GCC" "AAA" "TGA"


def plus(cds, utr5=UTR5, utr3=UTR3):
    """Single-exon + strand transcript on chrT = utr5 + cds + utr3."""
    g = utr5 + cds + utr3
    tx = Transcript("T1", "G1", "GENE", "protein_coding", "chrT", 1, [(1, len(g))],
                    coding=(len(utr5) + 1, len(utr5) + len(cds))).build(lambda c, s, e: g[s - 1:e])
    return g, tx


def minus(cds, utr5=UTR5, utr3=UTR3):
    """The same transcript written on the - strand of the genome."""
    g = revcomp(utr5 + cds + utr3)
    tx = Transcript("T2", "G1", "GENE", "protein_coding", "chrT", -1, [(1, len(g))],
                    coding=(len(utr3) + 1, len(utr3) + len(cds))).build(lambda c, s, e: g[s - 1:e])
    return g, tx


def run_at(g, base, length):
    i = g.index(base * length) + 1
    return i, i + length - 1


def cons(tx, g, base, length, delta):
    g1, g2 = run_at(g, base, length)
    loc = locate(tx, g1, g2)
    return loc, consequence(tx, loc, base, length, delta)


# ------------------------------------------------------------------------------ CDS
def test_reference_protein_and_frame():
    g, tx = plus(CDS_K)
    assert tx.coding_ok and translate(tx.cds)[0] == "MAKKLDC"
    loc, c = cons(tx, g, "A", 5, 0)
    assert loc.context == "cds" and c["consequence_type"] == "no_change"


@pytest.mark.parametrize("delta,expected", [
    (-1, "frameshift_variant"), (1, "frameshift_variant"),
    (-2, "frameshift_variant"), (2, "frameshift_variant"),
    (-3, "inframe_deletion"), (3, "inframe_insertion"),
])
def test_indel_sizes_1_2_3(delta, expected):
    g, tx = plus(CDS_K)
    _, c = cons(tx, g, "A", 5, delta)
    assert c["consequence_type"] == expected
    assert c["is_frameshift"] == (delta % 3 != 0)
    assert c["reading_frame"] == 0 and c["cds_position"] == "7-11" and c["protein_position"] == "3-4"


def test_inframe_changes_one_lysine():
    g, tx = plus(CDS_K)
    assert cons(tx, g, "A", 5, -3)[1]["alt_protein_length"] == 6     # MAKLDC
    assert cons(tx, g, "A", 5, 3)[1]["alt_protein_length"] == 8      # MAKKKLDC
    assert not cons(tx, g, "A", 5, 3)[1]["premature_stop"]


def test_run_off_codon_boundary_and_premature_stop():
    g, tx = plus(CDS_T)
    _, c = cons(tx, g, "T", 4, -1)                 # ATG GTT TAG -> M V *
    assert c["reading_frame"] == 1
    assert c["is_frameshift"] and c["premature_stop"]
    assert c["new_stop_aa_position"] == 3 and c["aa_to_ref_stop"] == 3
    # in-frame: ATG GAG AGA TGG GGA GCC TGA (M E R W G A *); losing GGG -> ATG GAG AGA TGA
    g, tx = plus("ATGGAGAGATGGGGAGCCTGA")
    _, c = cons(tx, g, "G", 4, -3)
    assert c["consequence_type"].split(",") == ["stop_gained", "inframe_deletion"]
    assert c["premature_stop"] and c["new_stop_aa_position"] == 4


def test_frameshift_without_stop_in_transcript():
    g, tx = plus(CDS_K)
    _, c = cons(tx, g, "A", 5, -1)
    assert c["no_stop_in_transcript"] and not c["premature_stop"]


@pytest.mark.parametrize("delta", [-3, -2, -1, 1, 2, 3])
def test_minus_strand_matches_plus_strand(delta):
    gp, tp = plus(CDS_K)
    gm, tm = minus(CDS_K)
    assert tm.coding_ok and translate(tm.cds)[0] == "MAKKLDC"
    cp = cons(tp, gp, "A", 5, delta)[1]
    cm = cons(tm, gm, "T", 5, delta)[1]          # genomic base is the complement
    for k in ("consequence_type", "reading_frame", "cds_position", "protein_position",
              "reference_codon", "alternative_codon", "alt_protein_length"):
        assert cp[k] == cm[k], k


def test_codon_split_by_an_intron():
    # exon 1 ends after "AT": the start codon itself is split by the intron
    intron = "GTAAGCTTCGCAG"
    e1 = UTR5 + CDS_K[:2]
    g = e1 + intron + CDS_K[2:] + UTR3
    s2 = len(e1) + len(intron) + 1
    tx = Transcript("T3", "G1", "GENE", "protein_coding", "chrT", 1, [(1, len(e1)), (s2, len(g))],
                    coding=(len(UTR5) + 1, len(g) - len(UTR3))).build(lambda c, s, e: g[s - 1:e])
    assert tx.cds == CDS_K and translate(tx.cds)[0] == "MAKKLDC"    # intron never translated
    _, single = plus(CDS_K)
    gs, _ = plus(CDS_K)
    for d in (-1, 1, -3):
        a = cons(tx, g, "A", 5, d)[1]
        b = cons(single, gs, "A", 5, d)[1]
        assert a["consequence_type"] == b["consequence_type"]
        assert a["alternative_codon"] == b["alternative_codon"]


# -------------------------------------------------------------------- non-coding etc.
def test_utr_and_noncoding_and_multiple_transcripts():
    utr3 = "CGCGTTTTTCGCG"
    g, coding_tx = plus(CDS_K, utr3=utr3)
    loc, c = cons(coding_tx, g, "T", 5, -1)
    assert loc.context == "3utr" and c["consequence_type"] == "3_prime_UTR_variant"
    nc = Transcript("T4", "G1", "GENE", "lncRNA", "chrT", 1, [(1, len(g))]).build(lambda c, s, e: g[s - 1:e])
    loc2, c2 = cons(nc, g, "T", 5, -1)
    assert c2["consequence_type"] == "non_coding_transcript_exon_variant"
    assert c["consequence_type"] != c2["consequence_type"]       # same run, two transcripts


def test_intron_splice_region_and_boundary_crossing():
    exon1, exon2 = UTR5 + "ATGGCC", "GACTGCTGA" + UTR3
    intron = "GTAAGCGCATTTTTGCGCCTCGCAG"        # TTTTT deep in the intron
    g = exon1 + intron + exon2
    s2 = len(exon1) + len(intron) + 1
    mk = lambda: Transcript("T5", "G1", "GENE", "protein_coding", "chrT", 1,  # noqa: E731
                            [(1, len(exon1)), (s2, len(g))],
                            coding=(len(UTR5) + 1, len(g) - len(UTR3))).build(lambda c, s, e: g[s - 1:e])
    tx = mk()
    loc, c = cons(tx, g, "T", 5, 1)
    assert loc.context == "intron" and c["consequence_type"] == "intron_variant"
    # a run that starts in the exon and ends in the intron: no simplified protein call
    g1 = len(exon1) - 1
    loc = locate(tx, g1, g1 + 3)
    assert loc.status == "crosses_exon_boundary"
    assert consequence(tx, loc, "C", 4, -1)["consequence_type"] != "frameshift_variant"
    # run 3-8 bases into the intron -> splice region
    loc = locate(tx, len(exon1) + 4, len(exon1) + 5)
    assert "splice_region_variant" in loc.terms


def test_incompatible_coordinates_are_not_interpreted():
    g = UTR5 + CDS_K + UTR3
    tx = Transcript("T6", "G1", "GENE", "protein_coding", "chrT", 1, [(1, len(g))],
                    coding=(len(UTR5) + 1, len(g) + 50)).build(lambda c, s, e: g[s - 1:e])
    assert "coding bounds not in exons" in tx.cds_problems
    g1, g2 = run_at(g, "A", 5)
    loc = locate(tx, g1, g2)
    assert consequence(tx, loc, "A", 5, -1)["consequence_type"] == "not_determined"


def test_incomplete_cds_is_flagged():
    g, tx = plus("GCC" + CDS_K[3:])             # no ATG: 5'-incomplete model
    assert "no ATG at CDS start" in tx.cds_problems
    loc, c = cons(tx, g, "A", 5, -1)
    assert loc.status == "incomplete_cds" and c["consequence_type"] == "not_determined"


# ---------------------------------------------- end to end: offline, no annotation, mismatch
def _write_project(tmp, enabled=True):
    g = "GGATC" * 6 + UTR5 + CDS_K + UTR3 + "GGATC" * 6 + "CAGTCAGT" * 4
    (tmp / "ref.fa").write_text(">chrT\n" + g + "\n")
    s = 30 + len(UTR5)                                       # CDS start, 0-based
    run0 = g.index("AAAAA")
    regions = pd.DataFrame([
        dict(chrom="chrT", start=run0, end=run0 + 5, gene="GENE", base="A", length=5,
             panel_set="primary", ambiguous9=False),
        dict(chrom="chrT", start=len(g) - 20, end=len(g) - 16, gene="GENE", base="A", length=4,
             panel_set="primary", ambiguous9=False),         # intergenic AND not an A run in FASTA
    ])
    regions.to_csv(tmp / "regions.tsv", sep="\t", index=False)
    alleles = pd.DataFrame([
        dict(chrom="chrT", start=run0, delta=-1, pooled_vaf=0.05, alt_reads=50, total_depth=1000,
             top_call="noise", top_call_confidence="High"),
        dict(chrom="chrT", start=run0, delta=1, pooled_vaf=0.01, alt_reads=10, total_depth=1000,
             top_call="noise", top_call_confidence="High"),
    ])
    alleles.to_csv(tmp / "alleles.tsv", sep="\t", index=False)
    key1 = f"chrT:{run0 + 1}-{run0 + 5}"
    key2 = f"chrT:{len(g) - 19}-{len(g) - 16}"
    tx = {"Parent": "G1", "biotype": "protein_coding", "seq_region_name": "T", "strand": 1,
          "is_canonical": 1, "Exon": [{"start": 31, "end": 30 + len(UTR5 + CDS_K + UTR3)}],
          "Translation": {"id": "P1", "start": s + 1, "end": s + len(CDS_K)}}
    cache = {"info": {"data_release": [0], "assembly_name": "TEST", "assembly_accession": "x",
                      "genebuild_last_geneset_update": "test"},
             "overlap": {key1: [{"id": "T1"}], key2: []},
             "lookup": {"T1": tx, "G1": {"display_name": "GENE"}},
             "cds": {"T1": CDS_K}, "protein": {"P1": "MAKKLDC"}, "vep": {}}
    (tmp / "cache.json").write_text(json.dumps(cache))
    cfg = dict(enabled=enabled, reference=str(tmp / "ref.fa"), ensembl_server="offline",
               cache=str(tmp / "cache.json"), out_dir=str(tmp / "out"),
               regions=str(tmp / "regions.tsv"), alleles=str(tmp / "alleles.tsv"),
               plausible_min_read_share=0.01, vep_compare=False)
    (tmp / "cfg.yaml").write_text(json.dumps(cfg))           # JSON is valid YAML
    return tmp / "cfg.yaml", key1, key2


def test_end_to_end_offline(tmp_path):
    from src.bio.annotation import main
    cfg, key1, key2 = _write_project(tmp_path)
    assert main(["--config", str(cfg), "--offline"]) == 0
    t = pd.read_table(tmp_path / "out" / "consequences.tsv")
    a = t[t.locus_id == key1].set_index("length_delta")
    assert a.loc[0, "consequence_type"] == "no_change" and abs(a.loc[0, "read_share"] - 0.94) < 1e-9
    assert a.loc[-1, "consequence_type"] == "frameshift_variant"
    b = t[t.locus_id == key2]
    assert set(b.annotation_status) == {"reference_mismatch"}     # catalogue run absent from FASTA
    loci = pd.read_table(tmp_path / "out" / "loci.tsv").set_index("locus_id")
    assert loci.loc[key2, "n_transcripts"] == 0 and not loci.loc[key2, "reference_matches_fasta"]
    v = pd.read_table(tmp_path / "out" / "cds_validation.tsv")
    assert v.cds_matches_ensembl.all() and v.protein_matches_ensembl.all()


def test_disabled_layer_writes_nothing(tmp_path):
    from src.bio.annotation import main
    cfg, *_ = _write_project(tmp_path, enabled=False)
    assert main(["--config", str(cfg)]) == 0
    assert not (tmp_path / "out").exists()


def test_vep_coverage_counts_only_matched_changes(tmp_path, monkeypatch):
    from src.bio.annotation import Ensembl, load_cfg, run

    path, *_ = _write_project(tmp_path)
    cfg = load_cfg(path)
    cfg["vep_compare"] = True

    def mock_vep(self, variants):
        return {v: [{"transcript_id": "T1", "terms": ["frameshift_variant"]}] for v in variants}

    monkeypatch.setattr(Ensembl, "vep", mock_vep)
    summary = run(cfg, offline=True)["summary"].set_index("metric").value
    assert summary["requested locus x length changes"] == 6
    assert summary["locus x length changes with a transcript comparison"] == 2
    assert summary["locus x length changes without a transcript comparison"] == 4


def test_bio_reporting_off_switch(monkeypatch):
    from src.bio.reporting import bio_summary

    monkeypatch.setenv("BIO", "0")
    assert bio_summary() is None
