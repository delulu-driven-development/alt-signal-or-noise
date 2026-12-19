import pysam
import pytest

from src.alignment.hp_lengths import length_bin, measure_run, query_pos_at

#            0         1         2
#            0123456789012345678901234
REF = "GATTACCAAAAAAGTCCGTAGCATG"  # A6 in [7, 13), left base 'C' (6), right 'G' (13)
HEADER = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chrT", "LN": 1000}]})


def read(seq: str, cigar: str, start: int = 0) -> pysam.AlignedSegment:
    a = pysam.AlignedSegment(HEADER)
    a.query_name = "r"
    a.query_sequence = seq
    a.reference_id = 0
    a.reference_start = start
    a.cigarstring = cigar
    return a


def measure(seq: str, cigar: str):
    r = read(seq, cigar)
    q = query_pos_at(r, 6)
    return measure_run(r.query_sequence, q, "A", REF[5:7], REF[13:15])


def test_reference_read():
    assert measure(REF, f"{len(REF)}M") == 6


def test_deletion_anywhere_in_run_gives_same_length():
    seq = REF[:7] + "A" * 5 + REF[13:]
    # the aligner may place the deletion anywhere in the run
    assert measure(seq, "7M1D17M") == 5
    assert measure(seq, "12M1D12M") == 5


def test_insertion():
    seq = REF[:7] + "A" * 8 + REF[13:]
    assert measure(seq, "13M2I12M") == 8


def test_substitution_in_flank_is_other():
    seq = REF[:13] + "T" + REF[14:]  # right base G -> T
    assert measure(seq, f"{len(REF)}M") == "other"


def test_left_anchor_mismatch_is_other():
    seq = REF[:5] + "G" + REF[6:]
    assert measure(seq, f"{len(REF)}M") == "other"


def test_read_ending_inside_run_is_not_counted():
    seq = REF[:11]
    assert measure(seq, "11M") is None


def test_query_pos_with_soft_clip_and_deletion():
    r = read("NN" + REF[:4] + REF[5:], "2S4M1D20M")
    assert query_pos_at(r, 3) == 5
    assert query_pos_at(r, 4) is None  # deleted base
    assert query_pos_at(r, 6) == 7


@pytest.mark.parametrize("delta,expected", [(-4, "m2"), (-2, "m2"), (-1, "m1"), (0, "0"), (1, "p1"), (3, "p2")])
def test_length_bin(delta, expected):
    assert length_bin(delta) == expected


def test_substitution_at_run_start_is_not_a_deletion():
    """FGFR3 S249C: ref CT|CCCC|GC, read CT|GCCC|GC. Without the CIGAR check this would look like L=0 (-4)."""
    from src.alignment.hp_lengths import observe_read

    ref = "AGCGCTCCCCGCACCGG"  # CCCC in [6, 10)
    hp = {"start": 6, "end": 10, "base": "C", "length": 4, "left": ref[4:6], "right": ref[10:12]}
    mutant = ref[:6] + "G" + ref[7:]
    r = read(mutant, f"{len(mutant)}M")
    r.mapping_quality = 60
    assert observe_read(r, hp, 10) == "other"
    ok = read(ref, f"{len(ref)}M")
    ok.mapping_quality = 60
    assert observe_read(ok, hp, 10) == "0"


def test_soft_clipped_tail_is_not_a_right_anchor():
    """The read ends inside the run, followed by a soft-clipped tail that happens to look like the right anchor."""
    from src.alignment.hp_lengths import observe_read

    hp = {"start": 7, "end": 13, "base": "A", "length": 6, "left": REF[5:7], "right": REF[13:15]}
    seq = REF[:12] + "GT" + "ACGTAC"  # 5 A, then "GT" == right anchor, but it is already clipped
    r = read(seq, "12M8S")
    r.mapping_quality = 60
    assert observe_read(r, hp, 10) is None
    full = read(REF, f"{len(REF)}M")
    full.mapping_quality = 60
    assert observe_read(full, hp, 10) == "0"
