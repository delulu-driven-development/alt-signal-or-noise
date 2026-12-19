import pytest

from src.alignment.popfreq import length_change


@pytest.mark.parametrize(
    "ref,alt,base,expected",
    [
        ("AAAAAA", "AAAAA", "A", -1),
        ("AAAAAA", "AAAAAAAA", "A", 2),
        ("A", "-", "A", -1),
        ("-", "AA", "A", 2),
        ("CAAAA", "CAAA", "A", -1),  # VCF style with an anchor base
        ("C", "-", "A", None),  # deletion of a neighbouring base, not the homopolymer
        ("A", "G", "A", None),  # substitution
        ("AAAA", "AAGA", "A", None),
    ],
)
def test_length_change(ref, alt, base, expected):
    assert length_change(ref, alt, base) == expected
