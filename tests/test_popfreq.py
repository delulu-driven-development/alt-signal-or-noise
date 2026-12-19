import pytest

from popfreq import length_change


@pytest.mark.parametrize(
    "ref,alt,base,expected",
    [
        ("AAAAAA", "AAAAA", "A", -1),
        ("AAAAAA", "AAAAAAAA", "A", 2),
        ("A", "-", "A", -1),
        ("-", "AA", "A", 2),
        ("CAAAA", "CAAA", "A", -1),  # VCF-стиль з якорною базою
        ("C", "-", "A", None),  # видалення сусідньої бази, а не гомополімера
        ("A", "G", "A", None),  # заміна
        ("AAAA", "AAGA", "A", None),
    ],
)
def test_length_change(ref, alt, base, expected):
    assert length_change(ref, alt, base) == expected
