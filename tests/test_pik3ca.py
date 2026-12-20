import re

import pytest

from src.validation.pik3ca import joint, reverse, scan


@pytest.mark.parametrize("c,t", [(4, 5), (5, 5), (4, 6), (6, 7)])
def test_same_read_only(tmp_path, c, t):
    anchors = [("AAA", re.compile("AAA(C*)GGG")), ("GCG", re.compile("GCG(T*)ACA"))]
    left = "AAA" + "C"*c + "GGG"
    right = "GCG" + "T"*t + "ACA"
    seq = left + "AC" + right
    assert joint(seq, anchors) == (c == 4, t == 5)
    assert joint(right + left, anchors) is None
    assert joint(seq + seq, anchors) is None
    path = tmp_path / "sample.fastq"
    path.write_text("".join(f"@r\n{s}\n+\n{'I'*len(s)}\n" for s in [seq, reverse(seq), left, right]))
    for row in scan((path, anchors)):
        assert sum(row[3:]) == 1
        assert row[3 + (c == 4) + 2*(t == 5)] == 1


def test_invalid_read(tmp_path):
    path = tmp_path / "broken.fastq"
    path.write_text("@x\nAAA\n+\nI\n")
    with pytest.raises(ValueError):
        scan((path, [("AAA", None)]))
