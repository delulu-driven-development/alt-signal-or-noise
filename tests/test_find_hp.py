from src.homopolymers.find_hp import catalogue
from src.shared.common import load_config


def test_complete_runs(tmp_path):
    bed = tmp_path / "panel.bed"
    bed.write_text("chr1\t1\t14\tamp\n")
    # Both terminal runs extend outside, even though three bases fit inside.
    genome = {"chr1": "AAAACCCNttGGGGG"}
    minimum = load_config()["homopolymers"]["min_length"]
    assert minimum == 3
    frame = catalogue(bed, genome, minimum)
    assert list(zip(frame.start, frame.end)) == [(4, 7)]


def test_adjacent_amplicons_do_not_join(tmp_path):
    bed = tmp_path / "panel.bed"
    bed.write_text("chr1\t0\t5\tleft\nchr1\t5\t10\tright\n")
    frame = catalogue(bed, {"chr1": "CCCAAAgggg"}, 3)
    assert list(zip(frame.start, frame.end, frame["rank"])) == [(6, 10, 1), (0, 3, 2)]
