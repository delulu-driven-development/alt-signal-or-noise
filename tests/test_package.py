from src.inputs import root
from src.package import FILES


def test_review_manifest():
    paths = FILES.split()
    assert len(paths) == len(set(paths))
    for folder in ("src", "tests"):
        assert {str(p.relative_to(root)) for p in (root / folder).glob("*.py")} <= set(paths)
    assert {"config/bio_annotation.yaml", "results/bio_annotation/summary.tsv",
            "results/bio_annotation/REPORT.md", "results/alignment/cohort_ranking.tsv",
            "results/submission/presentation.pdf"} <= set(paths)
    assert not any(p.startswith("results/main/") or p.endswith((".fastq", ".bam", ".fasta")) for p in paths)


def test_alt_delivery(tmp_path):
    import shutil
    import pytest
    from src.submission import validate_submission

    for name in ("regions.tsv", "classification.tsv", "final_classes.tsv", "hotspots.bed"):
        shutil.copy(root / "results/submission" / name, tmp_path)
    validate_submission(tmp_path)
    bed = tmp_path / "hotspots.bed"
    original = bed.read_text()
    bed.write_text(original.replace("REF=", "REF=N", 1))
    with pytest.raises(ValueError, match="BED mismatch"):
        validate_submission(tmp_path)
    bed.write_text(original.rsplit("\n", 2)[0] + "\n")
    with pytest.raises(ValueError, match="Missing BED"):
        validate_submission(tmp_path)
