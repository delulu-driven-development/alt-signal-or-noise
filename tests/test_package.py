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
