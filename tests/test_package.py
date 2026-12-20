from src.shared.inputs import root
from src.submission.package import FILES


def test_review_manifest():
    paths = FILES.split()
    assert len(paths) == len(set(paths))
    for folder in ("src", "tests"):
        assert {str(p.relative_to(root)) for p in (root / folder).rglob("*.py")} <= set(paths)
    assert {"config/bio_annotation.yaml", "results/bio_annotation/summary.tsv",
            "results/alignment/cohort_ranking.tsv"} <= set(paths)
    assert not any(p.startswith("results/main/") or p.endswith((".fastq", ".bam", ".fasta")) for p in paths)


def test_alt_delivery(tmp_path):
    import shutil

    import pytest

    from src.submission.build import validate_submission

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


def test_notebook_project_imports():
    """Resolve project imports without executing analysis or IPython magics."""
    import ast
    import json
    from importlib import import_module

    for path in sorted((root / "notebooks").glob("*.ipynb")):
        for cell in json.loads(path.read_text())["cells"]:
            if cell["cell_type"] != "code":
                continue
            for line in cell["source"]:
                line = line.strip()
                if not line.startswith(("from src ", "from src.", "import src.")):
                    continue
                statement = ast.parse(line).body[0]
                for alias in statement.names:
                    if isinstance(statement, ast.Import):
                        import_module(alias.name)
                    else:
                        module = import_module(statement.module)
                        if not hasattr(module, alias.name):
                            import_module(f"{statement.module}.{alias.name}")


def test_result_alias(tmp_path):
    from src.shared.common import link_result

    source = tmp_path / "primary.tsv"
    target = tmp_path / "export" / "alias.tsv"
    target.parent.mkdir()
    source.write_text("initial")
    target.write_text("stale")
    link_result(source, target)
    link_result(source, target)
    assert target.is_symlink() and not target.readlink().is_absolute()
    source.write_text("updated")
    assert target.read_text() == "updated"


def test_min_hp_length(tmp_path):
    from unittest import TestCase
    from src.shared.common import min_hp_length

    config = tmp_path / "config.yaml"
    for value in ("4", "0", "-1", "true", "3.5", "'4'"):
        config.write_text(f"data_dir: data\nhomopolymers:\n  min_length: {value}\n")
        if value == "4":
            assert min_hp_length(config) == 4
        else:
            with TestCase().assertRaisesRegex(ValueError, "min_length"):
                min_hp_length(config)
