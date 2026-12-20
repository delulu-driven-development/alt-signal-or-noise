import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from src.paired_ap import ap_function
from src.ml_v2.protocol import SEEDS, get_amplicon_folds
from src.jury import read


def test_missing_coverage_is_not_stable():
    d = read("final/locus_master")
    for c in ["cons", "cons_or_pot", "med5"]:
        assert d[c].isna().equals(d.primary_rank.isna())
    assert d.unstable_ml.isna().equals(d.noise_tumor.isna())


def test_cluster_bootstrap_ties_and_missing_groups():
    y = np.array([1, 0, 1, 0])
    score = np.array([1.0, 1.0, 2.0, 3.0])
    w = np.array([2, 1, 2, 0])
    assert np.isclose(
        ap_function(y, score)(w), average_precision_score(y, score, sample_weight=w)
    )


def test_amplicon_isolation():
    d = read("ml/cv_predictions")
    assert d.hp_id_ml.is_unique and d.amplicon_id.notna().all()
    for seed in SEEDS:
        fold = pd.Series(get_amplicon_folds(d.amplicon_id, seed))
        assert fold.nunique() == 5
        assert fold.groupby(d.amplicon_id).nunique().max() == 1


def test_no_assigned_direction_for_ties_or_missing_data():
    s = read("final/strand_asymmetry")
    undefined = s.gap.isna() | s.gap.eq(0)
    for name in ["higher_dir", "base_high_dir"]:
        assert s[name].isna().equals(undefined)


def test_exhibits_have_portable_pairs():
    from pathlib import Path
    from PIL import Image
    from xml.etree import ElementTree
    from src.submission.package import FILES

    directory = Path("results/exhibits")
    png = sorted(directory.glob("*.png"))
    assert {p.name[:2] for p in png} == {"01", "02", "03", "04", "05"}
    for p in png:
        svg = p.with_suffix(".svg")
        assert {str(p), str(svg)} <= set(FILES.split())
        assert ElementTree.parse(svg).getroot().tag.endswith("svg")
        with Image.open(p) as image:
            assert image.width >= 2500
            image.verify()


def test_bootstrap_tail_ties_and_finite_resolution():
    import pytest
    from src.shared.resampling import sign_tail

    assert sign_tail(np.zeros(1000)) == 1
    assert sign_tail(np.ones(1000)) == 2 / 1001
    assert sign_tail([-1, 1, 0, 0]) == 1
    with pytest.raises(ValueError):
        sign_tail([float("nan")])


def test_join_predictions_by_key(tmp_path):
    import pytest
    from src.ml_v2.protocol import aligned_scores, tie_aware_hits_at_k

    path = tmp_path / "pred.tsv"
    path.write_text("hp_id_ml\tscore\nb\t1\na\t0\n")
    assert aligned_scores(path, ["a", "b"]).tolist() == [0, 1]
    with pytest.raises(ValueError):
        aligned_scores(path, ["a", "c"])
    assert tie_aware_hits_at_k([1, 0, 1, 0], [2, 1, 1, 1], 2) == pytest.approx(4 / 3)


def test_nested_stack_excludes_outer_groups():
    from src.ml_v2.nested import stack_fold

    groups = pd.Series(np.repeat(np.arange(12), 2))
    outer = groups.ge(9).to_numpy()
    y = np.arange(len(groups), dtype=float) / 30

    def predict(fit, hold, seed):
        assert not (fit & outer).any()
        assert not set(groups[fit]) & set(groups[hold])
        return np.tile(np.arange(5), (hold.sum(), 1))

    expected = stack_fold(groups, y, outer, predict, 1)
    y[outer] = np.nan
    actual = stack_fold(groups, y, outer, predict, 1)
    for a, b in zip(actual, expected):
        np.testing.assert_allclose(a, b)


def test_v2_headerless_bed_retains_first_interval(tmp_path):
    from src.ml_v2.predict_v2 import predict_bed, ROOT
    rows = (ROOT / 'data/OncoPanel_Hotspot_210_Designed.bed').read_text().splitlines()
    bed = tmp_path / "single.bed"
    bed.write_text(rows[1] + "\n")
    got = predict_bed(bed, ROOT / 'data/hg19.fasta')
    catalog = read('warmup/homopolymers')
    assert len(got) == catalog.amplicon_id.eq(rows[1].split()[3]).sum()


def test_reported_bootstrap_sign_tails_are_bounded():
    for name in (
        "ml_v2/final_significance",
        "ml_v2/significance_vs_baselines",
        "final/ml_compact_vs_length_significance",
    ):
        scores = read(name).filter(regex="^p_")
        assert scores.shape[1] > 0
        assert (scores.gt(0) & scores.le(1)).all().all()
