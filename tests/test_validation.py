"""Calibrated background, detection → origin classification, region categories, ML calibration."""

import numpy as np
import pandas as pd
import pytest

from src.main.cohort import categorize_regions
from src.main.screening import classify, predictive_rho
from src.validation.final_calls import Row, classify_final, detect, origin

BASE = dict(
    chrom="chr1", start=100, length=5, observed_length=4, delta=-1, gene="G", base="A", allele_id="HP1_4",
    sample="s1", tissue="tumor", depth=1000, forward_depth=500, reverse_depth=500, forward=50, reverse=50,
    alt_count=100, vaf=0.10, bg_n=29, bg_rate=0.01, rho=0.002, bg_inv_depth=0.001, controls=29,
    controls_ge20pct=0, gnomad_af=np.nan, population_af=np.nan, combined_af=np.nan, af_conflict=False,
    q20_depth=500, q20_vaf=0.1, p_value=1e-20, q_value=1e-18, direction_qc="pass", review_tier="primary",
    qc_flag=False, ambiguous9=False, near_edge_5bp=False, normal_depth=np.nan, normal_alt=np.nan,
)


def row(**kw):
    return Row(BASE | kw)


def test_predictive_dispersion_only_widens():
    rho = np.array([1e-5, 0.002, 0.2])
    out = predictive_rho(np.full(3, 29), rho, np.full(3, 1e-3), prior=0.002)
    assert (out >= rho).all()  # never narrower than the locus estimate
    few = predictive_rho(np.array([10]), np.array([0.002]), np.array([1e-3]), prior=0.002)
    many = predictive_rho(np.array([60]), np.array([0.002]), np.array([1e-3]), prior=0.002)
    assert few > many  # fewer peers -> more uncertainty about the mean


@pytest.mark.parametrize(
    "kw, status, conf",
    [
        (dict(depth=20), "insufficient", "Insufficient"),
        (dict(bg_n=5), "insufficient", "Insufficient"),
        (dict(q_value=0.5, p_value=0.4, review_tier="none"), "background", "High"),
        (dict(depth=60, q_value=np.nan, review_tier="none"), "background", "Low"),
        (dict(vaf=0.02), "weak_signal", "Low"),
        (dict(direction_qc="direction imbalance"), "strand_artifact", "Moderate"),
        (dict(direction_qc="limited direction depth"), "insufficient", "Low"),
        (dict(bg_rate=0.35, vaf=0.6), "high_background", "Low"),
        (dict(), "signal", "High"),
        (dict(q20_vaf=0.0), "signal", "Low"),
        (dict(q20_depth=5), "signal", "Moderate"),
    ],
)
def test_detection(kw, status, conf):
    got_status, got_conf, _ = detect(row(**kw))
    assert (got_status, got_conf) == (status, conf)


@pytest.mark.parametrize(
    "kw, cls",
    [
        (dict(tissue="blood", vaf=0.5), "germline"),
        (dict(tissue="blood", vaf=0.12), "unresolved"),  # mosaic / CHIP / noise
        (dict(vaf=0.10), "somatic"),
        (dict(vaf=0.50), "unresolved"),  # germline-compatible tumor VAF, unpaired
        (dict(vaf=0.78), "somatic"),  # high VAF outside germline bands is not excluded
        (dict(vaf=0.10, gnomad_af=0.05), "germline"),
        (dict(vaf=0.10, controls_ge20pct=2), "germline"),
        (dict(vaf=0.10, af_conflict=True), "unresolved"),
        (dict(vaf=0.10, controls=3), "unresolved"),
        (dict(vaf=0.10, normal_depth=300, normal_alt=0), "somatic"),
        (dict(vaf=0.10, normal_depth=300, normal_alt=12), "germline"),
    ],
)
def test_origin(kw, cls):
    assert origin(row(**kw))[0] == cls


def test_final_classes_and_low_coverage_is_not_noise():
    df = pd.DataFrame([BASE, BASE | dict(sample="s2", depth=10), BASE | dict(sample="s3", q_value=0.9, p_value=0.5,
                                                                              review_tier="none")])
    out = classify_final(df)
    assert out.final_class.tolist() == ["somatic", "unresolved", "noise"]
    assert out.confidence.tolist() == ["Moderate", "Insufficient", "High"]  # unpaired somatic is capped


def test_one_direction_excess_is_an_artifact():
    df = pd.DataFrame([BASE | dict(forward=150, reverse=6, alt_count=156, vaf=0.156, bg_rate=0.01)])
    classify(df, 1000)
    assert df.direction_qc.iloc[0] == "direction imbalance"
    balanced = pd.DataFrame([BASE])
    classify(balanced, 1000)
    assert balanced.direction_qc.iloc[0] == "pass"


def test_region_categories():
    r = pd.DataFrame(
        dict(
            rank=[1, 2, 3, 4, np.nan],
            median_nonref=[0.30, 0.20, 0.06, 0.01, 0.5],
            median_lo=[0.25, 0.15, 0.04, 0.005, np.nan],
            median_hi=[0.35, 0.25, 0.08, 0.02, np.nan],
            q20_median=[0.28, 0.01, np.nan, 0.01, np.nan],
        )
    )
    cats = categorize_regions(r).region_category.tolist()
    assert cats == ["consistently_unstable", "quality_sensitive", "potentially_unstable", "stable",
                    "insufficient_coverage"]


def test_ml_calibrators():
    from src.ml.calibration import apply_calibrator, fit_calibrator

    pred = np.linspace(0.005, 0.3, 50)
    obs = pred * 1.5
    for method in ("none", "linear", "logit_linear", "isotonic"):
        out = apply_calibrator(fit_calibrator(method, pred, obs), pred)
        assert np.all(np.diff(out) >= -1e-12)  # monotone
    iso = apply_calibrator(fit_calibrator("isotonic", pred, obs), pred)
    assert np.abs(iso - obs).mean() < np.abs(pred - obs).mean()


def test_qc_and_insufficient_quality_cap():
    assert detect(row(qc_flag=True, q20_depth=29))[1] == "Low"
    assert detect(row(qc_flag=True, q20_depth=30))[1] == "Moderate"
    assert detect(row(qc_flag=False, q20_depth=29))[1] == "Moderate"


def test_context_excludes_unranked_and_small_groups():
    from src.validation.audit import context
    d = pd.DataFrame(dict(length=[3]*6+[8], median_nonref=[.01]*4+[.4, .8, .9],
                          primary_rank=[5, 4, 3, 2, 1, np.nan, 6],
                          strand_gap=[0]*4+[.4, 0, 0], direction_warning=False))
    r = context(d)
    assert r.loc[4, "pattern"] == "strand gap"
    assert r.loc[4, "excess"] == pytest.approx(.39)
    assert r.excess_rank.iloc[5:].isna().all()


def test_audit_totals():
    from src.validation.audit import SUMMARY
    read = lambda name: pd.read_table(SUMMARY / (name + ".tsv"))
    counts = read("vaf_comparison")
    assert counts.observations.sum() == read("final_classes").observations.sum()
    assert counts.loc[counts.balanced & counts.band.eq("het_like"), "observations"].sum() == len(read("balanced_het"))
    assert (read("long_runs").median_nonmodal <= read("long_runs").median_nonref + 1e-12).all()
    edges = read("clipped_runs")
    assert (edges.full_length > edges.clipped_length).all()
    ml = read("ml_review")
    assert np.allclose(ml.tp / ml.positives, ml.recall)


def test_case_cards_and_q20_summary():
    from src.validation.audit import SUMMARY
    cases = pd.read_table(SUMMARY / "case_review.tsv")
    assert set(cases.final_class) == {"germline", "somatic", "noise", "unresolved"}
    assert np.allclose(cases.alternate / cases.depth, cases.vaf)
    assert cases.q20_vaf.isna().equals(cases.q20_depth.lt(30))
    regions = pd.read_table(SUMMARY / "regions.tsv")
    top = regions.nsmallest(20, "primary_rank")
    eligible = regions[regions.q20_n >= 10].nlargest(20, "q20_median")
    assert top.q20_n.ge(10).sum() == 11
    assert len(top.index.intersection(eligible.index)) == 8
    profile = pd.read_table(SUMMARY / "b340_profile.tsv", index_col=0)
    assert profile.B340.loci == 67
    assert profile.B340.insertions + profile.B340.deletions == 68
