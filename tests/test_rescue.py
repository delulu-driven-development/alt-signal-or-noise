import numpy as np
import pandas as pd
import pytest

from src.main.evidence import attach_normal
from src.main.screening import classify
from src.shared.inputs import root
from src.validation.finalize import validate_bed


def call(n=500, dp=1000, **kw):
    row = {
        "depth": dp,
        "forward_depth": dp // 2,
        "reverse_depth": dp // 2,
        "forward": n // 2,
        "reverse": n - n // 2,
        "alt_count": n,
        "vaf": n / dp,
        "tissue": "tumor",
        "bg_n": 29,
        "bg_rate": 0.001,
        "rho": 0.0001,
        "controls": 29,
        "controls_ge20pct": 0,
        "gnomad_af": np.nan,
        "population_af": np.nan,
    }
    row.update(kw)
    df = pd.DataFrame([row])
    classify(df, 89756)
    return df.iloc[0]


def test_origin():
    assert call().classification == "tumor_origin_uncertain"
    assert call(tissue="blood").classification == "germline_het_candidate"
    assert (
        call(800, normal_depth=100, normal_alt=0).classification == "somatic_candidate"
    )
    for dp, alt in [(99, 0), (100, 1)]:
        assert call(150, normal_depth=dp, normal_alt=alt).review_tier == "secondary"
    assert call(150, af_conflict=True).review_tier == "secondary"


def test_review():
    assert call(20).review_tier == "secondary"
    assert call(16, 80).review_tier == "secondary"
    assert call(150, forward=150, reverse=0).review_tier == "technical"
    assert call(1).review_tier == "none"


def test_normal(tmp_path):
    p = tmp_path / "pairs.tsv"
    p.write_text("tumor\tblood\nt\tb\n")
    samples = pd.DataFrame(
        {
            "sample": ["t", "b"],
            "tissue": ["tumor", "blood"],
            "chrom": "chr1",
            "start": 1,
            "depth": 200,
        }
    )
    var = samples.iloc[:1].assign(delta=1, alt_count=100)
    attach_normal(var, samples, p)
    assert var.normal_alt.iloc[0] == 0
    samples.loc[1, "start"] = 2
    attach_normal(var, samples, p)
    assert var.normal_depth.iloc[0] == 0 and var.normal_alt.isna().all()
    p.write_text("tumor\tblood\nt\tb\nt\tb\n")
    with pytest.raises(ValueError):
        attach_normal(var, samples, p)


def test_bed(tmp_path):
    d = root / "results/main_summary"
    alleles = pd.read_table(d / "alleles.tsv")
    validate_bed(d / "hotspots.bed", alleles)
    bad = tmp_path / "bad.bed"
    bad.write_text((d / "hotspots.bed").read_text().replace("OBS=", "REF=", 1))
    with pytest.raises(ValueError):
        validate_bed(bad, alleles)
