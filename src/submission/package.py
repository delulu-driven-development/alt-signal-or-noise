"""Build the aggregate jury archive from a fixed file list."""

from zipfile import ZIP_DEFLATED, ZipFile

import pandas as pd

from src.shared.inputs import root

FILES = """
environment-jury.txt
results/exhibits/01_edges.png
results/exhibits/01_edges.svg
results/exhibits/01_length.png
results/exhibits/01_length.svg
results/exhibits/01_panel.png
results/exhibits/01_panel.svg
results/exhibits/02_calls.png
results/exhibits/02_calls.svg
results/exhibits/02_depth.png
results/exhibits/02_depth.svg
results/exhibits/02_q20.png
results/exhibits/02_q20.svg
results/exhibits/02_ranks.png
results/exhibits/02_ranks.svg
results/exhibits/02_simulation.png
results/exhibits/02_simulation.svg
results/exhibits/02_strands.png
results/exhibits/02_strands.svg
results/exhibits/03_budget.png
results/exhibits/03_budget.svg
results/exhibits/03_context.png
results/exhibits/03_context.svg
results/exhibits/03_length.png
results/exhibits/03_length.svg
results/exhibits/03_safety.png
results/exhibits/03_safety.svg
results/exhibits/04_b340.png
results/exhibits/04_b340.svg
results/exhibits/04_definitions.png
results/exhibits/04_definitions.svg
results/exhibits/04_loso.png
results/exhibits/04_loso.svg
results/exhibits/04_null.png
results/exhibits/04_null.svg
results/exhibits/05_hits.png
results/exhibits/05_hits.svg
results/exhibits/05_search.png
results/exhibits/05_search.svg
results/exhibits/05_uncertainty.png
results/exhibits/05_uncertainty.svg
src/jury.py
src/exhibit.py
src/submission/reader.py
results/ALT.html
src/ml_v2/nested.py
src/shared/resampling.py
src/paired_ap.py
tests/test_jury.py
METHODOLOGY.md
REPRODUCIBILITY.md
SCORING_CHECKLIST.md
results/final/paired_ap.tsv
results/final/oof_check.tsv
results/final/instability_definitions.tsv
results/final/figures/F01_length_risk.png
results/final/figures/F01_length_risk.svg
results/final/figures/F02_robustness_b340.png
results/final/figures/F02_robustness_b340.svg
results/final/figures/F03_strand_q20_indel.png
results/final/figures/F03_strand_q20_indel.svg
results/final/figures/F04_classification_baselines.png
results/final/figures/F04_classification_baselines.svg
results/final/figures/F05_ml_budget_curves.png
results/final/figures/F05_ml_budget_curves.svg
results/final/figures/F06_blood_vs_tumor.png
results/final/figures/F06_blood_vs_tumor.svg
README.md
INTERPRETATION.md
RESULTS.md
KEY_NUMBERS.tsv
CLAIMS_AND_EVIDENCE.md
LIMITATIONS.md
JURY_QA.md
notebooks/04_final_results.ipynb
src/final/common.py
src/final/mats.py
src/final/s1_counts.py
src/final/s2_length.py
src/final/s3_robust.py
src/final/s4_strand_q20_indel.py
src/final/s5_classify_vs_baselines.py
src/final/s6_ml_benchmark.py
src/final/s7_discoveries_and_audit.py
ML_V2_REPORT.md
notebooks/05_ml_v2_experiments.ipynb
src/ml_v2/protocol.py
src/ml_v2/features_v2.py
src/ml_v2/exp_wave1.py
src/ml_v2/exp_wave2.py
src/ml_v2/exp_wave3.py
src/ml_v2/exp_wave4_ensemble.py
src/ml_v2/exp_wave5_final.py
src/ml_v2/predict_v2.py
src/ml_v2/build_nb_v2.py
src/final/build_nb.py
src/ml/short_runs.py
src/validation/defense.py
results/ml/budget.tsv
results/ml/short_oof.tsv
results/ml/short_metrics.tsv
results/main_summary/b340_profile.tsv
results/main_summary/case_review.tsv
src/validation/audit.py
results/main_summary/balanced_het.tsv
results/main_summary/clipped_runs.tsv
results/main_summary/long_runs.tsv
results/main_summary/ml_pr.tsv
results/main_summary/ml_review.tsv
results/main_summary/rank_context.tsv
results/main_summary/repeat_check.tsv
results/main_summary/vaf_comparison.tsv
requirements.txt
Makefile
config/config.yaml
config/bio_annotation.yaml
src/bio/annotation.py
src/bio/consequence.py
src/bio/reporting.py
tests/test_bio_annotation.py
tests/test_package.py
results/alignment/cohort_ranking.tsv
results/bio_annotation/cds_validation.tsv
results/bio_annotation/consequence_read_shares.tsv
results/bio_annotation/consequences.tsv
results/bio_annotation/ensembl_cache.json
results/bio_annotation/loci.tsv
results/bio_annotation/summary.tsv
results/bio_annotation/vep_comparison.tsv
notebooks/02_main_task.ipynb
notebooks/01_warmup.ipynb
notebooks/03_ml.ipynb
src/alignment/align.py
src/main/annotations.py
src/validation/bam_review.py
src/validation/pik3ca.py
results/main_summary/pik3ca_joint.tsv
tests/test_pik3ca.py
src/alignment/classify.py
src/main/cohort.py
src/alignment/cohort_stats.py
src/shared/common.py
src/main/counting.py
src/alignment/coverage.py
src/main/evidence.py
src/shared/figures.py
src/validation/filter_benchmark.py
src/validation/final_calls.py
src/validation/finalize.py
src/alignment/hp_lengths.py
src/shared/inputs.py
src/main/run.py
src/ml/baseline.py
src/ml/calibration.py
src/ml/counts.py
src/ml/features.py
src/ml/figures.py
src/ml/model.py
src/ml/predict.py
src/ml/train.py
src/ml/validate.py
src/main/flank_audit.py
src/main/observations.py
src/submission/package.py
src/alignment/popfreq.py
src/main/report.py
src/main/review.py
src/main/screening.py
src/validation/sensitivity.py
src/main/stability.py
src/submission/build.py
src/validation/summary.py
src/validation/figures.py
src/warmup/catalog.py
src/main/workbook.py
tests/conftest.py
tests/test_bonus.py
tests/test_classify.py
tests/test_hp_lengths.py
tests/test_main.py
tests/test_ml_features.py
tests/test_popfreq.py
tests/test_rescue.py
tests/test_validation.py
results/main_summary/allele_classes.tsv
results/main_summary/alleles.tsv
results/main_summary/amplicons.tsv
results/main_summary/burden.tsv
results/main_summary/candidate_evidence.tsv
results/main_summary/classes.tsv
results/main_summary/density.tsv
results/main_summary/filter_benchmark.tsv
results/main_summary/final_classes.tsv
results/main_summary/fn_benchmark.tsv
results/main_summary/fn_metrics.tsv
results/main_summary/flank_audit.tsv
results/main_summary/gnomad_counts.tsv
results/main_summary/heat.tsv
results/main_summary/hotspots.bed
results/main_summary/null_blocks.tsv
results/main_summary/null_calibration.tsv
results/main_summary/population_snapshot.tsv
results/main_summary/profiles.tsv
results/main_summary/regions.tsv
results/main_summary/review_counts.tsv
results/main_summary/submission.tsv
results/main_summary/ucsc_panel.tsv
results/warmup/homopolymers.csv
results/warmup/homopolymers.tsv
results/warmup/homopolymers.xlsx
results/ml/calibration.tsv
results/ml/calibration_check.tsv
results/ml/calibration_metrics.tsv
results/ml/calibrator.json
results/ml/catalog_ml.tsv
results/ml/cv_metrics.tsv
results/ml/cv_predictions.tsv
results/ml/feature_importance.tsv
results/ml/inner_weights.tsv
results/ml/metric_intervals.tsv
results/ml/model_meta.json
results/ml/nested_metrics.tsv
results/ml/nested_predictions.tsv
results/ml/noise_model.txt
results/ml/panel_predictions.tsv
results/ml/pilot_depth.tsv
results/ml/shap_values.tsv
results/ml/split_stability.tsv
results/ml/strand_features.tsv
results/ml/pilot/depths.tsv
results/ml/pilot/model_meta.json
results/ml/pilot/noise_model.txt
results/ml/pilot/predictions.tsv
results/submission/hotspots.bed
results/submission/regions.tsv
results/submission/classification.tsv
results/submission/candidate_evidence.tsv
results/submission/final_classes.tsv
data/Homopolymer_Hotspots_Example.bed
data/OncoPanel_Hotspot_210_Designed.bed
data/hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed
"""


def build():
    paths = FILES.split()
    ml = root / "results/ml"
    feat = pd.read_table(ml / "strand_features.tsv")
    cv = pd.read_table(ml / "cv_predictions.tsv")
    for t in ["tumor", "blood"]:
        feat.loc[feat["n_" + t] < 10, "obs_" + t] = float("nan")
    for strand in ["fwd", "rev"]:
        counts = feat.loc[feat.strand == strand].set_index("hp_id").n_tumor
        cv.loc[cv.hp_id_ml.map(counts).fillna(0) < 10, "obs_" + strand] = float("nan")
    masked = {
        "results/ml/strand_features.tsv": feat,
        "results/ml/cv_predictions.tsv": cv,
    }
    out = root / "results/ALT_review.zip"
    with ZipFile(out.with_suffix(".tmp"), "w", ZIP_DEFLATED) as z:
        for path in paths:
            data = (
                masked[path].to_csv(sep="\t", index=False).encode()
                if path in masked
                else (root / path).read_bytes()
            )
            if path.startswith(("results/", "notebooks/")) and (
                b"IonXpress_" in data
                or b"/home/" in data
                or b"/tmp/alt-next" in data
                or b"sample" in data.split(b"\n", 1)[0].split(b"\t")
            ):
                raise ValueError(f"Review private fields in {path}")
            z.writestr(path, data)
    out.with_suffix(".tmp").replace(out)


if __name__ == "__main__":
    build()
