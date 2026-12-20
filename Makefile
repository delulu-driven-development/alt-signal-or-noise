# ALT · Signal or noise? Full analysis from FASTQ to the jury submission.
#
#   make all DATA=data/raw      # everything below, in dependency order
#   make warmup                 # homopolymer catalogue of the panel (results/warmup)
#   make main                   # primary analysis: exact-flank counts, screen, ranking (results/main, private)
#   make alignment              # independent BAM-based measurement (results/alignment, private)
#   make validation             # evidence reconciliation, final classes, null calibration, FN benchmark
#   make ml                     # noise model, nested validation and calibration (results/ml)
#   make figures notebooks      # PNGs and executed notebooks
#   make bio                    # optional biological consequence layer (results/bio_annotation); BIO=0 skips
#   make test                   # pytest
#
# DATA is the folder with hg19.fasta, tumor/, blood/ and the BED files (FASTQs must be real files,
# not Git LFS pointers). A step whose outputs are newer than its inputs is skipped.

PY   ?= .venv/bin/python
BIO  ?= 1
export BIO
DATA ?= data
export ALT_DATA_DIR  := $(DATA)
export ALT_FASTQ_DIR ?= $(DATA)
export PYTHONWARNINGS := ignore

WARMUP  := results/warmup/homopolymers.tsv
MAIN    := results/main
SUMMARY := results/main_summary
ALN     := results/alignment
ML      := results/ml
REF     := $(DATA)/hg19.fasta
MMI     := $(REF).sr.mmi
CONFIG  := config/config.yaml
BED     := $(DATA)/OncoPanel_Hotspot_210_Designed.bed

MAIN_SRC := src/main/run.py src/shared/inputs.py src/main/counting.py src/main/observations.py src/main/annotations.py \
            src/main/screening.py src/main/cohort.py src/main/review.py src/main/stability.py src/main/report.py \
            src/main/workbook.py src/main/evidence.py
NOTEBOOKS := $(sort $(wildcard notebooks/0*.ipynb))

.PHONY: all warmup main alignment validation ml figures notebooks submission test \
        index align coverage metrics cohort popfreq classify review-package clean-main bio

all: warmup main alignment validation ml figures test
	@if $(MAKE) bio; then $(MAKE) notebooks submission; else \
		echo "Bio annotation failed. Building without it." >&2; \
		$(MAKE) notebooks submission BIO=0; fi

# --- warm-up ----------------------------------------------------------------------------------------
warmup: $(WARMUP)
$(WARMUP): src/warmup/catalog.py src/shared/common.py $(CONFIG)
	$(PY) -m src.warmup.catalog

main: $(MAIN)/COMPLETE.sha256
$(SUMMARY)/flank_audit.tsv: $(WARMUP) src/main/flank_audit.py
	$(PY) -m src.main.flank_audit

$(MAIN)/COMPLETE.sha256: $(SUMMARY)/flank_audit.tsv $(WARMUP) $(MAIN_SRC)
	$(PY) -m src.main.run

# --- independent measurement on BAM alignments (cross-check and ML inputs) --------------------------
alignment: coverage cohort classify
index: $(MMI)
$(MMI):
	@test -f $(REF) || { echo "Missing $(REF). Run: git lfs pull && gzip -dk data/hg19.fasta.gz (or set DATA=...)"; exit 1; }
	$(PY) -m src.alignment.align index

align: $(ALN)/align_qc.tsv
$(ALN)/align_qc.tsv: $(MMI) src/alignment/align.py
	$(PY) -m src.alignment.align map

coverage: $(ALN)/coverage.tsv
$(ALN)/coverage.tsv: $(ALN)/align_qc.tsv src/alignment/coverage.py
	$(PY) -m src.alignment.coverage

metrics: $(ALN)/hp_metrics.tsv
$(ALN)/hp_metrics.tsv: $(ALN)/align_qc.tsv $(WARMUP) src/alignment/hp_lengths.py $(CONFIG)
	$(PY) -m src.alignment.hp_lengths

cohort: $(ALN)/cohort_ranking.tsv
$(ALN)/cohort_ranking.tsv: $(ALN)/hp_metrics.tsv src/alignment/cohort_stats.py $(CONFIG)
	$(PY) -m src.alignment.cohort_stats

# Network only on the first run; Ensembl and gnomAD answers are cached in $(ALN).
popfreq: $(ALN)/hp_population_variants.tsv
$(ALN)/hp_population_variants.tsv: $(WARMUP) src/alignment/popfreq.py
	$(PY) -m src.alignment.popfreq

classify: $(ALN)/variants_classified.tsv
$(ALN)/variants_classified.tsv: $(ALN)/hp_metrics.tsv $(ALN)/hp_population_variants.tsv src/alignment/classify.py $(CONFIG)
	$(PY) -m src.alignment.classify

# --- validation: evidence, final classes, null calibration, false-negative benchmark ----------------
.PHONY: paired-review
paired-review:
	$(PY) -m src.validation.pik3ca

validation: paired-review $(MAIN)/classification.tsv $(SUMMARY)/null_calibration.tsv $(SUMMARY)/fn_metrics.tsv

$(MAIN)/classification.tsv: $(MAIN)/COMPLETE.sha256 $(ALN)/variants_classified.tsv src/validation/finalize.py \
                            src/validation/final_calls.py src/validation/bam_review.py src/validation/summary.py
	$(PY) -m src.validation.finalize --bam

$(SUMMARY)/null_calibration.tsv: $(MAIN)/COMPLETE.sha256 src/validation/sensitivity.py src/main/screening.py
	$(PY) -m src.validation.sensitivity

$(SUMMARY)/fn_metrics.tsv: $(MAIN)/COMPLETE.sha256 src/validation/filter_benchmark.py src/main/screening.py src/validation/final_calls.py
	$(PY) -m src.validation.filter_benchmark

# --- machine learning ------------------------------------------------------------------------------
ml: $(ML)/panel_predictions.tsv $(ML)/nested_metrics.tsv $(ML)/pilot/predictions.tsv

$(ALN)/hp_metrics_ml.tsv: $(ALN)/align_qc.tsv src/ml/counts.py src/ml/features.py
	$(PY) -m src.ml.counts

$(ML)/noise_model.txt: $(ALN)/hp_metrics_ml.tsv $(ALN)/variants_classified.tsv $(ALN)/hp_metrics.tsv \
                       src/ml/features.py src/ml/model.py src/ml/baseline.py src/ml/train.py $(CONFIG)
	$(PY) -m src.ml.train

$(ML)/nested_metrics.tsv: $(ML)/noise_model.txt src/ml/validate.py
	$(PY) -m src.ml.validate

$(ML)/calibrator.json: $(ML)/noise_model.txt src/ml/calibration.py
	$(PY) -m src.ml.calibration

$(ML)/panel_predictions.tsv: $(ML)/noise_model.txt $(ML)/calibrator.json src/ml/predict.py
	$(PY) -m src.ml.predict --bed $(BED) -o $@

$(ML)/pilot/predictions.tsv: $(ML)/nested_metrics.tsv $(ML)/calibrator.json src/ml/predict.py
	$(PY) -m src.ml.predict --bed $(BED) --pilot-depths $(ML)/pilot/depths.tsv -o $@

# --- figures, notebooks, submission, tests ----------------------------------------------------------
figures:
	$(PY) -m src.ml.figures
	$(PY) -m src.validation.figures

notebooks: figures audit
	$(PY) -m nbconvert --to notebook --execute --inplace $(NOTEBOOKS)

.PHONY: quick audit
audit:
	$(PY) -m src.validation.audit
	$(PY) -m src.ml.short_runs
	$(PY) -m src.validation.defense
	$(PY) -c 'from src.validation.sensitivity import ranking; ranking()'

quick: audit submission
	$(PY) -m pytest -q tests

submission:
	$(PY) -m src.submission.build

# --- optional biological consequence layer (downstream only; reads results/main_summary) -----------
# Never changes the outputs above. A failure here is reported but does not stop `make all`.
bio:
ifeq ($(BIO),1)
	$(PY) -m src.bio.annotation
else
	@echo "bio annotation skipped (BIO=0)"
endif

test:
	$(PY) -m pytest -q tests

review-package:
	$(PY) -m src.submission.reader
	$(PY) -m src.submission.package

clean-main:
	rm -f $(MAIN)/COMPLETE.sha256 $(MAIN)/classification.tsv $(SUMMARY)/null_calibration.tsv $(SUMMARY)/fn_metrics.tsv

.PHONY: jury-report jury-check jury-notebooks
jury-report:
	$(PY) -m src.paired_ap
	@set -e; for part in src/final/s[1-6]_*.py; do $(PY) -m src.final.$$(basename "$$part" .py); done
	$(PY) -m src.jury
	$(PY) -m src.final.s7_discoveries_and_audit

jury-check:
	$(PY) -m pytest -q
	$(PY) -m src.jury
	cmp KEY_NUMBERS.tsv results/final/KEY_NUMBERS.tsv

jury-notebooks:
	$(PY) -m nbconvert --execute --to notebook --inplace --ExecutePreprocessor.timeout=600 notebooks/0*.ipynb

.PHONY: ml-v2 recount release
ml-v2: $(ML)/nested_metrics.tsv
	@set -e; for wave in src/ml_v2/exp_wave*.py; do echo "$$wave"; $(PY) -m src.ml_v2.$$(basename "$$wave" .py); done
	$(PY) -m src.ml_v2.predict_v2 --bed $(BED) -o results/ml_v2/panel_predictions_v2.tsv

# Start in a fresh checkout. Never silently reuse per-sample BAMs.
recount:
	@test -z "$$(find results/bam -name '*.bam' 2>/dev/null)" || { echo 'Use a fresh checkout for recount'; exit 1; }
	$(MAKE) -B main
	$(MAKE) alignment
	$(MAKE) validation ml
	$(MAKE) ml-v2
	$(MAKE) release

release:
	$(PY) -m src.bio.annotation --offline
	$(MAKE) audit submission
	$(MAKE) jury-report
	$(MAKE) jury-notebooks
	$(MAKE) jury-check
	$(MAKE) review-package
