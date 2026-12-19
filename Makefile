# Main task: FASTQ -> BAM -> довжини гомополімерів -> когортна статистика -> класифікація.
#
#   make all                 # усе, дані в data/ (git lfs pull + gzip -dk data/hg19.fasta.gz)
#   make all DATA=data/raw   # інша папка з hg19.fasta, tumor/, blood/, BED-файлами
#   make ml                  # бонус: модель шуму (results/ml)
#   make figures notebooks   # PNG у results/figures, виконані нотбуки в notebooks/
#   make test
#
# Кроки з готовим вихідним файлом пропускаються; щоб перерахувати — видаліть файл
# або змініть скрипт/конфіг, від якого він залежить.

PY   ?= python
DATA ?= data
export ALT_DATA_DIR := $(DATA)

MAIN    := results/main
REF     := $(DATA)/hg19.fasta
MMI     := $(REF).sr.mmi
CATALOG := results/warmup/homopolymers.tsv
CONFIG  := config/config.yaml

.PHONY: all warmup index align coverage metrics cohort popfreq classify ml figures notebooks test clean-main

all: coverage cohort classify

warmup:
	$(PY) src/warmup.py

index: $(MMI)
$(MMI): | $(REF)
	$(PY) src/align.py index

$(REF):
	@echo "Немає $(REF). Виконайте: git lfs pull && gzip -dk data/hg19.fasta.gz (або задайте DATA=...)"; exit 1

align: $(MAIN)/align_qc.tsv
$(MAIN)/align_qc.tsv: $(MMI) src/align.py
	$(PY) src/align.py map

coverage: $(MAIN)/coverage.tsv
$(MAIN)/coverage.tsv: $(MAIN)/align_qc.tsv src/coverage.py
	$(PY) src/coverage.py

metrics: $(MAIN)/hp_metrics.tsv
$(MAIN)/hp_metrics.tsv: $(MAIN)/align_qc.tsv $(CATALOG) src/hp_lengths.py $(CONFIG)
	$(PY) src/hp_lengths.py

cohort: $(MAIN)/cohort_ranking.tsv
$(MAIN)/cohort_ranking.tsv: $(MAIN)/hp_metrics.tsv src/cohort_stats.py $(CONFIG)
	$(PY) src/cohort_stats.py

# Потребує мережі лише при першому запуску; відповіді Ensembl кешуються в $(MAIN)/ensembl_cache.json.
popfreq: $(MAIN)/hp_population_variants.tsv
$(MAIN)/hp_population_variants.tsv: $(CATALOG) src/popfreq.py
	$(PY) src/popfreq.py

classify: $(MAIN)/variants_classified.tsv
$(MAIN)/variants_classified.tsv: $(MAIN)/hp_metrics.tsv $(MAIN)/hp_population_variants.tsv src/classify.py $(CONFIG)
	$(PY) src/classify.py

ml: results/ml/noise_model.txt
results/ml/hp_metrics_ml.tsv: $(MAIN)/align_qc.tsv src/ml_counts.py src/ml_features.py
	$(PY) src/ml_counts.py
results/ml/noise_model.txt: results/ml/hp_metrics_ml.tsv $(MAIN)/variants_classified.tsv $(MAIN)/hp_metrics.tsv \
                            src/ml_features.py src/ml_baseline.py src/ml_train.py $(CONFIG)
	$(PY) src/ml_train.py
	$(PY) src/ml_predict.py --bed $(DATA)/OncoPanel_Hotspot_210_Designed.bed -o results/ml/panel_predictions.tsv

figures: $(MAIN)/variants_classified.tsv $(MAIN)/cohort_ranking.tsv results/ml/noise_model.txt src/figures.py
	$(PY) src/figures.py

# Виконує нотбуки на готових таблицях (results/warmup, results/main) і зберігає виводи в них.
notebooks: figures
	$(PY) -m jupyter nbconvert --to notebook --execute --inplace notebooks/01_warmup.ipynb notebooks/02_main_task.ipynb notebooks/03_ml.ipynb

test:
	$(PY) -m pytest -q tests

clean-main:
	rm -f $(MAIN)/hp_metrics.tsv $(MAIN)/cohort_ranking.tsv $(MAIN)/homopolymer_hotspots.bed \
	      $(MAIN)/variants_classified.tsv $(MAIN)/variant_summary.tsv $(MAIN)/coverage.tsv $(MAIN)/sample_qc.tsv
