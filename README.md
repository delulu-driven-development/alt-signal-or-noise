# ALT — Signal or Noise? Homopolymer Artifacts in a Cancer Sequencing Panel

Winter Omics Hackathon 2026 · Kyiv School of Economics · task by ALT

Ion Torrent reads often get the length of a homopolymer (`AAAAAA`) wrong by one or two bases. For every
homopolymer of a 210-amplicon panel and every one of 67 samples (38 tumor, 29 blood) we measure how often the
run length in the reads differs from hg19, rank the least stable regions, and classify every observed length
change as **noise**, **germline**, **somatic** or **unresolved**. A bonus model predicts noisy runs from sequence alone.

<!-- SUMMARY-START -->

## Summary

- **Panel:** 1393 complete homopolymers ≥ 3 bp in 210 amplicons; 1370 measurable in ≥ 10 of 67 samples.
- **Noise grows with run length:** median wrong-length reads 0.6% at 3 bp, 9.7% at 6 bp, 32.8% at 8 bp, 96.0% at 14 bp.
- **Region reliability:** stable 1248, consistently unstable 58, quality sensitive 40, potentially unstable 24, insufficient coverage 23.
- **Classification of 158,306 observed length changes:** germline 1, noise 157,175, somatic 4, unresolved 1,126. Unresolved includes every low-coverage observation: low coverage is never called noise.
- **Calls:** PTEN A6 +1 in blood VP_4251 → **germline** (Moderate; VAF 49.1%); IDH2 G3 +1 in tumor B340 → **somatic** (Low; VAF 13.6%); PIK3CA T6 -1 in tumor B340 → **somatic** (Moderate; VAF 13.1%); MET T4 +1 in tumor B340 → **somatic** (Low; VAF 12.0%); PIK3CA C5 -1 in tumor B340 → **somatic** (Moderate; VAF 8.6%). Origin is predicted: the cohort has no matched normals.
- **Calibrated statistics (three null scenarios):** blocks with false BH hits 255/1290 with the plug-in background → 29/1290 with the calibrated one (known parameters: 10/1290).
- **Detection limit (synthetic):** 31% of 5% and 56% of 10% VAF signals retained; false calls 0.28%.
- **ML (bonus):** strand ρ 0.58 (3-mers 0.13), AUROC 0.75 for ≥ 5% noise in 3–5-mers; linear calibration cuts ECE 0.0067 → 0.0014.

### Official results

| File                                                                                   | Contents                                                                 |
| -------------------------------------------------------------------------------------- | ------------------------------------------------------------------------ |
| [results/submission/hotspots.bed](results/submission/hotspots.bed)                     | Observed non-reference run lengths in the ALT example format             |
| [results/submission/regions.tsv](results/submission/regions.tsv)                       | Cohort statistics, rank, bootstrap CI and reliability category per locus |
| [results/submission/classification.tsv](results/submission/classification.tsv)         | Final-class counts and strongest call per allele                         |
| [results/submission/candidate_evidence.tsv](results/submission/candidate_evidence.tsv) | Evidence for selected candidates                                         |
| [notebooks/](notebooks/)                                                               | 01 warm-up · 02 main analysis · 03 machine learning (executed)           |

### Top-10 unstable homopolymers

|   # | Gene   | Run | Locus (hg19, 1-based) | Median | 95% CI      | Mean ± SD     |   CV | Category              |
| --: | ------ | --- | --------------------- | -----: | ----------- | ------------- | ---: | --------------------- |
|   1 | ERBB4  | A14 | chr2:212578380        |  96.0% | 94.7%–96.9% | 94.7% ± 4.1%  | 0.04 | consistently unstable |
|   2 | NPM1   | T13 | chr5:170837514        |  85.4% | 82.9%–88.1% | 84.5% ± 5.8%  | 0.07 | consistently unstable |
|   3 | ERBB4  | T3  | chr2:212652764        |  47.3% | 46.0%–48.3% | 46.5% ± 9.0%  | 0.19 | consistently unstable |
|   4 | ATM    | T8  | chr11:108204734       |  45.6% | 44.1%–48.0% | 46.3% ± 7.0%  | 0.15 | consistently unstable |
|   5 | STK11  | G3  | chr19:1220545         |  43.5% | 42.4%–47.0% | 47.0% ± 13.7% | 0.29 | consistently unstable |
|   6 | ATM    | T8  | chr11:108204718       |  39.5% | 37.5%–40.4% | 39.3% ± 5.0%  | 0.13 | consistently unstable |
|   7 | PDGFRA | G4  | chr4:55144124         |  37.9% | 36.4%–40.6% | 35.3% ± 8.3%  | 0.24 | consistently unstable |
|   8 | FLT3   | G3  | chr13:28602369        |  36.2% | 35.4%–38.4% | 36.8% ± 6.8%  | 0.18 | consistently unstable |
|   9 | KDR    | G3  | chr4:55955104         |  31.1% | 30.0%–32.8% | 32.3% ± 5.8%  | 0.18 | consistently unstable |
|  10 | ATM    | T3  | chr11:108225625       |  28.5% | 27.0%–30.8% | 28.7% ± 8.1%  | 0.28 | consistently unstable |

<!-- SUMMARY-END -->

## Quick start

```sh
python -m venv .venv && .venv/bin/pip install -r requirements.txt
git lfs pull && gzip -dk data/hg19.fasta.gz     # keep the uncompressed reference in data/
make all DATA=data                              # the complete analysis, ~1 h on 16 cores
make test                                       # pytest (python -m pytest -q tests)
```

| Target                   | What it runs                                                                                     | Output                           |
| ------------------------ | ------------------------------------------------------------------------------------------------ | -------------------------------- |
| `make warmup`            | homopolymer catalogue (`src/warmup/catalog.py`)                                                  | `results/warmup/`                |
| `make main`              | primary analysis: exact-flank counts, background screen, ranking (`src/main/run.py`)             | `results/main/` (private)        |
| `make alignment`         | independent BAM-based measurement (minimap2 via `mappy`)                                         | `results/alignment/` (private)   |
| `make validation`        | evidence reconciliation and BAM check, final classes, null calibration, false-negative benchmark | `results/main_summary/`          |
| `make ml`                | noise model, nested validation, calibration, panel predictions                                   | `results/ml/`                    |
| `make figures notebooks` | figures and executed notebooks                                                                   | `results/figures/`, `notebooks/` |
| `make submission`        | jury files and the summary block of this README                                                  | `results/submission/`            |
| `make bio`               | optional biological consequence layer; `make all BIO=0` skips it                                 | `results/bio_annotation/`        |
| `make all`               | everything above, in dependency order, then the tests                                            |                                  |

A step whose outputs are newer than its inputs is skipped. No external binaries are needed: alignment uses
minimap2 through `mappy`; sorting and indexing use the samtools code bundled in `pysam`.

## Repository layout

```text
results/
├── warmup/          homopolymer catalogue (1,393 complete runs)
├── main/            primary analysis per sample (private repository only)
├── main_summary/    official aggregate tables: regions, alleles, final classes, evidence, calibration
├── alignment/       independent BAM-based measurement and ML inputs (private; public annotation caches kept)
├── ml/              noise model, validation and calibration
├── figures/         warmup/ · main/ · ml/ · validation/
└── submission/      hotspots.bed · regions.tsv · classification.tsv · candidate_evidence.tsv
notebooks/           01_warmup · 02_main_task · 03_ml (executed)
src/                 analysis code, one package per stage; run with python -m src.<stage>.<module>
├── shared/          paths, config, inputs and plot style used by every stage
├── warmup/          homopolymer catalogue
├── main/            primary analysis: counting, background screen, ranking, review, workbook
├── alignment/       BAM-based measurement: alignment, coverage, run lengths, gnomAD, classification
├── validation/      evidence reconciliation, final classes, null calibration, FN benchmark
├── ml/              noise model: features, training, validation, calibration, prediction
├── bio/             optional biological consequence layer
└── submission/      jury files and the review archive
tests/               pytest suite
```

<!-- ALT-WARMUP-START -->

## Warm-up

### Objective

Identify all homopolymers of at least three identical
nucleotides within the targeted sequencing panel and
rank them by length.

### Input data

The FASTQ files and compressed hg19 reference use Git LFS. After cloning,
install Git LFS and run these commands from the repository root.

```sh
git lfs install --local
git lfs pull
gzip -dk data/hg19.fasta.gz
```

Skip decompression if data/hg19.fasta is already present.
Keep the human sequencing data in private storage.

- Reference genome: hg19
- Targeted panel: 210 amplicons
- Unique covered bases: 24,602
- Coordinate system: BED, zero-based, half-open
- Additional annotation: CHP2 hotspot regions

### Methodology

A homopolymer is defined as a maximal continuous run
of at least three identical A, C, G or T nucleotides
within the covered panel intervals.

Overlapping and adjacent intervals are merged before
analysis to avoid duplicate counting.

Results are ranked by descending full reference length using
dense ranking. Ties are ordered by chromosome and position.

### Results

The 210 amplicons cover 24,602 bases. All contain at least one primary run.
The catalogue contains 1,393 runs across 50 gene labels and 20 chromosomes.
The reference length determines the rank. A maximal run must fit within one amplicon.

| Full length (bp) | 3   | 4   | 5   | 6   | 7   | 8   | 13  | 14  |
| ---------------- | --- | --- | --- | --- | --- | --- | --- | --- |
| Primary runs     | 967 | 295 | 93  | 23  | 9   | 4   | 1   | 1   |

A run that touches an endpoint qualifies only if it ends there in hg19.
The independent groupby scan verifies all 1,393 intervals against the BED and reference.

### Reproduction

Install dependencies:

<<<<<<< HEAD

- **Межі амплікона.** Якщо повтор продовжується за межами амплікона в hg19, його виключаємо повністю, навіть коли всередині є три або більше однакових основ. Повний повтор може починатися чи закінчуватися точно на межі. Фрагменти різних ампліконів не об’єднуємо.
- **Координати.** BED і внутрішні таблиці рахують з 0 (полуінтервал `[start, end)`). VCF, gnomAD і dbSNP рахують з 1. Перерахунок робиться лише через `src/utils/genome.py`.
- **Дублікати не прибираємо.** В ампліконному секвенуванні однакові риди — норма.
- **Довжину гомополімера рахуємо безпосередньо в риді**, а не за позицією індела в CIGAR. Враховуються лише риди, що повністю перекривають гомополімер із «якорем» ≥ N баз з кожного боку (N задається в `config.yaml`).
- **Пороги** (мінімальна глибина, межі VAF, рівень значущості) зберігаються лише в `config/config.yaml`, не в коді.
- # **Таблиці** читаються й записуються через `src/utils/io.py`, щоб схема колонок була однакова в усіх скриптах.
      python -m pip install -r requirements.txt

Run:

    python -m src.warmup.catalog

### Outputs

The complete catalogue is available as CSV, TSV and XLSX in results/warmup.
All downstream steps use the same intervals.

### Limitations

The warm-up characterizes reference sequence features.
It does not establish sequencing error rates or
clinical significance.

<!-- ALT-WARMUP-END -->

## Main analysis

### Measurement

A read counts for a locus only if it contains both exact 9-base hg19 flanks with an uninterrupted run between
them; the observed run length is read directly from the sequence, not from the position of an indel in the
CIGAR string (aligners place homopolymer indels anywhere in the run). Each read counts once per locus in
either orientation. Depth is the number of such reads. Duplicates are not removed (amplicon data).
Sensitivity checks repeat the count with 7-base flanks and with Q20 bases only.

| Stage                                             | Modules                                                                                                              |
| ------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------- |
| Inputs and read counting                          | [inputs](src/shared/inputs.py), [counting](src/main/counting.py)                                                     |
| Measurements and population annotation            | [observations](src/main/observations.py), [annotations](src/main/annotations.py)                                     |
| Background screen                                 | [screening](src/main/screening.py)                                                                                   |
| Ranking, bootstrap, reliability categories        | [cohort](src/main/cohort.py), [stability](src/main/stability.py)                                                     |
| Candidate review (local haplotype alignment, Q20) | [review](src/main/review.py)                                                                                         |
| Evidence reconciliation, BAM check                | [finalize](src/validation/finalize.py), [evidence](src/main/evidence.py), [bam_review](src/validation/bam_review.py) |
| Final classes: detection → origin                 | [final_calls](src/validation/final_calls.py)                                                                         |

### Cohort statistics and ranking

For each sample, the non-reference fraction is the share of usable reads whose run length differs from hg19
(samples with ≥ 30 usable reads). Per locus, `regions.tsv` reports the median (ranking key: one vote per
sample, robust to the few carriers of a real variant), mean, SD, CV, MAD, IQR and P90, tissue and read-direction
medians, a bootstrap 95% interval of the median and rank (1,000 within-tissue resamples), and the 7-base-flank,
Q20, depth ≥ 50 and flagged-sample-excluded medians. CV is undefined at a zero mean and flagged
(`cv_unstable`) when the mean is below 1%. A locus is ranked with ≥ 10 eligible samples.

`region_category` turns this into a reliability call (threshold 5% wrong-length reads):

| Category                | Rule                                                                           |
| ----------------------- | ------------------------------------------------------------------------------ |
| `consistently_unstable` | bootstrap 95% CI of the median lies above 5%                                   |
| `potentially_unstable`  | the CI reaches 5%, its lower bound does not                                    |
| `quality_sensitive`     | unstable overall, but below 5% when only Q20 bases count (and at least halved) |
| `stable`                | the whole CI lies below 5%                                                     |
| `insufficient_coverage` | fewer than ten samples with ≥ 30 usable reads                                  |

Long runs (≥ 7 bp) rarely have spanning reads with all-Q20 bases; their Q20 check is not possible and is noted
in `category_note`.

### Background model

For each observed alternate length, a beta-binomial background is fitted from the other samples of the
**same tissue** (blood and tumor come from different runs; blood is about twice as noisy), leaving out the
tested sample, including zero counts, after trimming high outliers. Plug-in moments from ~10–35 peers are
sensitive to estimation error in small samples. The screen therefore
uses a **predictive dispersion**: the per-locus dispersion is shrunk upwards towards the pooled dispersion of
the same tissue and run length (empirical Bayes, 40 pseudo-samples, never lowered) and inflated by the sampling
variance of the estimated mean. Tests run at depth ≥ 100 with ≥ 5 supporting reads; Benjamini–Hochberg
correction over the whole family (skipped eligible tests count as p = 1). See
[null_calibration.tsv](results/main_summary/null_calibration.tsv).

### Classification: detection first, origin second

[final_calls.py](src/validation/final_calls.py) answers two separate questions for every observation
(sample × homopolymer × observed length):

**1. Detection — is it different from the technical background?**

| Status          | Rule                                                                                                                                                                         | Final class |
| --------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------- |
| background      | within the same-tissue background (or depth 30–99 without a tail signal)                                                                                                     | noise       |
| strand_artifact | significant, but the excess is on one read direction: VAF ratio > 3× (Fisher p < 0.01), or one direction significant (p < 0.001) while the other is at background (p ≥ 0.05) | noise       |
| insufficient    | depth < 30, fewer than ten peers, or < 20 reads on one direction                                                                                                             | unresolved  |
| weak_signal     | borderline BH (q 0.01–0.05), depth 30–99 tail test, or VAF < 3%                                                                                                              | unresolved  |
| high_background | significant at a locus whose own noise is ≥ 30%                                                                                                                              | unresolved  |
| signal          | BH q < 0.01, VAF ≥ 3%, support on both directions                                                                                                                            | → origin    |

**2. Origin of a detected signal** (no matched normals: germline and somatic are predicted classes)

| Class      | Evidence                                                                                                                                                                                                                                                                                               |
| ---------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| germline   | blood at VAF 30–70% or ≥ 85%; or a common population allele (AF ≥ 1%); or carried at ≥ 20% by other blood samples                                                                                                                                                                                      |
| somatic    | tumor, excess ≥ 3 pp over background, ≥ 5 clean blood controls, no population flag; a tumor VAF ≥ 30% outside the germline bands (35–65%, ≥ 85%) is kept as a low-confidence somatic call rather than excluded. With a confirmed pair (`ALT_PAIRS`), zero support in the matched normal at depth ≥ 100 |
| unresolved | conflicting population sources, germline-compatible tumor VAF without other evidence, blood signals outside germline VAF (mosaicism/CHIP), too few controls, too small an excess                                                                                                                       |

**Confidence** is graded separately for the signal and for its origin (High / Moderate / Low / Insufficient);
`confidence` is the weaker of the two. Signal confidence drops with missing or contradicting Q20 support,
exact-flank vs alignment VAF differing > 2×, a sample QC warning or an ambiguous hg19 locus. Unpaired somatic
calls are at most Moderate. `evidence_flags` lists every reason. Low coverage is never called noise.

[candidate_evidence.tsv](results/main_summary/candidate_evidence.tsv) lists selected candidates with the
exact-flank VAF, the alignment VAF, Q20 support, background, q-value, class, confidence and main limitation,
including signals seen by one method only.

### Interpretation

- Homopolymer length errors are overwhelmingly technical and predictable: noise rises steeply with run length,
  deletions outnumber insertions, and runs ≥ 8 bp are beyond reliable indel calling on this chemistry.
- The main trap is single-direction artifacts: some G4 runs lose a base on one read direction in most reads,
  so their total VAF looks like a heterozygous variant. They are noise.
- ERBB4 A14 and NPM1 T13 mix machine error with real population length alleles (gnomAD v2.1 genomes).
- The PTEN A6 insertion in a blood sample (ClinVar pathogenic allele, ~50% VAF on both directions) is a
  germline call that needs orthogonal confirmation before any clinical use.
- The tumor calls cluster in one sample with an outlier burden; two PIK3CA deletions share reads and are not
  independent; MET has no Q20 support. Together this suggests, but does not establish, mismatch-repair
  deficiency (test MSI status).

## Independent validation

- **Alignment-based measurement** (`make alignment`, [align.py](src/alignment/align.py), [hp_lengths.py](src/alignment/hp_lengths.py)):
  minimap2 alignments, run length between aligned 2-base anchors, the same catalogue. Locus instability agrees
  with the exact-flank measurement; per-observation VAFs are joined into the evidence table.
- **FASTQ recount and BAM overlap** (`python -m src.validation.finalize --bam`): every reviewed record is recounted from
  FASTQ and placed against primary alignments.
- **Ranking stability**: bootstrap intervals, Q20, 7-base flanks, depth ≥ 50 and excluding flagged samples
  (notebook 02, section 6; [Q20 ranks](results/figures/main/09_q20.png)).

## Statistical validation

- **Null calibration** ([sensitivity.py](src/validation/sensitivity.py)): one null alternate length per locus on the
  observed depth matrices, three null scenarios, five repeats per tissue, blocks of 32 loci. Compares known
  parameters, the plug-in background and the calibrated predictive background
  ([figure](results/figures/main/10_null.png)).
- **False-negative benchmark** ([filter_benchmark.py](src/validation/filter_benchmark.py)): VAF 0–80%, depth 30–2,000,
  a 0.4% control and measured tumor backgrounds for 3–7 bp runs, balanced and asymmetric read directions and one-direction artifacts,
  scored with the same detection → origin classification. Reports sensitivity, false-negative rate, false
  calls, precision at 1% prevalence and review workload
  ([fn_metrics.tsv](results/main_summary/fn_metrics.tsv), [figure](results/figures/validation/fn_sensitivity.png)).
  Synthetic: no claims about patient-level accuracy.

## Bonus · predicting noise from sequence

[Notebook](notebooks/03_ml.ipynb) · [cross-validation](results/ml/cv_metrics.tsv) · [nested validation](results/ml/nested_metrics.tsv) · [calibration](results/ml/calibration_metrics.tsv) · [panel predictions](results/ml/panel_predictions.tsv)

- **Why per strand.** Features follow the read direction so each strand has its own preceding context.
- **Model.** `logit(noise per strand) = a + b · length + LightGBM(context)`, nine sequence features (run base,
  adjacent bases and repeats, local GC, previous run), no sample measurements, so it applies to a panel before
  sequencing. The locus prediction is the mean of the two strands.
- **Coverage.** Predictions cover all 1,393 loci. Of 1,393 complete loci, 1,392 have an eligible tumor target for cross-validation. PDGFRA C3 (chr4:55141051, BED) has a maximum tumor depth of six aligned reads, below the 30-read minimum.
- **Validation.** GroupKFold by amplicon (both strands and every observation of an amplicon held out together),
  three repeats; five further split seeds; nested CV with inner tuning; amplicon bootstrap intervals.
- **Calibration** ([calibration.py](src/ml/calibration.py)): the raw locus prediction can underestimate noise. Four calibrators were compared with nested, amplicon-grouped validation (inner OOF
  fit, outer evaluation): none, linear, logit-linear and isotonic. The lowest expected calibration error wins;
  `pred_noise` and the risk classes (reliable < 2%, moderate < 5%, risky < 15%, unreliable) use the calibrated
  value, `pred_noise_raw` keeps the uncalibrated ranking.
- **Use.** `python -m src.ml.predict --bed new_panel.bed -o predictions.tsv`, or
  `NoiseModel.load().predict_sequence("...")`.
- **Limits.** One panel and one chemistry; the model explains part of the strand-specific noise of short runs.
  The true flow order and primer sequences (not in the FASTQ) would allow a full flowgram simulation.

## Biological impact (optional layer)

A downstream-only layer (`python -m src.bio.annotation`, off switch in `config/bio_annotation.yaml`) tells
what each length change would do _if it were real_. It annotates every locus × Ensembl GRCh37 transcript
(GENCODE 19 gene set) × observed length.

- **Method.** Rebuild transcripts from hg19, compare coding sequences with Ensembl and compare predicted consequences with VEP. The [validation summary](results/bio_annotation/summary.tsv) reports coverage and concordance.
- **Does not change the analysis:** it reads `results/main_summary/` and writes tables to
  `results/bio_annotation/` and a [figure](results/figures/bio/01_biological_context.png). The calls, classes and ranks are identical with it on or off.

## Limitations

- No matched normals: germline and somatic are predicted classes. Set `ALT_PAIRS` to a TSV with `tumor` and
  `blood` columns of full FASTQ stems if pairing is confirmed; the matched normal then decides origin.
- Thresholds are exploratory; the calibrated background is validated on simulations, not on labelled data.
- Exact-flank counting loses reads with an error inside a flank and runs whose flanks contain another run;
  alignment-based counting is used as an independent check, not as ground truth.
- Population annotation: gnomAD v2.1 (exomes + genomes) cache, UCSC snp151Common and an archived dbSNP/gnomAD
  snapshot; conflicting sources are flagged and left unresolved. A missing frequency does not prove rarity.
  > > > > > > > 17a667687e6f9fe26365800181b14648f5193d29
