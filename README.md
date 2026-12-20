## ALT · Reviewing the results

[Offline jury report](results/ALT.html) · [20 charts in PNG and SVG](results/exhibits/)

Start with the [final results](notebooks/04_final_results.ipynb), [methods](METHODOLOGY.md) and [reproduction guide](REPRODUCIBILITY.md). See the [model comparison](notebooks/05_ml_v2_experiments.ipynb).

# ALT — Signal or Noise? Homopolymer Artifacts in a Cancer Sequencing Panel

Winter Omics Hackathon 2026 · Kyiv School of Economics · task by ALT

Ion Torrent reads often get the length of a homopolymer (`AAAAAA`) wrong by one or two bases. For every
homopolymer of a 210-amplicon panel and every one of 67 samples (38 tumor, 29 blood) we measure how often the
run length in the reads differs from hg19, rank the least stable regions, and classify every observed length
change as **noise**, **germline**, **somatic** or **unresolved**. A bonus model predicts noisy runs from sequence alone.

[Methods and sensitivity checks](METHODOLOGY.md)

<!-- SUMMARY-START -->

## Summary

- **Panel:** 1393 complete homopolymers ≥ 3 bp in 210 amplicons; 1370 measurable in ≥ 10 of 67 samples.
- **Non-reference fraction by run length:** median across ranked loci 0.6% at 3 bp, 9.7% at 6 bp, 32.8% at 8 bp, 96.0% at 14 bp.
- **Region reliability:** stable 1248, consistently unstable 58, quality sensitive 40, potentially unstable 24, insufficient coverage 23.
- **Classification of 158,306 observed length changes:** germline 1, noise 157,175, somatic 4, unresolved 1,126. Unresolved includes every low-coverage observation: low coverage is never called noise.
- **Candidate origins:** PTEN A6 +1 in blood VP_4251 → **germline** (Moderate; VAF 49.1%); IDH2 G3 +1 in tumor B340 → **somatic** (Low; VAF 13.6%); PIK3CA T6 -1 in tumor B340 → **somatic** (Low; VAF 13.1%); MET T4 +1 in tumor B340 → **somatic** (Low; VAF 12.0%); PIK3CA C5 -1 in tumor B340 → **somatic** (Low; VAF 8.6%). No matched normals are available. All four tumor candidates come from one QC-flagged sample.
- **Calibrated statistics (three null scenarios):** blocks with false BH hits 255/1290 with the plug-in background → 29/1290 with the calibrated one (known parameters: 10/1290).
- **Synthetic review retention:** 31% of 5% and 56% of 10% VAF signals retained; false calls 0.28%.
- **ML (bonus):** strand ρ 0.58 (3-mers 0.13), AUROC 0.75 for ≥ 5% noise in 3–5-mers; linear calibration misses 59.4% of unstable cases at 5%.

### Official results

| File                                                                                   | Contents                                                                 |
| -------------------------------------------------------------------------------------- | ------------------------------------------------------------------------ |
| [results/submission/hotspots.bed](results/submission/hotspots.bed)                     | Observed non-reference run lengths in the ALT example format             |
| [results/submission/regions.tsv](results/submission/regions.tsv)                       | Cohort statistics, rank, bootstrap CI and reliability category per locus |
| [results/submission/classification.tsv](results/submission/classification.tsv)         | Final-class counts and strongest call per allele                         |
| [results/submission/candidate_evidence.tsv](results/submission/candidate_evidence.tsv) | Evidence for selected candidates                                         |
| [notebooks/](notebooks/)                                                               | 01 warm-up · 02 main analysis · 03 machine learning (executed)           |

### Top-10 unstable homopolymers

|   # | Gene   | Run | Locus (hg19, 1-based) | Median | 95% CI      | Forward | Reverse | Category              |
| --: | ------ | --- | --------------------- | -----: | ----------- | ------- | ------: | --------------------- |
|   1 | ERBB4  | A14 | chr2:212578380        |  96.0% | 94.7%–96.9% | 100.0%  |   96.4% | consistently unstable |
|   2 | NPM1   | T13 | chr5:170837514        |  85.4% | 82.9%–88.1% | 81.8%   |  100.0% | consistently unstable |
|   3 | ERBB4  | T3  | chr2:212652764        |  47.3% | 46.0%–48.3% | 82.9%   |    0.6% | consistently unstable |
|   4 | ATM    | T8  | chr11:108204734       |  45.6% | 44.1%–48.0% | 35.4%   |   54.9% | consistently unstable |
|   5 | STK11  | G3  | chr19:1220545         |  43.5% | 42.4%–47.0% | 13.2%   |   70.7% | consistently unstable |
|   6 | ATM    | T8  | chr11:108204718       |  39.5% | 37.5%–40.4% | 42.5%   |   37.0% | consistently unstable |
|   7 | PDGFRA | G4  | chr4:55144124         |  37.9% | 36.4%–40.6% | 1.0%    |   84.1% | consistently unstable |
|   8 | FLT3   | G3  | chr13:28602369        |  36.2% | 35.4%–38.4% | 0.4%    |   65.7% | consistently unstable |
|   9 | KDR    | G3  | chr4:55955104         |  31.1% | 30.0%–32.8% | 0.1%    |   70.9% | consistently unstable |
|  10 | ATM    | T3  | chr11:108225625       |  28.5% | 27.0%–30.8% | 38.5%   |    3.0% | consistently unstable |

<!-- SUMMARY-END -->

## Reading the notebooks

1. [Catalogue](notebooks/01_warmup.ipynb) compares complete runs with the eight partial overlaps.
2. [Cohort](notebooks/02_main_task.ipynb) separates directional errors, sample QC and evidence for origin. The [case table](results/main_summary/case_review.tsv) uses BED starts. The ranking graph also uses zero-based BED starts.
3. [Prediction](notebooks/03_ml.ipynb) compares ranking at fixed review budgets. [Short-run results](results/ml/short_metrics.tsv) use averaged held-out scores. The residual experiment is exploratory and leaves the deployed model unchanged.

4. [ALT summary](notebooks/04_final_results.ipynb) checks the denominators, sample influence and simulated false calls.
5. [ML experiments](notebooks/05_ml_v2_experiments.ipynb) shows all 71 experiments and compares E61 and E82.

The prediction column `risk` now reports Low, Moderate, High or Very high predicted risk. Thresholds and numeric scores are unchanged. Rebuild the analysis panels with `make audit` using the saved sample tables and uncompressed reference. Run `make notebooks` to execute the notebooks.

## Quick start

Use `make recount` in a fresh private checkout for a full rerun including ML v2. Use `make jury-check` for existing results. See [reproduction instructions](REPRODUCIBILITY.md).

```sh
python3.13 -m venv .venv && .venv/bin/pip install -r requirements.txt
# Copy the private inputs into data/ first (see Input data below)
test -s data/hg19.fasta || gzip -dk data/hg19.fasta.gz
make quick                                      # rebuild audit and submission from cached tables, run tests
make recount                                    # fresh FASTQ, baseline models, ML v2 and jury package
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
notebooks/           01_warmup · 02_main_task · 03_ml · 04_final_results · 05_ml_v2_experiments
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

Git ignores the entire `data/` directory. Before running the analysis, copy the original inputs from authorized private storage into the following locations relative to the repository root. Preserve the original sample filenames.

```text
data/
  blood/*.fastq
  tumor/*.fastq
  hg19.fasta.gz
  hg19.fasta.fai
  OncoPanel_Hotspot_210_Designed.bed
  hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed
  Homopolymer_Hotspots_Example.bed
```

Run `gzip -dk data/hg19.fasta.gz` once to unpack the reference.
Skip decompression if data/hg19.fasta is already present.
Keep the human sequencing data in private storage.

- Reference genome: hg19
- Targeted panel: 210 amplicons
- Unique covered bases: 24,602
- Coordinate system: BED, zero-based, half-open
- Additional annotation: CHP2 hotspot regions

### Methodology

ALT clarified that the threshold includes 3 bp. The 967 triplets belong to the primary analysis.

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
calls are at most Moderate. A post-hoc rule caps signal confidence at Low when a sample QC warning
coincides with fewer than 30 local Q20 reads. `evidence_flags` lists every reason. Low coverage is never called noise.

[candidate_evidence.tsv](results/main_summary/candidate_evidence.tsv) lists selected candidates with the
exact-flank VAF, the alignment VAF, Q20 support, background, q-value, class, confidence and main limitation,
including signals seen by one method only.

### Interpretation

- The ranking measures disagreement with hg19. Technical error and biological variation both contribute.
  The 14 bp and 13 bp groups each contain just one locus. Their high rates warrant review of ERBB4 and
  NPM1 individually, particularly given the population length alleles at these loci.
- PTEN A6 +1 in blood has 195/397 supporting reads across both directions, compatible with heterozygosity.
  The nine-base flanks are ambiguous and no reads pass the local Q20 filter. Origin remains unconfirmed.
- B340 has 67 outlier loci among 1,254 eligible sites. IDH2 and MET have zero alternate observations
  among 176 and 132 Q20 reads respectively. IDH2 also differs between exact flanks (13.6%) and
  alignment (40.2%). These are low-confidence candidates. The cluster alone cannot establish MSI status.

### Do the two PIK3CA deletions occur together?

[Joint FASTQ counts](results/main_summary/pik3ca_joint.tsv) use exact nine-base flanks at both sites
on the same read in genomic order. Only reads with an unambiguous orientation and unique matches qualify.
The C5 and T6 columns count one-base deletions. Other lengths count as absence of that specific deletion.

| Group        | Joint depth | Both deletions | Fraction | Expected count under independence |
| ------------ | ----------: | -------------: | -------: | --------------------------------: |
| B340         |       1,176 |             20 |    1.70% |                             10.97 |
| Other tumors |      97,945 |            391 |    0.40% |                             91.72 |
| Blood        |      19,554 |             85 |    0.43% |                             19.01 |

In B340, 71 reads carry only the C5 deletion, 121 only the T6 deletion and 964 neither.
Both deletions occur on four forward and sixteen reverse reads. The higher joint fraction in B340
also reflects higher marginal deletion rates. For each sample and direction, the independence
benchmark is the product of the two deletion counts divided by joint depth, then summed across strata.
Co-occurrence exceeds this benchmark in all three groups. Shared support alone is weak evidence for a
tumor-specific haplotype. This post-hoc comparison uses pooled reads, without assuming independent
molecules or matched controls. Reproduce with `make paired-review` (also included in `make validation`).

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
  `pred_noise` and the risk classes (low < 2%, moderate < 5%, high < 15%, very high ≥ 15%) use the calibrated
  value, `pred_noise_raw` keeps the uncalibrated ranking. Linear calibration lowers ECE from 0.0067 to 0.0014
  but raises MAE from 0.0094 to 0.0118. At 5%, missed positives change from 59.7% to 59.4%.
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
