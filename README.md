# ALT — Signal or Noise? Homopolymer Artifacts in a Cancer Sequencing Panel

Winter Omics Hackathon 2026 · Kyiv School of Economics · task by ALT

Ion Torrent reads often get the length of a homopolymer (`AAAAAA`) wrong by one or two bases. For every
homopolymer of a 210-amplicon panel and every one of 67 samples (38 tumor, 29 blood) we measure how often the
run length in the reads differs from hg19, rank the least stable regions, and classify every observed length
change as **noise**, **germline**, **somatic** or **unresolved**. A bonus model predicts noisy runs from sequence alone.

<!-- SUMMARY-START -->
<!-- SUMMARY-END -->

## Quick start

```sh
python -m venv .venv && .venv/bin/pip install -r requirements.txt
git lfs pull && gzip -dk data/hg19.fasta.gz     # or put hg19.fasta, tumor/, blood/ and the BED files in data/raw
make all DATA=data/raw                          # the complete analysis, ~1 h on 16 cores
make test                                       # pytest (python -m pytest -q tests)
```

| Target | What it runs | Output |
|---|---|---|
| `make warmup` | homopolymer catalogue (`src/warmup.py`) | `results/warmup/` |
| `make main` | primary analysis: exact-flank counts, background screen, ranking (`src/main.py`) | `results/main/` (private) |
| `make alignment` | independent BAM-based measurement (minimap2 via `mappy`) | `results/alignment/` (private) |
| `make validation` | evidence reconciliation and BAM check, final classes, null calibration, false-negative benchmark | `results/main_summary/` |
| `make ml` | noise model, nested validation, calibration, panel predictions | `results/ml/` |
| `make figures notebooks` | figures and executed notebooks | `results/figures/`, `notebooks/` |
| `make submission` | jury files, slides, the summary block of this README | `results/submission/` |
| `make all` | everything above, in dependency order, then the tests | |

A step whose outputs are newer than its inputs is skipped. No external binaries are needed: alignment uses
minimap2 through `mappy`; sorting and indexing use the samtools code bundled in `pysam`.

## Repository layout

```text
results/
├── warmup/          homopolymer catalogue (430 primary + 18 edge runs)
├── main/            primary analysis per sample (private, gitignored)
├── main_summary/    official aggregate tables: regions, alleles, final classes, evidence, calibration
├── alignment/       independent BAM-based measurement and ML inputs (private; public annotation caches kept)
├── ml/              noise model, validation and calibration
├── figures/         warmup/ · main/ · ml/ · validation/
└── submission/      hotspots.bed · regions.tsv · classification.tsv · candidate_evidence.tsv · presentation.pdf
notebooks/           01_warmup · 02_main_task · 03_ml (executed)
src/                 analysis code (see the module table in each section)
tests/               pytest suite
```

<!-- ALT-WARMUP-START -->
## Warm-up

### Objective

Identify all homopolymers longer than three identical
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
of at least four identical A, C, G or T nucleotides
within the covered panel intervals.

Overlapping and adjacent intervals are merged before
analysis to avoid duplicate counting.

Results are ranked by descending full reference length using
dense ranking. Ties are ordered by chromosome and position.

### Results

| Metric                            |  Value |
| --------------------------------- | -----: |
| Amplicons                         |    210 |
| Covered bases                     | 24,602 |
| Homopolymers                      |    430 |
| Amplicons containing homopolymers |    191 |
| Chromosomes represented           |     20 |
| Distinct gene labels              |     50 |
| Minimum length                    |      4 |
| Maximum length                    |     14 |
| Mean length                       |   4.49 |
| Median length                     |      4 |
| Boundary observations             |     13 |
| Runs continuing outside panel     |      4 |

### Length distribution

| Length | Count |
| -----: | ----: |
|      4 |   295 |
|      5 |    95 |
|      6 |    24 |
|      7 |     9 |
|      8 |     5 |
|     13 |     1 |
|     14 |     1 |

### Boundary handling

Require at least four consecutive bases inside the panel.
Report start, end, sequence, length and full_length for the complete hg19 run.
The in_panel_start, in_panel_end and in_panel_length columns preserve the
covered interval. The crosses_edge flag marks runs extending outside it.

Thirteen reported homopolymers touch panel boundaries.
Four of them continue outside the covered intervals.

An additional 18 boundary observations were identified
during alternative verification. Their full genomic
length was at least four bases, while only one to three
bases occurred inside the panel.

These observations were excluded from the primary
result according to the in-panel length definition.

### Gene annotation

Gene labels were inferred from CHP2 hotspot region
names at the amplicon level.

All 430 records have populated gene labels.
The resulting labels have not been independently
validated against GENCODE or RefSeq.

### Validation

An alternative implementation using groupby instead
of regular expressions reproduced all 430 records.

| Validation metric             | Result |
| ----------------------------- | -----: |
| Unique matching records       |    430 |
| Missing records               |      0 |
| Additional records            |      0 |
| Sequence or length mismatches |      0 |
| Boundary flag mismatches      |      0 |

Both implementations used pyfaidx for reference access.
The alternative verification therefore establishes
algorithmic agreement with a shared FASTA dependency.

### Reproduction

Install dependencies:

    python -m pip install -r requirements.txt

Run:

    python src/warmup.py

### Outputs

Each set in results/warmup is exported as CSV, TSV and XLSX.
Ranks are computed separately within each set by full reference length.

- homopolymers: 430 runs with at least four bases in the panel.
- homopolymers_additional: 18 other runs with at least four bases on hg19
  but only one to three inside the panel. The reason column explains each case.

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

| Stage | Modules |
|---|---|
| Inputs and read counting | [inputs](src/inputs.py), [counting](src/counting.py) |
| Measurements and population annotation | [observations](src/observations.py), [annotations](src/annotations.py) |
| Background screen | [screening](src/screening.py) |
| Ranking, bootstrap, reliability categories | [cohort](src/cohort.py), [stability](src/stability.py) |
| Candidate review (local haplotype alignment, Q20) | [review](src/review.py) |
| Evidence reconciliation, BAM check | [finalize](src/finalize.py), [evidence](src/evidence.py), [bam_review](src/bam_review.py) |
| Final classes: detection → origin | [final_calls](src/final_calls.py) |
| Exports, Excel, aggregate tables, submission | [report](src/report.py), [workbook](src/workbook.py), [summary](src/summary.py), [submission](src/submission.py), [presentation](src/presentation.py) |

### Cohort statistics and ranking

For each sample, the non-reference fraction is the share of usable reads whose run length differs from hg19
(samples with ≥ 30 usable reads). Per locus, `regions.tsv` reports the median (ranking key: one vote per
sample, robust to the few carriers of a real variant), mean, SD, CV, MAD, IQR and P90, tissue and read-direction
medians, a bootstrap 95% interval of the median and rank (1,000 within-tissue resamples), and the 7-base-flank,
Q20, depth ≥ 50 and flagged-sample-excluded medians. CV is undefined at a zero mean and flagged
(`cv_unstable`) when the mean is below 1%. A locus is ranked with ≥ 10 eligible samples.

`region_category` turns this into a reliability call (threshold 5% wrong-length reads):

| Category | Rule |
|---|---|
| `consistently_unstable` | bootstrap 95% CI of the median lies above 5% |
| `potentially_unstable` | the CI reaches 5%, its lower bound does not |
| `quality_sensitive` | unstable overall, but below 5% when only Q20 bases count (and at least halved) |
| `stable` | the whole CI lies below 5% |
| `insufficient_coverage` | fewer than ten samples with ≥ 30 usable reads |

Long runs (≥ 7 bp) rarely have spanning reads with all-Q20 bases; their Q20 check is not possible and is noted
in `category_note`.

### Background model

For each observed alternate length, a beta-binomial background is fitted from the other samples of the
**same tissue** (blood and tumor come from different runs; blood is about twice as noisy), leaving out the
tested sample, including zero counts, after trimming high outliers. Plug-in moments from ~10–35 peers are
anti-conservative: in a null simulation they produced false BH hits in 21 of 140 blocks. The screen therefore
uses a **predictive dispersion**: the per-locus dispersion is shrunk upwards towards the pooled dispersion of
the same tissue and run length (empirical Bayes, 40 pseudo-samples, never lowered) and inflated by the sampling
variance of the estimated mean. Tests run at depth ≥ 100 with ≥ 5 supporting reads; Benjamini–Hochberg
correction over the whole family (skipped eligible tests count as p = 1). See
[null_calibration.tsv](results/main_summary/null_calibration.tsv).

### Classification: detection first, origin second

[final_calls.py](src/final_calls.py) answers two separate questions for every observation
(sample × homopolymer × observed length):

**1. Detection — is it different from the technical background?**

| Status | Rule | Final class |
|---|---|---|
| background | within the same-tissue background (or depth 30–99 without a tail signal) | noise |
| strand_artifact | significant, but the excess is on one read direction: VAF ratio > 3× (Fisher p < 0.01), or one direction significant (p < 0.001) while the other is at background (p ≥ 0.05) | noise |
| insufficient | depth < 30, fewer than ten peers, or < 20 reads on one direction | unresolved |
| weak_signal | borderline BH (q 0.01–0.05), depth 30–99 tail test, or VAF < 3% | unresolved |
| high_background | significant at a locus whose own noise is ≥ 30% | unresolved |
| signal | BH q < 0.01, VAF ≥ 3%, support on both directions | → origin |

**2. Origin of a detected signal** (no matched normals: germline and somatic are predicted classes)

| Class | Evidence |
|---|---|
| germline | blood at VAF 30–70% or ≥ 85%; or a common population allele (AF ≥ 1%); or carried at ≥ 20% by other blood samples |
| somatic | tumor, excess ≥ 3 pp over background, ≥ 5 clean blood controls, no population flag; a tumor VAF ≥ 30% outside the germline bands (35–65%, ≥ 85%) is kept as a low-confidence somatic call rather than excluded. With a confirmed pair (`ALT_PAIRS`), zero support in the matched normal at depth ≥ 100 |
| unresolved | conflicting population sources, germline-compatible tumor VAF without other evidence, blood signals outside germline VAF (mosaicism/CHIP), too few controls, too small an excess |

**Confidence** is graded separately for the signal and for its origin (High / Moderate / Low / Insufficient);
`confidence` is the weaker of the two. Signal confidence drops with missing or contradicting Q20 support,
exact-flank vs alignment VAF differing > 2×, a sample QC warning or an ambiguous hg19 locus. Unpaired somatic
calls are at most Moderate. `evidence_flags` lists every reason. Low coverage is never called noise.

[candidate_evidence.tsv](results/main_summary/candidate_evidence.tsv) lists every non-noise signal with the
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

- **Alignment-based measurement** (`make alignment`, [align.py](src/align.py), [hp_lengths.py](src/hp_lengths.py)):
  minimap2 alignments, run length between aligned 2-base anchors, the same catalogue. Locus instability agrees
  with the exact-flank measurement; per-observation VAFs are joined into the evidence table.
- **FASTQ recount and BAM overlap** (`python -m src.finalize --bam`): every reviewed record is recounted from
  FASTQ and placed against primary alignments.
- **Ranking stability**: bootstrap intervals, Q20, 7-base flanks, depth ≥ 50 and excluding flagged samples
  (notebook 02, section 6; [Q20 ranks](results/figures/main/09_q20.png)).

## Statistical validation

- **Null calibration** ([sensitivity.py](src/sensitivity.py)): one null alternate length per locus on the
  observed depth matrices, three null scenarios, five repeats per tissue, blocks of 32 loci. Compares known
  parameters, the plug-in background and the calibrated predictive background
  ([figure](results/figures/main/10_null.png)).
- **False-negative benchmark** ([filter_benchmark.py](src/filter_benchmark.py)): VAF 0–80%, depth 30–2,000,
  background by run length (0.4%–18%), balanced and asymmetric read directions and one-direction artifacts,
  scored with the same detection → origin classification. Reports sensitivity, false-negative rate, false
  calls, precision at 1% prevalence and review workload
  ([fn_metrics.tsv](results/main_summary/fn_metrics.tsv), [figure](results/figures/validation/fn_sensitivity.png)).
  Synthetic: no claims about patient-level accuracy.

## Bonus · predicting noise from sequence

[Notebook](notebooks/03_ml.ipynb) · [cross-validation](results/ml/cv_metrics.tsv) · [nested validation](results/ml/nested_metrics.tsv) · [calibration](results/ml/calibration_metrics.tsv) · [panel predictions](results/ml/panel_predictions.tsv)

- **Why per strand.** For 4-mers, noise is reproducible between halves of the cohort (Spearman 0.97) but
  uncorrelated between the two read directions of the same run: the error depends on what the read sees
  before the run in its own direction. Features are therefore oriented in read direction for each strand.
- **Model.** `logit(noise per strand) = a + b · length + LightGBM(context)`, nine sequence features (run base,
  adjacent bases and repeats, local GC, previous run), no sample measurements, so it applies to a panel before
  sequencing. The locus prediction is the mean of the two strands.
- **Validation.** GroupKFold by amplicon (both strands and every observation of an amplicon held out together),
  three repeats; five further split seeds; nested CV with inner tuning; amplicon bootstrap intervals.
- **Calibration** ([ml_calibration.py](src/ml_calibration.py)): the raw locus prediction underestimates noise
  in the common 1–2% range. Four calibrators were compared with nested, amplicon-grouped validation (inner OOF
  fit, outer evaluation): none, linear, logit-linear and isotonic. The lowest expected calibration error wins;
  `pred_noise` and the risk classes (reliable < 2%, moderate < 5%, risky < 15%, unreliable) use the calibrated
  value, `pred_noise_raw` keeps the uncalibrated ranking.
- **Use.** `python src/ml_predict.py --bed new_panel.bed -o predictions.tsv`, or
  `NoiseModel.load().predict_sequence("...")`.
- **Limits.** One panel and one chemistry; the model explains part of the strand-specific noise of short runs.
  The true flow order and primer sequences (not in the FASTQ) would allow a full flowgram simulation.

## Limitations

- No matched normals: germline and somatic are predicted classes. Set `ALT_PAIRS` to a TSV with `tumor` and
  `blood` columns of full FASTQ stems if pairing is confirmed; the matched normal then decides origin.
- Thresholds are exploratory; the calibrated background is validated on simulations, not on labelled data.
- Exact-flank counting loses reads with an error inside a flank and runs whose flanks contain another run;
  alignment-based counting is used as an independent check, not as ground truth.
- Population annotation: gnomAD v2.1 (exomes + genomes) cache, UCSC snp151Common and an archived dbSNP/gnomAD
  snapshot; conflicting sources are flagged and left unresolved. A missing frequency does not prove rarity.

## Privacy

`results/main/` and `results/alignment/` contain per-sample tables and stay private (gitignored).
The submission, the notebooks and `results/main_summary/` contain aggregate data only; `make submission`
fails if a file contains FASTQ sample identifiers. Earlier commits contain sequencing inputs: keep the
repository private and share the `results/submission/` folder or `make review-package` archive instead.
