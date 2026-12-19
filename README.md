<!-- ALT-WARMUP-START -->

# ALT — Homopolymer Panel Analysis

Winter Omics Hackathon 2026
Kyiv School of Economics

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

<!-- ALT-MAIN-START -->

## Main task

### Objective

For every sample and every homopolymer, measure how faithfully its length is reproduced in the reads.
Summarise this across the cohort to find the least stable regions of the panel, then classify each
length change as sequencing noise, germline variant or somatic mutation.

### Reproduction

```sh
python -m pip install -r requirements.txt     # adds mappy (minimap2), pysam, scipy, PyYAML, pytest
make all                     # inputs in data/ (git lfs pull; gzip -dk data/hg19.fasta.gz)
make all DATA=data/raw       # or any folder with hg19.fasta, tumor/, blood/ and the BED files
make ml                      # bonus: noise model (LightGBM, SHAP)
make figures notebooks       # PNGs and executed notebooks
make test
```

No external binaries are needed: alignment uses minimap2 through `mappy`, while sorting and indexing
use the samtools code bundled in `pysam`. All parameters live in `config/config.yaml`.
A step is skipped when its output already exists and is newer than its script and config.
On 16 cores the hg19 index takes 1 min (8.5 GB RAM), alignment of 67 samples about 5 min,
and every later step less than 1 min.

| Step                                                                   | Script                | Output (`results/main/`)                         |
| ---------------------------------------------------------------------- | --------------------- | ------------------------------------------------ |
| F1 · FASTQ → sorted, indexed BAM (minimap2 `sr`, no duplicate marking) | `src/align.py`        | `results/bam/*.bam`, `align_qc.tsv`              |
| F2 · amplicon coverage and QC                                          | `src/coverage.py`     | `coverage.tsv`, `sample_qc.tsv`                  |
| F5 · homopolymer length in every read                                  | `src/hp_lengths.py`   | `hp_metrics.tsv`                                 |
| F6 · cohort statistics and instability ranking                         | `src/cohort_stats.py` | `cohort_ranking.tsv`, `homopolymer_hotspots.bed` |
| F8 · gnomAD v2.1 (exomes + genomes) and dbSNP/ClinVar                  | `src/popfreq.py`      | `hp_population_variants.tsv`                     |
| F7 · noise / germline / somatic classification                         | `src/classify.py`     | `variants_classified.tsv`, `variant_summary.tsv` |
| F9–F10 · per-strand sequence-context noise model                       | `src/ml_counts.py`, `src/ml_features.py`, `src/ml_train.py`, `src/ml_predict.py` | `results/ml/` |

### Notebooks and figures

- `notebooks/01_warmup.ipynb`: the warm-up tables, sanity checks against hg19, and the length, nucleotide, gene and edge figures.
- `notebooks/02_main_task.ipynb`: QC, the per-read length method with case studies, the cohort ranking, strand and batch effects,
  classification and population frequencies, plus the interpretation.
- `notebooks/03_ml.ipynb`: why the model works per strand, the ablation under grouped CV, SHAP, and predictions for a new panel or sequence.
- `results/figures/*.png`: all figures, generated by `src/figures.py` (`make figures`). The notebooks call the same functions.
  `make notebooks` re-executes both notebooks on the existing result tables.

### Data and QC

|                           |   Tumor |   Blood |
| ------------------------- | ------: | ------: |
| Samples                   |      38 |      29 |
| Reads per sample (median) | 515,189 | 162,175 |
| Mapped                    |   99.0% |   96.6% |
| On target                 |   93.5% |   95.5% |
| Median amplicon depth     |   2,067 |     667 |

Sample names were not matched between tumor (`B301`…) and blood (`VP_4251`…), so the samples are
treated as two unpaired cohorts. If ALT confirms the pairing, set `classify.pairs_file`
(a `tumor<TAB>blood` TSV) and the germline/somatic decision will use the matched blood sample.

### Measuring homopolymer length in reads

The length is read directly from the read sequence, not from the position of the indel in the CIGAR string,
because aligners place an indel anywhere inside a run:

1. take the read base aligned to the reference base just before the homopolymer;
2. require the 2 preceding read bases to match hg19 (left anchor);
3. count consecutive copies of the homopolymer base, which gives the observed length `L`;
4. require the next 2 read bases to match the bases right after the homopolymer (right anchor);
5. require both anchors to be aligned to hg19 rather than soft-clipped, and require the end of the run to
   agree with where the aligner placed the first base after the homopolymer. Without these checks:
   - a substitution can look like a deletion. FGFR3 S249C turns `CT|CCCC|GC` into `CT|GCCC|GC`, which would read as `L = 0`;
   - a read that ends at the amplicon edge (primers are trimmed) can "find" the right anchor in its clipped tail.
     That made the edge run PIK3CA T×6 look 48% unstable instead of ~19%.

A read that fails step 2, 4 or 5 is counted as `n_other`. Counts are binned as −2 or shorter, −1, 0, +1 and +2 or longer,
separately for the forward and reverse strand.

### Cohort statistics (`cohort_ranking.tsv`)

For each sample, `indel_frac = 1 − n_0 / depth`, using samples with at least 30 anchored reads.
The table reports the mean, SD, CV and median, split by tumor and blood and by strand.
Regions are ranked by the median. Unlike the mean, it is not shifted by the few samples that carry a real variant.
`homopolymer_hotspots.bed` lists every length change with a cohort median above 1%,
in the format of `Homopolymer_Hotspots_Example.bed` (`REF=…;OBS=…;ANCHOR=…`).

| Length | Homopolymers | Median indel fraction |
| -----: | -----------: | --------------------: |
|      4 |          295 |                  1.7% |
|      5 |           95 |                  4.5% |
|      6 |           24 |                 10.3% |
|      7 |            9 |                 18.4% |
|      8 |            5 |                 33.8% |
|     13 |            1 |                 89.7% |
|     14 |            1 |                 95.8% |

Least stable regions:

| Rank | Homopolymer                                    | Median indel |   CV | Forward | Reverse |
| ---: | ---------------------------------------------- | -----------: | ---: | ------: | ------: |
|    1 | ERBB4 chr2:212578380 A×14                      |        0.958 | 0.04 |   1.000 |   0.964 |
|    2 | NPM1 chr5:170837514 T×13                       |        0.897 | 0.06 |   0.886 |   1.000 |
|    3 | ATM chr11:108204734 T×8                        |        0.424 | 0.25 |   0.348 |   0.533 |
|    4 | PDGFRA chr4:55144124 G×4                       |        0.398 | 0.25 |   0.011 |   0.852 |
|    5 | ATM chr11:108204718 T×8                        |        0.343 | 0.19 |   0.366 |   0.331 |
|    6 | PTEN chr10:89711834 T×8                        |        0.338 | 0.14 |   0.155 |   0.575 |
|    7 | PTEN chr10:89711856 T×8                        |        0.251 | 0.15 |   0.172 |   0.311 |
|    8 | TP53 chr17:7579410 G×4                         |        0.241 | 0.22 |   0.014 |   0.511 |
|    9 | KDR chr4:55979652 A×7                          |        0.234 | 0.18 |   0.671 |   0.100 |
|   10 | ATM chr11:108225629 T×8 (crosses amplicon edge) |        0.229 | 0.17 |   0.063 |   0.462 |

ERBB4 A×14 and NPM1 T×13 are partly real human variation: in gnomAD v2.1 genomes, 44% of ERBB4 alleles carry A×13,
and 25% of NPM1 alleles carry T×12. Their "instability" therefore mixes machine error with true polymorphism.

### Classification (`variants_classified.tsv`)

The unit of analysis is a (sample, homopolymer, length change) combination. Each row carries its depth, VAF, per-strand VAF,
background, p- and q-value, gnomAD frequency, class and a plain-language reason.

1. **Background noise for each position.** The error rate of each length change is estimated from the cohort,
   separately for tumor and blood, because they are different runs: blood is about 1.9× noisier at the median,
   and some positions differ more, such as FGFR3 C×5 at 9% in tumor versus 31% in blood.
   It is also estimated separately for each strand. Samples that look like carriers (VAF ≥ 0.25) and outliers
   above median + 5·MAD are excluded. At noisy positions (median VAF ≥ 0.10, such as the T×8 runs), the whole cohort is used.
   Otherwise the background spread would be underestimated. Noise varies between samples more than a binomial model allows,
   so a beta-binomial model is fitted by the method of moments.
2. **Significance.** A beta-binomial p-value tests the excess over background, followed by Benjamini–Hochberg (q < 0.01, at least 5 alt reads).
3. **Both strands.** A real variant must also be significant on each strand against that strand's background.
   It is called **strand bias → noise** when one strand with enough depth is not significant.
   When both strands are significant but their VAFs differ more than threefold (Fisher p < 0.01), the call is `uncertain`.
4. **VAF.** VAF ≥ 0.85 is `germline_hom`, and 0.30–0.70 is `germline_het`.
   A tumor variant at 0.03–0.30 is `somatic`. Everything else is `uncertain`:
   blood with an atypical VAF (mosaicism or CHIP), tumor at 0.70–0.85 (possible LOH), positions with background ≥ 30%,
   and calls with too few reads on one strand.
   A tumor variant with gnomAD AF ≥ 1% is treated as a polymorphism.

| Class            |  Tumor |  Blood |
| ---------------- | -----: | -----: |
| somatic          |      4 |      0 |
| germline_het     |      0 |      1 |
| uncertain        |      7 |      1 |
| noise (VAF ≥ 1%) | 14,112 | 15,640 |
| low_depth        |    265 |    650 |

### Interpretation

- **Most homopolymer length changes in this panel are sequencing noise, and the noise is predictable.**
  It grows roughly exponentially with run length, from 1.7% at 4 bp to 34% at 8 bp,
  and runs of 13–14 bp are practically unreadable. Deletions are more frequent than insertions, as expected for
  Ion Torrent under-calling of long flows. Apart from the intronic ERBB4 A×14 and NPM1 T×13, gnomAD v2.1 has no
  common length polymorphism at any panel homopolymer (all other alleles have AF < 0.5%), so the 20–45% indel rates
  at the T×8 and G×4 runs are noise, not biology.
- **Strand-specific artifacts are the main trap.** 18 homopolymers have a forward/reverse difference above 0.2.
  For example, PDGFRA G×4 is clean on the forward strand (1%) but loses a G in 85% of reverse reads.
  The total VAF (~40%) looks exactly like a heterozygous germline deletion. It is rejected because it is
  present in every sample at the same level and is not supported on both strands.
- **Batch matters.** Tumor and blood were sequenced in different runs with different noise profiles, so each
  cohort is compared to its own background. A pooled background produced false germline calls,
  for example ATM T×8 −1 in 29 tumors.
- **Somatic candidates are concentrated in tumor B340:** ALK C×6 del, MET T×4 ins, and PIK3CA C×5 and T×6 del,
  at VAF 10–16% on both strands. Further `uncertain` signals in the same tumor are NOTCH1 G×4 ins (42% forward / 10% reverse),
  ATM A×4 ins, RB1 T×4 and A×5 deletions (one is a pathogenic dbSNP allele, reverse-strand coverage only) and FGFR3 insertions.
  B340 is not noisier overall (its genome-wide indel rate is 1.07× the cohort median), so the excess is locus-specific.
  Several subclonal indels in mononucleotide runs suggest mismatch-repair deficiency (MSI-high).
  We recommend confirming this with MSI testing.
- **Germline:** blood sample VP_4251 carries PTEN c.800dupA (A×6 +1, rs121913291, ClinVar pathogenic)
  at 51% VAF on both strands. This allele is also a known somatic hotspot. It needs orthogonal confirmation
  (Sanger sequencing or a second assay) before any clinical interpretation.

- **Cross-check with the independent implementation on the `main-task` branch** (alignment-free, 10-bp exact anchors):
  per-sample, per-homopolymer indel fractions agree at r = 0.97 (median difference 0.4 pp), 16 of the top 20 regions are the same,
  and both find the PTEN germline call, the strand artifacts and the B340 excess. Their extra somatic calls rely either
  on low depth, because 10-bp anchors drop over half of the reads at 68 homopolymers (for example RET C×4: 143 vs 2,278 reads),
  or on single-strand signal (for example VHL T×5: 6 forward / 117 reverse alt reads).

### Bonus: a sequence-context noise model (`results/ml/`)

**Goal:** predict, from the reference sequence alone, how noisy a homopolymer will be, so that a new panel can be checked before it is sequenced.

**Why per strand.** For 4-mers, noise is very reproducible across the cohort: 0.97 Spearman between random halves of the
tumors, and 0.72 against the blood run. Yet it is uncorrelated between the forward and reverse strand of the same
homopolymer (−0.02). The error is set by what the read sees *before* the run in its own reading direction, so
features that are symmetric across strands cannot capture it. The first, homopolymer-level version explained almost none
of the 4-mer variation.

- **Data** (`src/ml_counts.py`): a catalog of all runs ≥ 2 bp (4,887 runs), measured in reads exactly as in the main task.
  This gives 9,774 homopolymer × strand units and 645k sample × strand observations.
- **Features** (`src/ml_features.py`, oriented in read direction for each strand):
  - run length and base, plus 5 bases before and after the run;
  - previous and next run (distance, length), and local and amplicon GC;
  - distance from read start and to read end;
  - a simulated Ion flowgram (flow number, empty flows before and after; the flow order is set in `config.yaml`).
- **Model** (`src/ml_train.py`): `logit(noise per strand) = a + b·length + LightGBM(context)`.
  The homopolymer prediction is the mean of the two strands, and their difference flags strand-specific risk.
- **Ablation** (same GroupKFold by amplicon, 3 repeats; scored on the 430 main-task homopolymers):

| Variant                                     | Per strand, within 4-mers | Homopolymer, within 4-mers | AUROC noise ≥ 5% (4–5-mers) | Transfer to blood |
| ------------------------------------------- | ------------------------: | -------------------------: | --------------------------: | ----------------: |
| v1: homopolymer level, symmetric context    |                      0.04 |                       0.07 |                        0.74 |              0.55 |
| **per strand, read-direction bases**        |                  **0.24** |                   **0.14** |                    **0.74** |          **0.55** |
| + position in read                          |                      0.24 |                       0.10 |                        0.73 |              0.54 |
| + simulated Ion flows                       |                      0.22 |                       0.08 |                        0.74 |              0.53 |
| + 2–3 bp runs in training                   |                      0.22 |                       0.10 |                        0.71 |              0.47 |
| per-observation binomial loss (depth-weighted) |                   0.17 |                       0.11 |                        0.71 |              0.49 |
| + blood cohort with a batch flag            |                      0.17 |                       0.12 |                        0.73 |              0.52 |

- **What helped.** Modelling each strand with read-direction bases is the only real gain: per-strand ranking within
  4-mers improved six-fold. In read direction, A and C runs are noisier than G and T, and a previous run 5–8 bp upstream adds noise.
- **What did not.** Read position and simulated flows did not help. The true flow phase is set by the key, barcode and primer
  sequenced before the insert, and none of these is in the FASTQ. Short runs and a per-observation binomial loss did not help either,
  and the robust median target worked better.
- **Headroom.** 0.24 of a 0.97 reproducible ceiling for 4-mers. The next step is a true flowgram simulation from the read start
  (`TCAG` + barcode adapter + AmpliSeq primer + insert, with the run's flow order from the BAM `FO` tag). This needs the primer
  sequences and flow order from ALT.
- **Use:** `python src/ml_predict.py --bed new_panel.bed -o predictions.tsv`, or `NoiseModel.load().predict_sequence("...")`.
  Each homopolymer gets `pred_fwd`, `pred_rev`, `pred_noise` (the mean), `strand_asymmetry` and a risk class:
  reliable < 2%, moderate < 5%, risky < 15%, unreliable above that.

### Limitations

- Pairing of tumor and blood is unknown, so germline and somatic are separated by VAF, the blood cohort and gnomAD, not by a matched normal.
- With a cohort of 38 and 29 samples, the background estimate is weaker at rare positions. Calls near amplicon edges (`in_primer`) and at positions
  with background ≥ 30% are flagged rather than trusted.
- Reads that disagree with hg19 within 2 bp of a run, or carry a substitution inside it, are excluded (`n_other`).
Their share is reported per position.
<!-- ALT-MAIN-END -->
