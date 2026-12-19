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
| F8 · dbSNP / gnomAD for panel homopolymers                             | `src/popfreq.py`      | `hp_population_variants.tsv`                     |
| F7 · noise / germline / somatic classification                         | `src/classify.py`     | `variants_classified.tsv`, `variant_summary.tsv` |

### Notebooks and figures

- `notebooks/01_warmup.ipynb`: the warm-up tables, sanity checks against hg19, and the length, nucleotide, gene and edge figures.
- `notebooks/02_main_task.ipynb`: QC, the per-read length method with case studies, the cohort ranking, strand and batch effects,
  classification and population frequencies, plus the interpretation.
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
5. require the end of the run to agree with where the aligner placed the first base after the homopolymer.
   Without this check, a substitution can look like a deletion. For example, FGFR3 S249C turns
   `CT|CCCC|GC` into `CT|GCCC|GC`, which would read as `L = 0`.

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
|      4 |          295 |                  1.8% |
|      5 |           95 |                  4.6% |
|      6 |           24 |                 11.4% |
|      7 |            9 |                 19.2% |
|      8 |            5 |                 34.0% |
|     13 |            1 |                 89.8% |
|     14 |            1 |                 95.8% |

Least stable regions:

| Rank | Homopolymer                                       | Median indel |   CV | Forward | Reverse |
| ---: | ------------------------------------------------- | -----------: | ---: | ------: | ------: |
|    1 | ERBB4 chr2:212578380 A×14                         |        0.958 | 0.04 |   1.000 |   0.964 |
|    2 | NPM1 chr5:170837514 T×13                          |        0.898 | 0.06 |   0.886 |   1.000 |
|    3 | PIK3CA chr3:178928156 T×6 (crosses amplicon edge) |        0.450 | 0.16 |   0.973 |   0.128 |
|    4 | ATM chr11:108204734 T×8                           |        0.436 | 0.25 |   0.360 |   0.533 |
|    5 | PDGFRA chr4:55144124 G×4                          |        0.398 | 0.25 |   0.011 |   0.852 |
|    6 | ATM chr11:108204718 T×8                           |        0.343 | 0.19 |   0.366 |   0.336 |
|    7 | PTEN chr10:89711834 T×8                           |        0.340 | 0.14 |   0.159 |   0.576 |
|    8 | PTEN chr10:89711856 T×8                           |        0.252 | 0.15 |   0.174 |   0.312 |
|    9 | ATM chr11:108225629 T×8                           |        0.251 | 0.17 |   0.122 |   0.475 |
|   10 | KDR chr4:55979652 A×7                             |        0.247 | 0.18 |   0.694 |   0.100 |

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
   It is called **strand bias → noise** when one strand with enough depth is not significant,
   or when the strand VAFs differ more than threefold (Fisher p < 0.01).
4. **VAF.** VAF ≥ 0.85 is `germline_hom`, and 0.30–0.70 is `germline_het`.
   A tumor variant at 0.03–0.30 is `somatic`. Everything else is `uncertain`:
   blood with an atypical VAF (mosaicism or CHIP), tumor at 0.70–0.85 (possible LOH), positions with background ≥ 30%,
   and calls with too few reads on one strand.
   A tumor variant with gnomAD AF ≥ 1% is treated as a polymorphism.

| Class            |  Tumor |  Blood |
| ---------------- | -----: | -----: |
| somatic          |      4 |      0 |
| germline_het     |      0 |      1 |
| uncertain        |      4 |      2 |
| noise (VAF ≥ 1%) | 14,631 | 16,142 |
| low_depth        |    272 |    669 |

### Interpretation

- **Most homopolymer length changes in this panel are sequencing noise, and the noise is predictable.**
  It grows roughly exponentially with run length, from 1.8% at 4 bp to 34% at 8 bp,
  and runs of 13–14 bp are practically unreadable. Deletions are more frequent than insertions, as expected for
  Ion Torrent under-calling of long flows. The 151 homopolymers with known dbSNP indels have only rare
  gnomAD alleles (maximum 0.15%), so the cohort-wide 20–90% indel rates cannot be explained by common polymorphisms.
- **Strand-specific artifacts are the main trap.** 18 homopolymers have a forward/reverse difference above 0.2.
  For example, PDGFRA G×4 is clean on the forward strand (1%) but loses a G in 85% of reverse reads.
  The total VAF (~40%) looks exactly like a heterozygous germline deletion. It is rejected because it is
  present in every sample at the same level and is not supported on both strands.
- **Batch matters.** Tumor and blood were sequenced in different runs with different noise profiles, so each
  cohort is compared to its own background. A pooled background produced false germline calls,
  for example ATM T×8 −1 in 29 tumors.
- **Somatic candidates are concentrated in tumor B340:** ALK C×6 del, MET T×4 ins, and PIK3CA C×5 and T×6 del,
  at VAF 10–16% on both strands. There are also strand-limited deletions in RB1 (one of them is a pathogenic dbSNP allele) and FGFR3 insertions.
  B340 is not noisier overall (its genome-wide indel rate is 1.07× the cohort median), so the excess is locus-specific.
  Several subclonal indels in mononucleotide runs suggest mismatch-repair deficiency (MSI-high).
  We recommend confirming this with MSI testing.
- **Germline:** blood sample VP_4251 carries PTEN c.800dupA (A×6 +1, rs121913291, ClinVar pathogenic)
  at 51% VAF on both strands. This allele is also a known somatic hotspot. It needs orthogonal confirmation
  (Sanger sequencing or a second assay) before any clinical interpretation.

### Limitations

- Pairing of tumor and blood is unknown, so germline and somatic are separated by VAF, the blood cohort and gnomAD, not by a matched normal.
- With a cohort of 38 and 29 samples, the background estimate is weaker at rare positions. Calls near amplicon edges (`in_primer`) and at positions
  with background ≥ 30% are flagged rather than trusted.
- Reads that disagree with hg19 within 2 bp of a run, or carry a substitution inside it, are excluded (`n_other`).
Their share is reported per position.
<!-- ALT-MAIN-END -->
