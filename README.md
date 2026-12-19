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

| Metric | Value |
|---|---:|
| Amplicons | 210 |
| Covered bases | 24,602 |
| Homopolymers | 430 |
| Amplicons containing homopolymers | 191 |
| Chromosomes represented | 20 |
| Distinct gene labels | 50 |
| Minimum length | 4 |
| Maximum length | 14 |
| Mean length | 4.49 |
| Median length | 4 |
| Boundary observations | 13 |
| Runs continuing outside panel | 4 |

### Length distribution

| Length | Count |
|---:|---:|
| 4 | 295 |
| 5 | 95 |
| 6 | 24 |
| 7 | 9 |
| 8 | 5 |
| 13 | 1 |
| 14 | 1 |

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

| Validation metric | Result |
|---|---:|
| Unique matching records | 430 |
| Missing records | 0 |
| Additional records | 0 |
| Sequence or length mismatches | 0 |
| Boundary flag mismatches | 0 |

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

## Main problem

Install requirements.txt and run `python src/main.py` after warm-up.
Keep results/main private. The first run downloads the public UCSC hg19
snp151Common table (~784 MB compressed) and caches panel bins in common.tsv.
No sample data leave the computer.

Main.xlsx contains Summary, Regions, Review, SampleQC, Alleles, Variants and Samples.
hotspots.bed follows the example bedDetail layout with local identifiers.
Join by hg19 BED coordinates and length change. The 430 primary runs and 18 short boundary overlaps are labeled separately in panel_set.

Count each read once per locus in either orientation using exact 9-base
flanks and a pure repeat between them. Depth is the number of usable
spanning reads. Missing fractions indicate no usable reads. Sensitivity
checks repeat counting with 7-base flanks and with Phred+33 Q20 across
the repeat and adjacent bases. Review compares local haplotypes with
12-base flanks using edlib, allowing two edits and rejecting ties.
This is local validation on the same reads. Partial reads, interruptions,
primer overlap, PCR dependence and off-target matches can bias estimates.

Rank regions by median nonreference fraction across samples with depth
>=30, requiring ten such samples. Alleles includes zero-support samples
in its denominators. Variants contains observed nonreference lengths.
Use the Summary sheet for decision rules. These exploratory thresholds
are uncalibrated. A failed directional check warrants review. Matched
normal samples and independent confirmation are needed to establish origin.

Population matching uses single-mapping pure repeat indels within the run
with the same length change. A missing frequency in this historical common
variant subset cannot establish rarity or absence. AF and read VAF have
different denominators.

The cohort depth threshold follows both comparison branches. The model
combines the expanded catalogue and directional checks of main-task with
same-tissue beta-binomial background modeling inspired by main-task-dmytro.
For each observed length, fit leave-one-out moments using peers at depth
>=30 including zero counts. For peer medians below 10%, remove high outliers
above median + max(3 percentage points, 5 scaled MADs) or above 25%.
Require ten remaining peers. Test depth >=100, support >=5. Apply BH at
0.01 to the family of cohort-observed lengths per locus across samples
at depth >=100, padding skipped tests with p=1. These plug-in estimates
are exploratory and do not establish calibrated clinical false discovery rates.

SampleQC measures outliers per eligible site, including direction failures.
Review records candidate status independently of sample-level and Q20 warnings.
Inspect both before interpreting any candidate. Q20 selection can preferentially
exclude indels. The orientation-specific medians use positive directional depth.
Use regions.tsv, variants.tsv, review.tsv and qc.tsv for machine-readable outputs.

After analysis, run `python src/main.py --compare` with Git objects d850eb8
and 2f6ff00 available locally. The comparison directory contains regions.tsv
and candidates.tsv. Join candidate calls by sample, chromosome, hg19 start and
signed change. Candidate comparison covers calls from any of the three methods.
Rank correlations use the complete-case intersection of all three rankings.

### Main task notebook

Open [the executed Ukrainian notebook](notebooks/main.ipynb) to explore
coverage, cohort instability, read lengths, tissue differences, outliers
and agreement across implementations. The [ten PNGs](results/figures/main)
and [aggregate tables](results/main_summary) are included.

![Cohort ranking](results/figures/main/03_ranking.png)

With the project environment active, run the notebook in a Python 3 kernel
from the repository root or notebooks directory. For a headless run use
`python -m nbconvert --to notebook --execute --inplace notebooks/main.ipynb`.
The default run reads aggregate tables only. To rebuild them from local
analysis outputs, run both main commands above and set REFRESH to True
in the first code cell. Restore False for distribution.
