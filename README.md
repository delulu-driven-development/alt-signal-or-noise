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

### Audit corrections

**Exploratory screen only.** In the independent null stress test, simulated
beta-binomial noise (mean 0.04, rho 0.002, seed 584, five repetitions of
the observed depth matrices) produced at least one BH rejection in 18 of
140 blocks of 32 loci using fitted backgrounds. The nominal 0.01 cutoff
does not establish 1% FDR. This experiment does not estimate real cohort
accuracy. We separate 13 BH hits below 3% VAF as below_vaf_threshold.

* Use primary_rank for the 430 primary runs (421 ranked). rank includes
  boundary overlaps. near_edge_5bp is a distance proxy, not a primer map.
  Tissue medians and P90 are suppressed below ten eligible samples.
* [Reference audit](results/main_summary/flank_audit.tsv) counts exact 9-base
  flank pairs on both orientations of hg19 with variable repeat length,
  including zero. 113 pairs have multiple placements. ambiguous9 describes
  a locus, not a mapping quality. This analysis does not perform full BAM
  adjudication. With the same minimum of ten eligible samples, Q20 retains
  369 loci and just three of the original top 20 remain in the Q20 top 20.
* The 32 outliers span 31 loci. In the audit, the two PIK3CA deletions
  co-occurred on 20 of 1,176 jointly spanning reads (71 and 121 single
  events, 964 neither). These signals are dependent. MET is quality-sensitive.
* [AC and AN](results/main_summary/gnomad_counts.tsv) come from the main-task
  d850eb8 gnomAD cache, exome and genome counts combined. combined_af is
  AC/AN. af_conflict flags absolute differences above 0.10 from UCSC.
  ERBB4 and NPM1 +2 have UCSC frequencies above 97% but combined AF below
  0.22%. Treat flagged records as unresolved. Missing evidence is not zero.
* The supplementary comparison keeps pooled Dmytro tails separate from
  exact two-base changes. Do not infer exact tail agreement from missing calls.

**Integration note.** dev reverted the initial merge in 804025b. A routine
merge may omit inherited files. Use a separate integration branch, restore
the reverted content there, verify the full tree and confirm that
`git check-ignore results/main/variants.tsv` succeeds before staging anything.
Never distribute the full repository as a public artifact. Its history
includes sequencing inputs. Use access-controlled delivery for sample data.

### Results for ALT

| Deliverable | Contents |
|---|---|
| [Executed notebook](notebooks/main.ipynb) | Ukrainian interpretation, methods, figures and sensitivity checks |
| [Regions](results/main_summary/regions.tsv) | 448 hg19 intervals, coverage, rank, tissue and direction statistics |
| [Hotspots BED](results/main_summary/hotspots.bed) | Six-column bedDetail with one row per observed nonreference length |
| [Alleles and classification](results/main_summary/alleles.tsv) | Observed changes, pooled VAF, population annotations and counts by class |
| [Amplicons](results/main_summary/amplicons.tsv) | All 210 intervals sorted by their most unstable ranked overlap |
| [Method agreement](results/main_summary/agreement.tsv) | Number of methods flagging each candidate, aggregated across samples |

**Interpretation.** Of 448 runs, 435 had at least 30 spanning reads in ten or
more samples. ERBB4 A14 and NPM1 T13 led the ranking at 96.0% and 85.4%
median nonreference reads, respectively. NPM1 had only seven eligible samples
at depth 50, so its rank depends on the coverage threshold. Excluding all
seven flagged samples preserved the ranking closely (Spearman 0.998 across
435 loci). A nonreference fraction includes technical and biological effects.

All three analyses flagged one blood PTEN insertion compatible with
heterozygosity and three tumor candidates (two PIK3CA deletions and one
MET insertion). The tumor calls cluster in one sample with 32 outliers,
26 of which have directional imbalance. On the same 391 loci in 38 tumors,
this sample ranked first by mean nonreference fraction in all three methods,
only 0.71–0.78 percentage points above the respective cohort medians.
MET had zero support in 132 Q20 reads. The other three candidates lacked
sufficient Q20 coverage. These observations warrant follow-up. No somatic
origin or mismatch repair status is established by this unpaired analysis.

![Cohort ranking](results/figures/main/03_ranking.png)

### Reproduction

From the project root after the warm-up setup, use the project environment.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests
python src/main.py
```

The main run needs hg19 and the local FASTQ files. The first run downloads
the public UCSC hg19 snp151Common table (~784 MB compressed) and caches
panel bins in common.tsv. No sample data are uploaded by the analysis.

Keep `results/main/` private. Main.xlsx contains Summary, Regions,
Amplicons, Review, SampleQC, Alleles, Variants and Samples. The private
samples.tsv covers all 30,016 sample–locus pairs. variants.tsv includes
57,083 observed alternate lengths with depth, directional counts, VAF,
background and decision reasons. Missing length calls have zero support
at positive depth. At depth zero the fraction is undefined.

### Reading the tables

Join BED column 4 to allele_id. Coordinates are zero-based and half-open.
REF and OBS contain the full reference and observed runs. ANCHOR is the
preceding reference base. Identifiers are local, without implied COSMIC
matches. The provided BED example has no cohort columns, so use the
companion regions.tsv joined by chrom, start and end. The panel_set field
separates 430 primary runs and 18 short boundary overlaps. Amplicons can
share overlapping runs. A blank rank indicates inadequate coverage.

Allele class columns count positive sample observations at **all** depths.
The prevalence and pooled_vaf columns use only samples with depth ≥30
and include eligible samples with no alternate reads. A region can contain
multiple distinct changes and a change can receive different calls across
samples. Noise denotes observations not selected by the screen, including weak support. Low depth and unresolved
signals remain separate from biological candidates.

### Methods and limitations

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

The [secondary population snapshot](results/main_summary/population_snapshot.tsv)
contains the variant fields and gnomADe:ALL frequencies from main-task-dmytro
at 2f6ff00 (results/main/hp_population_variants.tsv). Require exact run,
alternate string and interval start. Keep the two sources separate. Only
62 observed changes have a numeric gnomAD frequency and six have a UCSC
frequency. Never infer clinical impact from a multiallelic rsID.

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

SampleQC measures unique outlier loci per eligible site, including direction failures.
Review records candidate status independently of sample-level and Q20 warnings.
Inspect both before interpreting any candidate. Q20 selection can preferentially
exclude indels. The orientation-specific medians use positive directional depth.
In the tumor group the IQR is zero, so even a single outlier can trigger
a sample flag. This is a sensitivity check, not an exclusion criterion.
A shortlisted call needs VAF ≥3%, at least 20 reads and two alternative
reads per orientation. A greater than threefold directional VAF ratio with
Fisher p <0.01 fails QC. The heterozygous window is 30–70% with background
below 10%. A tumor candidate additionally needs VAF below 30%, excess ≥3
percentage points, at least five blood controls, no blood VAF ≥20% and
no matched frequency ≥1% in either population source.

### Optional comparison

If the comparison commits are missing, fetch their branches first.

```sh
git fetch origin main-task main-task-dmytro
```

After analysis, run `python src/main.py --compare` with Git objects d850eb8
and 2f6ff00 available locally. The comparison directory contains regions.tsv
and candidates.tsv. Join candidate calls by sample, chromosome, hg19 start and
signed change. Candidate comparison covers calls from any of the three methods.
Rank correlations use the complete-case intersection of all three rankings.

### Main task notebook

Open [the executed Ukrainian notebook](notebooks/main.ipynb) to explore
coverage, cohort instability, read lengths, tissue differences, outliers
and agreement across implementations. The [eleven PNGs](results/figures/main)
and [aggregate tables](results/main_summary) are included.

![Cohort ranking](results/figures/main/03_ranking.png)

With the project environment active, run the notebook in a Python 3 kernel
from the repository root or notebooks directory. For a headless run use
`python -m nbconvert --to notebook --execute --inplace notebooks/main.ipynb`.
The default run reads aggregate tables only. To rebuild them from local
analysis outputs, run both main commands above and set REFRESH to True
in the first code cell. Restore False for distribution. The notebook refreshes the aggregate tables
and BED only. The two external comparisons use their stored results and the
same original cohort, so agreement is not independent validation. For ±2
changes the Dmytro method pools lengths beyond two bases into the same bin.
The four shared calls all have a one-base change.
