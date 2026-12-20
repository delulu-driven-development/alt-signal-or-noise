# ALT — Signal or Noise? Study results

Winter Omics Hackathon, KSE × ALT. The reported analysis includes complete runs of at least three bases. See the [metric registry](KEY_NUMBERS.tsv), [results notebook](notebooks/04_final_results.ipynb) and [figures](results/final/figures/).

## 1. Counts and denominators

| Unit | Count | Details |
|---|---:|---|
| FASTQ files | 67 | 38 tumor and 29 blood files, unpaired |
| Reads | 24,936,275 | 19,744,915 tumor (median 515,189 per file) and 5,191,360 blood (median 162,175) |
| Amplicons | 210 | All contain at least one complete run |
| Complete runs | 1,393 | 50 genes. Counts for lengths 3, 4, 5, 6, 7, 8, 13 and 14 bp are 967, 295, 93, 23, 9, 4, 1 and 1. Eight partial runs appear separately in clipped_runs.tsv. |
| File × locus pairs | 93,331 | 90,216 reach depth 30, 2,830 have depth 1–29 and 285 have no coverage |
| Ranked loci | 1,370 (98.3%) | At least ten files with depth ≥30 |
| Reliability categories | 1,393 | 1,248 stable, 58 consistently unstable, 40 quality-sensitive, 24 potentially unstable, 23 with insufficient coverage |
| File × locus × alternate length | 158,306 | 79,429 insertions and 78,877 deletions. One-base differences account for 96.9%. The BED contains 3,713 distinct alleles. |
| Testable records | 83,657 (52.8%) | Depth ≥100 and at least five alternate reads. 83,587 noise, 65 unresolved, one germline and four somatic candidates |
| All classification records | 158,306 | 157,175 noise, 1,126 unresolved, one germline and four somatic candidates |

Sources include the [catalog](results/warmup/homopolymers.tsv), [regions](results/main/regions.tsv), [classification](results/main/classification.tsv) and [submission](results/submission/).

## 2. Findings and hypothesis checks

### 2.1. Why short runs account for 58 of 96 ML positives

The tumor alignment target uses a median non-reference fraction ≥5% across 1,392 eligible loci. The consistently unstable category uses a lower confidence bound above 5% among 1,370 ranked loci. Its 58 members include 22 short and 36 long runs. The two counts of 58 refer to different sets.

Short runs comprise 1,354/1,392 loci (97.3%). Equal risk would predict 93.4 short positives. We observed 58/1,354 versus 38/38 for runs ≥6 bp, a long-to-short risk ratio of 23.3 (p=2.4e−48). Among short runs, length-adjusted odds for G versus A were 3.97 (95% CI 1.69–9.35, p=0.002). The regression does not adjust for within-amplicon correlation.

### 2.2. Strand asymmetry

Of 1,358 evaluable loci, 47 showed gaps ≥10 percentage points and 25 reached 20 points. The analysis uses paired Wilcoxon tests with Benjamini–Hochberg correction. Five or six top-ten loci show strong directional effects, depending on the rule. ERBB4 T3 had 82.9% forward and 0.6% reverse differences. Check orientation and primer context before attributing these patterns to run length alone.

### 2.3. Q20 filtering and loss of coverage

Requiring Q20 throughout the run retained 99.2%, 97.1%, 56.3%, 0.4% and 0% of pairs at lengths 3 through 7 bp. Only 1,305 loci supported comparison, all ≤5 bp. Filtering changed the median by −0.55, −1.51 and −2.42 percentage points at 3, 4 and 5 bp. Sample selection contributed 0.00, 0.00 and −0.25 points. No long run retained adequate coverage for this comparison.

### 2.4. Insertions and deletions

Across reads, one-base deletions exceeded insertions by 1.70× (1.53 million versus 0.90 million). Ratios were 1.77 in tumor and 1.57 in blood. At 3 bp, deletions exceeded insertions at 41.4% of loci. At 5 bp this rose to 64.8% (q=0.024). Estimate insertion and deletion backgrounds separately.

### 2.5. Tissue and batch effects

Blood had higher median non-reference fractions at over 91% of 1,346 comparable loci. Blood versus tumor medians were 1.03% versus 0.43% at 3 bp, 2.63% versus 1.31% at 4 bp, 6.32% versus 3.67% at 5 bp and 13.41% versus 9.02% at 6 bp. Library preparation or sequencing batch may explain the difference.

### 2.6. B340

B340 ranked first among 38 tumors with 67/1,254 outlier loci (5.34%, cohort median 0%, z=25.4). All four somatic candidates come from this file. Excluding it preserves the top ten with Spearman 0.9995. The cluster cannot establish MSI or confirm mutations. See [candidate evidence](results/submission/candidate_evidence.tsv).

## 3. Classification against baseline rules

| Rule | Positive calls (germline / somatic) | Decisions differing from pipeline | Call reduction vs B1 |
|---|---:|---:|---:|
| B1, depth ≥30, ≥5 alternate reads, VAF 5–70% or ≥85% | 8,883 (579 / 8,304) | 9,083 | — |
| B2, depth ≥100 and strand ratio ≤3 | 2,023 (82 / 1,941) | 2,252 | 77.2% |
| B3, prevalence ≤20% | 185 (2 / 183) | 417 | 97.9% |
| B4, excess ≥3 percentage points above background | 193 (46 / 147) | 422 | 97.8% |
| Calibrated beta-binomial, BH and strand checks | 5 (1 / 4) | 0 | 99.94% |

B3 and B4 are alternative rules. The pipeline retains 1,126 unresolved records. Call reduction measures review workload. Independent labels would be needed to estimate real accuracy.

In null simulations, blocks with BH hits fell from 255/1,290 to 29/1,290 after calibration, versus 10/1,290 with known parameters. In the synthetic sensitivity benchmark, review retention at 5%, 10% and 20% VAF reached 30.6%, 55.9% and 71.5%. The simulated false call rate was 0.28%.

## 4. Out-of-fold ML benchmark grouped by amplicon

| Subset | Model | ROC AUC | AP | Hits@20 | Hits@50 (lift) | Hits@100 | Panel share for 50% / 80% recall |
|---|---|---:|---:|---:|---:|---:|---:|
| **All 1 392** (96 unstable) | `H1_length` (length only) | 0.834 | 0.558 | 20.0 | 41.2 (12.0×) | 54.7 | 5.4% / 36.6% |
| | `H3_length_base` (length + G/T) | 0.863 | 0.619 | 20.0 | 41.8 (12.1×) | 57.4 | 4.9% / 34.3% |
| | **`ML_compact`** | **0.849** | **0.642** | **20.0** | **44.0 (12.8×)** | **58.0** | **4.6% / 37.6%** |
| **Short 3–5 bp** (1 354, 58 unstable) | `H1_length` | 0.725 | 0.151 | 5.4 | 13.4 (6.3×) | 25.3 | 14.1% / 60.6% |
| | `H3_length_base` | 0.773 | 0.197 | 6.3 | 16.6 (7.8×) | 26.1 | 8.8% / 49.3% |
| | **`ML_compact`** | **0.749** | **0.234** | **9.0** | **17.0 (7.9×)** | **25.0** | **16.5% / 54.4%** |

The compact model gains about 0.083 AP over length alone. At 100 short-run reviews the methods perform similarly. For the 71 additional configurations, paired intervals and model selection caveats, see [ML v2](ML_V2_REPORT.md).

## 5. Robustness and sensitivity

- Across 67 leave-one-out runs, minimum Spearman rounded to 0.999 and minimum Jaccard to 0.990. All ten leaders remained.
- Excluding flagged samples or possible replicates gave Spearman 0.999, Jaccard 0.981 and 10/10 overlap.
- Across 300 stratified half-samples, median Spearman was 0.989, Jaccard 0.962 and top-ten overlap 10/10.
- Blood alone yielded 219 unstable loci versus 87 for tumor alone (Jaccard 0.435). Q20 left 13 and insertions alone yielded 18. Thresholds of 2%, 3%, 5%, 10% and 20% selected 280, 189, 103, 44 and 21 loci while preserving the top ten.

## 6. Ten takeaways for ALT

1. Review volume fell 1,777-fold. Null blocks with hits fell 8.8-fold.
2. Estimate tissue-specific backgrounds to account for possible batch effects.
3. Review all long runs and include short runs in screening.
4. Check strand agreement at the highest-ranked loci.
5. Interpret Q20 only where enough reads remain.
6. Use average precision and hits at the actual review budget to choose a model.
7. Investigate B340 before interpreting candidate origins.
8. Model deletions and insertions separately.
9. The highest-ranked loci remain stable across sample exclusions.
10. All 210 amplicons are represented. The [reproduction guide](REPRODUCIBILITY.md) explains how to verify the tables.

## 7. Scoring criteria

The [jury guide](SCORING_CHECKLIST.md) maps all five criteria to outputs. Consult [claims and evidence](CLAIMS_AND_EVIDENCE.md), [limitations](LIMITATIONS.md) and [jury questions](JURY_QA.md) for supporting checks.
