# Questions from the jury

### 1. Why only one germline and four somatic candidates among 158,306 records? Is filtering too strict?

Each record is a file, locus and alternate length with at least one supporting read. Only 83,657 reach depth 100 with five alternate reads. The naive VAF rule flags 8,883 records, about 1,777 times the final count. Without independent labels, the number of real false positives is unknown. In the synthetic benchmark, retention reached 55.9% at 10% VAF and 71.5% at 20%, with a false call rate of 0.28%.

### 2. Why does FLT3 T3 −1 in B345 remain unresolved?

VAF is 42.3%, Q20 VAF is 43.2% and strand support is balanced. Signal confidence is high. Tumor VAF alone cannot distinguish a heterozygous germline allele from a somatic event. A matched normal would help establish origin.

### 3. Do four candidates in B340 indicate MSI or a sample problem?

B340 has 67 outlier loci among 1,254 eligible sites. IDH2 and MET lose alternate support at Q20. Both PIK3CA deletions come from one amplicon with limited Q20 depth. All four have low confidence. These observations cannot establish MSI or a technical failure. Removing B340 preserves the top ten and gives Spearman 0.9995.

### 4. Why are ERBB4 T3, STK11 G3, FLT3 G3 and KDR G3 among the highest-ranked loci?

A short run can have strong directional bias. Inspect `strand_asymmetry.tsv` and review primer placement and orientation before treating all short runs alike. Strand imbalance alone cannot identify the cause.

### 5. Why use ML if all runs ≥6 bp are positive?

Length alone misses 58 short positives. Among 20 short-run reviews, the compact model finds nine versus 5.38 expected for length. At 100 reviews the two perform similarly. A low score cannot rule out instability.

### 6. Could neighboring loci or sequencing data leak into validation?

Reference-derived inputs are available at prediction time. Training and evaluation use measured targets. GroupKFold keeps both strands and every locus of an amplicon together. Repeated model search still introduces selection uncertainty.

### 7. Why exclude eight clipped runs?

The panel cannot observe their full reference length. A boundary could mimic a length change. See [zero-based coordinates](results/main_summary/clipped_runs.tsv).

### 8. How can the jury check the analysis quickly?

Open the [offline report](results/ALT.html). With a full checkout, run `make jury-check PY=python` to verify existing results or `make jury-report PY=python` to recompute summaries. The review archive excludes private measurements.

### 9. Why did E78 change?

The corrected stack fits weights on inner folds within each outer training split. Short Hits@20 changed from nine to eight. See [the ML report](ML_V2_REPORT.md) for the AP changes and verification of the other 70 configurations.
