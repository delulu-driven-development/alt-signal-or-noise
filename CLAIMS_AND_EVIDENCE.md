# Claims and evidence

Use [KEY_NUMBERS.tsv](KEY_NUMBERS.tsv) to trace the estimates to their sources.

| # | Finding | Evidence | Interpretation limits |
|---|---|---|---|
| 1 | All 210 amplicons contain complete runs. We found 1,393 runs ≥3 bp. | Independent BED and hg19 recount matched N04=210, N05=1393, N06=N13=1.0. See `clipped_runs.tsv` for eight partial runs. | Geometry alone cannot estimate sequencing error. |
| 2 | 90,216 of 93,331 file–locus pairs (96.7%) reach depth 30. | N07=93331, N08=0.9666, N09=3115 below threshold, including 285 at zero. | Rare variants below 5% VAF may still be missed. |
| 3 | All 38 long runs meet the tumor median threshold of 5%. Short runs account for 58/96 positives (60.4%). | I_U_ml=96, L_ml_p_long=1.0, L_ml_p_short=0.0428 (58/1,354), L_ml_rr=23.3, p=2.4e−48. | Short runs comprise 97.3% of loci and carry lower individual risk. |
| 4 | Among 3–5 bp runs, G has greater odds of instability than A. | L_base_G, length-adjusted OR 3.97 (95% CI 1.69–9.35, p=0.002). | Loci within amplicons may correlate. |
| 5 | Blood has higher non-reference fractions at over 91% of loci. | D_bt_frac, p<1e−100. Ratios by length in `blood_vs_tumor_by_length.tsv` are 2.41, 2.00 and 1.72 for 3, 4 and 5 bp. | Library or run effects may explain the difference. |
| 6 | Strand gaps ≥10 percentage points occur at 47/1,358 loci, including five or six of the top ten depending on the criterion. | S01_10=47, S01_20=25. See BH-adjusted q values in `strand_asymmetry.tsv`. | The data cannot distinguish primer and flow effects. |
| 7 | Q20 reduces observed noise at 3–5 bp. Longer runs lose nearly all coverage. | Q03_3=99.2%, Q03_5=56.3%, Q03_6=0.4%, Q03_7=0%. Selection effect near zero in `q20_decomposition_by_length.tsv`. | Long runs lack adequate Q20 depth for comparison. |
| 8 | One-base deletions outnumber insertions by 1.70× across reads and dominate by locus from 5 bp. | X02=1.697 (1.53M vs 0.90M). At 5 bp, 64.8%, q=0.024 in `indel_asymmetry_by_length.tsv`. | At 3 bp, deletions exceed insertions at only 41.4% of loci. |
| 9 | The pipeline cuts calls 1,777-fold versus naive VAF. Calibration cuts null blocks with BH hits 8.8-fold. | CL_reduction_B1, 8,883 to 5 observed calls. Simulated blocks fall from 255/1,290 to 29/1,290 in `null_calibration.tsv`. | Neither estimates real-world specificity or accuracy. |
| 10 | The compact model gains 0.083 AP over length. | Paired amplicon bootstrap 95% intervals for the gain are 0.055–0.117 overall and 0.024–0.173 on short runs. See `results/final/ml_compact_vs_length_significance.tsv`. | Fixed predictions exclude model selection uncertainty. |
| 11 | B340 is an outlier (z=25.4) with all four somatic candidates. Excluding it gives rank correlation 0.9995. | B01–B10 and `robustness_table.tsv`. | Neither MSI nor the four mutations are confirmed. |
