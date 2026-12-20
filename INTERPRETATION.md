# ALT panel review · hg19

**Panel design.** Six of the ten highest non-reference fractions have a forward–reverse gap above 20 percentage points. Start with ERBB4 T3 (82.9% vs 0.6%) and STK11 G3 (13.2% vs 70.7%). Check direction-specific read quality and alignment before attributing their instability to run length. The [secondary ranking](results/main_summary/rank_context.tsv) subtracts the median for ranked loci of the same length, requiring at least five loci. Pattern labels describe observations and do not establish causes.

**Long runs.** At ERBB4 A14 the median fraction differing from hg19 is 96.0%. Even relative to each sample’s most frequent length, 65.6% of reads differ. For NPM1 T13 the figures are 85.4% and 62.8%. The [modal comparison](results/main_summary/long_runs.tsv) measures dispersion at depth ≥30. A mode need not represent the genotype. Only 74 of 3,713 alleles have a combined population frequency. Missing annotations cannot establish rarity.

**Variant review.** Among observations at depth ≥30 with VAF 30–70%, depth ≥10 per direction and positive directional VAFs within a factor of three, 102 of 109 are classified as noise, six remain unresolved and one is germline-compatible. These are exploratory rules, not ground truth. The [cross-tabulation](results/main_summary/vaf_comparison.tsv) also includes low VAF (<5%), near-fixed (≥85%), intermediate and low-depth observations. [Inspect the 109 observations](results/main_summary/balanced_het.tsv).

| Example | Interpretation |
|---|---|
| PTEN A6 +1, blood | 195/397 supports heterozygosity. Ambiguous flanks and zero Q20 depth limit confidence. |
| FLT3 T3 −1, tumor B345 | 667/1,575 and 43.2% at Q20 support the signal. Origin remains unresolved without paired blood. |
| B340, tumor | All four somatic candidates have low confidence. IDH2 and MET lose alternate support at Q20. Both PIK3CA sites have inadequate Q20 depth and the sample has a QC warning. [Joint reads](results/main_summary/pik3ca_joint.tsv) also occur in blood. |

**ML for design.** On 1,392 loci with out-of-fold predictions, 96 have tumor noise ≥5%. Length ≥6 flags 38/96, raw compact predictions ≥5% flag 39/96, and the symmetric baseline flags 42/96 with four false positives. Compact improves average precision from 0.558 (length) to 0.642. Use the score for review prioritization. Low scores cannot certify stability. [Operating points](results/main_summary/ml_review.tsv) · [Precision–recall thresholds](results/main_summary/ml_pr.tsv).

**Robustness.** Each of four [possible repeat exclusions](results/main_summary/repeat_check.tsv) preserves the top ten, with Spearman ≥0.9987. Names alone cannot establish patient identity. The [eight clipped intervals](results/main_summary/clipped_runs.tsv) use zero-based half-open coordinates and are reported separately from 1,393 complete runs.
