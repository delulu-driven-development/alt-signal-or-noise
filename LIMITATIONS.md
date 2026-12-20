# Study limitations

1. **Unpaired samples.** No metadata link B3xx tumors to VP_xxxx blood samples. Origin labels are predictions. FLT3 T3 −1 in B345 remains unresolved despite VAF 42.3% and Q20 VAF 43.2%.
2. **No independent labels.** No Sanger, Illumina or ddPCR confirmation is available. On observed data we assess review workload and agreement. False positive rates, sensitivity and null calibration depend on simulations in `null_calibration.tsv` and `fn_metrics.tsv`.
3. **Limited evidence for all five candidates.** PTEN A6 +1 in VP_4251 blood has ambiguous 9 bp flanks and zero Q20 depth. All four somatic candidates come from flagged sample B340. IDH2 and MET have zero alternate support after Q20 filtering. **None is a confirmed mutation.**
4. **Sparse annotations.** Only 74 of 3,713 alleles have combined gnomAD/dbSNP frequency information. Five reach 1%. Sequencing and filtering also affect gnomAD v2.1 indels. Missing frequency cannot establish rarity.
5. **Possible replicates.** B351_26/B351_27 and B355/B355_2 may represent repeated samples. Identity remains unverified. Excluding possible repeats gives Spearman 0.999 and 10/10 top loci retained in `robustness_table.tsv`.
6. **Exact flanks.** Flank errors exclude reads. For 360/1,393 loci, `hg19_matches9 > 1`. Independent minimap2 alignments provide a cross-check in `results/alignment/`.
7. **Model scope.** Training covers one 210-amplicon panel (Pool=1) and one Ion Torrent chemistry. The assumed flow order lacks confirmation from the BAM `@RG FO` field. Despite a gain of 0.083 AP, the model misses about 59% of unstable loci at a 5% cutoff. A low prediction cannot certify stability.
8. **Dependence.** ML splits and bootstrap intervals group by amplicon_id. Base-specific logistic regression p-values in `s2_length.py` do not account for within-amplicon correlation.
