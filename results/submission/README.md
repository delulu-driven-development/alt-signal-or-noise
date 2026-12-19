# ALT submission · Signal or noise?

Aggregate results; coordinates are hg19, BED-style 0-based half-open.

| File | Contents |
|---|---|
| hotspots.bed | One row per observed non-reference run length, `REF=…;OBS=…;ANCHOR=…` as in the ALT example. Join column 4 to `allele_id`. |
| regions.tsv | Per locus: median / mean / SD / CV / MAD / IQR / P90 of the wrong-length read share, tissue and strand medians, rank, bootstrap 95% CI, `region_category`. |
| classification.tsv | Per allele: counts of `final_noise`, `final_germline`, `final_somatic`, `final_unresolved` and the strongest call with its confidence. |
| candidate_evidence.tsv | Every non-noise signal: exact-flank VAF, alignment VAF, Q20 support, background, q-value, final class, confidence and main limitation. |
| final_classes.tsv | Observation counts by tissue × final class × confidence. |
| presentation.pdf | Eight slides for the defence. |

Region categories (primary loci): stable 318, consistently_unstable 55, quality_sensitive 27, potentially_unstable 21, insufficient_coverage 9.
Final classes (observations): germline 1, noise 56205, somatic 3, unresolved 874.

Germline and somatic are predicted classes: the cohort has no matched normals.
Rebuild with `make all DATA=data/raw` (needs the private FASTQ files).
