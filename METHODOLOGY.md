# Interpreting the ALT analysis

## From coordinates to ranks

We use hg19 and zero-based, half-open BED intervals. One flanking base on each side of an amplicon identifies partial runs. The reported analysis uses the ALT-approved cutoff of ≥3 bases. Set `homopolymers.min_length` in `config/config.yaml` and run `make warmup` to rebuild the catalog. Changing the cutoff requires fresh downstream results. The published estimates and trained models describe the original cutoff.

An independent search in `src/jury.py` verifies coordinates, bases, lengths, sort order and agreement across CSV, XLSX and TSV. Eight partial runs appear in [clipped runs](results/main_summary/clipped_runs.tsv).

We count file–locus pairs. Files may represent repeated observations of one person. Among 93,331 pairs, 285 have no coverage, 2,830 have depth 1–29 and 90,216 reach depth 30. We measure length differences relative to hg19 and rank loci by the median non-reference fraction across adequately covered files. Requiring ten files leaves 1,370 ranked loci. The other 23 remain unranked.

## Definitions of instability

The [definitions table](results/final/instability_definitions.tsv) distinguishes 103 loci with median ≥5% from 58 consistently unstable loci. Excluding B340 leaves 102 by the first rule and preserves the entire top ten. The [67 leave-one-out runs](results/final/loso.tsv) may retain other samples from the same patient.

ML uses tumor alignments for 1,392 loci. A median non-reference fraction ≥5% marks 58/1,354 short runs and 38/38 longer runs. Ranking within this panel cannot establish transferability. The [paired analysis](results/final/paired_ap.tsv) resamples whole amplicons with replacement and applies identical weights to both sets of fixed predictions.

## From observations to review

The 158,306 classification records cover variant lengths within files. A locus may have several alternate lengths. B1 requires depth ≥30, ≥5 alternate reads and VAF of 5–70% or ≥85%. All five final positives appear among its 8,883 calls. Another 1,126 records remain unresolved. The four somatic candidates and one germline candidate need confirmation. With 3% injected VAF, [simulations](results/main_summary/fn_metrics.tsv) produced calls in 315/5,040 trials. Clinical sensitivity remains unknown.
