# Biological Consequence Annotation Layer

## Що означають результати

У 947 із 1393 ділянок (68%) повтор лежить у частині транскрипту, яка кодує білок.

Для 947 ділянок модель прогнозує зсув рамки зчитування за зміни довжини на один нуклеотид.

Клітина читає код трійками нуклеотидів. Втрата або додавання одного нуклеотиду змінює поділ на трійки. Через це синтез білка може завершитися раніше.

Для 3380 із 6594 комбінацій ділянки та зміни довжини вдалося зіставити принаймні один транскрипт з Ensembl VEP.

Модель визначила наслідок у 16581 із 17815 порівнянь транскриптів. Частка збігів за основною категорією становить 99.97%.

Анотація описує можливий наслідок зміни довжини. Її не використовують для підтвердження мутації або визначення походження сигналу.

## Catalogue and evidence

The analysis uses 1,393 complete hg19 homopolymers of length ≥ 3 bp, each contained in one of 210 amplicons. The 3,713 nonreference length changes and the reference lengths yield 5,106 locus–length pairs. A single pair can have several transcript-specific consequences.

![Canonical transcript context](../figures/bio/01_biological_context.png)

## Implementation

* `src/bio_consequence.py` has pure functions, with no input/output:
  * rebuilds each transcript from hg19 in the direction of transcription (reverse
    complement for − strand), so introns never enter the CDS and codons split by an intron
    are joined correctly;
  * takes the frame from the annotated translation start, never from an ATG search;
  * locates the run as CDS, UTR, intron, non-coding exon, splice site (±1–2), splice
    region (exon 1–3 / intron 3–8), or crossing an exon or CDS edge;
  * re-translates the altered transcript to its first stop;
  * reports SO terms (several per candidate are allowed), codons, amino acids, frame,
    new-stop position and distance to the reference stop.
* `src/bio_annotation.py` handles data and outputs: Ensembl fetch and cache, CDS and
  protein validation, all locus × transcript × candidate rows, read-share propagation,
  per-locus summary, the VEP comparison, and the figure.
* **Off switch:** `enabled: false` in `config/bio_annotation.yaml`, or `make all BIO=0`.
  The `make bio` step can't stop `make all` if it fails.

## Output tables

| File | Unit | Rows |
|---|---|---:|
| [`loci.tsv`](loci.tsv) | unique locus | 1,393 |
| [`consequences.tsv`](consequences.tsv) | locus × transcript × candidate length | 26,934 |
| [`consequence_read_shares.tsv`](consequence_read_shares.tsv) | locus × transcript | 7,410 |
| [`cds_validation.tsv`](cds_validation.tsv) | protein-coding transcript | 279 |
| [`vep_comparison.tsv`](vep_comparison.tsv) | variant × transcript | 17,815 |
| [`summary.tsv`](summary.tsv) | aggregate statistic | 62 |

## Carrying uncertainty forward

For each locus × transcript, the share of cohort reads that reports each length is summed
by consequence (`read_share_<term>`). This is an exact count of reads, not a probability
that anyone carries the variant. The terms can overlap: a frameshift can also carry
`premature_stop`. The existing read shares and classes are copied unchanged
(`read_share`, `alt_reads`, `existing_top_call`).

## Validation and interpretation

Each comparison uses the transcript accession and the same length change. The agreement denominator excludes undetermined consequences. Exon and CDS boundaries describe transcript structure and are independent of amplicon coverage.

| Section | Metric | Value |
|---|---|---:|
| units | unique loci | 1393 |
| units | candidate lengths (locus x observed length incl. reference) | 5106 |
| units | transcript-specific annotations (locus x transcript x candidate) | 26934 |
| units | locus x transcript pairs | 7410 |
| localisation | loci whose run matches hg19 | 1393 |
| localisation | loci inside >=1 Ensembl transcript | 1393 |
| localisation | intergenic loci | 0 |
| localisation | loci overlapping several genes | 233 |
| localisation | loci whose context differs between transcripts | 720 |
| localisation | loci with ambiguous 9-bp read flanks (existing pipeline flag) | 360 |
| localisation | CHP2 gene label confirmed by Ensembl | 1393 |
| genes | genes touched | 61 |
| genes | transcripts touched | 395 |
| cds | protein-coding transcripts rebuilt | 279 |
| cds | rebuilt CDS identical to Ensembl | 264 |
| cds | translated protein identical to Ensembl | 264 |
| cds | 5'-incomplete CDS (identical after Ensembl's N padding; not interpreted) | 15 |
| cds | loci inside a CDS (any transcript) | 952 |
| cds | loci inside the CDS of the panel gene's canonical transcript | 947 |
| cds | loci inside the CDS of any gene's canonical transcript | 947 |
| cds | share of loci inside a canonical CDS (any gene) | 0.68 |
| context (canonical transcript) | cds | 947 |
| context (canonical transcript) | intron | 405 |
| context (canonical transcript) | 3utr | 22 |
| context (canonical transcript) | exon_intron | 13 |
| context (canonical transcript) | 5utr | 3 |
| context (canonical transcript) | cds_boundary | 3 |
| status (canonical transcript) | annotated | 1272 |
| status (canonical transcript) | splice_caveat | 105 |
| status (canonical transcript) | crosses_exon_boundary | 13 |
| status (canonical transcript) | cds_boundary | 3 |
| status | loci where the canonical consequence cannot be determined | 16 |
| status | loci determined but next to a splice site (interpret with care) | 105 |
| candidates: locus x canonical transcript x observed length change | frameshift_variant | 2369 |
| candidates: locus x canonical transcript x observed length change | intron_variant | 1176 |
| candidates: locus x canonical transcript x observed length change | intron_variant,splice_region_variant | 236 |
| candidates: locus x canonical transcript x observed length change | 3_prime_UTR_variant | 76 |
| candidates: locus x canonical transcript x observed length change | frameshift_variant,splice_region_variant | 68 |
| candidates: locus x canonical transcript x observed length change | non_coding_transcript_exon_variant | 53 |
| candidates: locus x canonical transcript x observed length change | inframe_deletion | 34 |
| candidates: locus x canonical transcript x observed length change | splice_acceptor_variant,splice_region_variant | 27 |
| candidates: locus x canonical transcript x observed length change | inframe_insertion | 20 |
| candidates: locus x canonical transcript x observed length change | 5_prime_UTR_variant | 11 |
| candidates: locus x canonical transcript x observed length change | not_determined | 10 |
| candidates: locus x canonical transcript x observed length change | splice_donor_variant,splice_region_variant | 6 |
| candidates: locus x canonical transcript x observed length change | stop_lost,frameshift_variant | 4 |
| candidates: locus x canonical transcript x observed length change | stop_gained,inframe_deletion | 2 |
| candidates: locus x canonical transcript x observed length change | intron_variant,splice_donor_variant,splice_region_variant | 2 |
| candidates: locus x canonical transcript x observed length change | inframe_deletion,splice_region_variant | 1 |
| reads | reads measured across all loci and samples (existing pipeline) | 129256772 |
| uncertainty | loci where +-1 base gives a frameshift in a canonical CDS (any gene) | 947 |
| uncertainty | loci whose plausible altered lengths (>=1% of reads) differ in consequence (canonical) | 0 |
| uncertainty | loci whose observed altered lengths (any read) differ in consequence (canonical) | 56 |
| vep | requested locus x length changes | 6594 |
| vep | locus x length changes with a transcript comparison | 3380 |
| vep | locus x length changes without a transcript comparison | 3214 |
| vep | variant x transcript comparisons | 17815 |
| vep | comparisons where we give a consequence | 16581 |
| vep | agreement on headline consequence | 0.9997 |

## Limitations

* **Gene set:** Ensembl 75 / GENCODE 19 (2013), the last for GRCh37. Newer transcripts
  are missing.
* **Canonical transcript** means Ensembl's canonical one, with the panel gene preferred
  when genes overlap. Every other transcript is still reported in `consequences.tsv`.
* **Splice effects** are only flagged by position. Splicing is not predicted (no
  SpliceAI). Nonsense-mediated decay is not modelled.
* **Read shares** are pooled over the cohort (per-sample tables are private). They are
  frequencies of observed read lengths, dominated by sequencing error. They are not
  genotype probabilities.
* **Edge runs:** runs straddling an exon or CDS edge, and incomplete transcript models,
  are reported as *not determined* by design.
* **ClinVar** was not added. Exact matching of homopolymer alleles needs allele
  normalisation, and the main analysis already matches gnomAD/dbSNP. Pathogenicity is
  never inferred from a frameshift or from the gene.

## How to run

```sh
python -m src.bio_annotation            # uses the committed cache
python -m src.bio_annotation --offline  # guarantee no network access
make bio                                # same, via make; `make all BIO=0` skips it
python -m pytest -q tests/test_bio_annotation.py
```
