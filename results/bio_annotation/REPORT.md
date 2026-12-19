# Biological Consequence Annotation Layer

## Що означають результати

Гомополімером називають кілька однакових нуклеотидів поспіль. Наприклад, A×6 означає шість літер A підряд. Якщо прилад прочитав сім, у таблиці це зміна `+1`. Причиною може бути як реальна відмінність у ДНК, так і помилка приладу.

**Чому важливе місце зміни?** У 273 із 448 ділянок повтор потрапляє в послідовність, що кодує білок. Там додавання або втрата одного нуклеотиду зсуває рамку зчитування. Наступні трійки нуклеотидів змінюються, і синтез білка може завершитися завчасно. Число 273 описує ділянки панелі. Воно не показує кількість мутацій у зразках.

| Приклад із панелі | Як читати прогноз |
|---|---|
| PTEN, A×6, +1 | За наявності додаткової A модель прогнозує раннє завершення синтезу білка. |
| PIK3CA, T×6 або C×5, −1 | В обох ділянках втрата одного нуклеотиду змінила б рамку зчитування. |
| MET, T×4, +1 | Повтор лежить в інтроні біля межі сплайсингу. За цими даними не можна встановити, чи зміниться обробка РНК. |

**Як перевіряли прогноз?** Ensembl VEP також оцінює наслідки варіантів. Із 1 996 запитаних комбінацій ділянки та зміни довжини для 1 247 знайшовся спільний транскрипт у двох наборах результатів. Решта 749 не увійшли до порівняння. Один ген може мати кілька версій РНК, тому отримали 6 881 порівняння за транскриптами. У 544 випадках модель не визначила наслідок. У решті 6 337 основна категорія збіглася з VEP. Обидва підходи використовують анотації Ensembl. Такий збіг не підтверджує наявності мутації.

**Як знайти свій приклад?** Відкрийте [таблицю ділянок](loci.tsv), знайдіть ген у `chp2_gene` і скопіюйте `locus_id`. У [таблиці наслідків](consequences.tsv) відфільтруйте цей ідентифікатор і потрібну зміну `length_delta`. Значення `0` відповідає еталонній довжині. Перевірте `transcript_id` та `annotation_status` перед читанням `consequence_type`. Частка `read_share` охоплює прочитання всієї групи зразків і може відрізнятися від частки в окремому зразку.

An optional, downstream-only layer that answers one question for every homopolymer in
the panel: *if this run were really one or more bases longer or shorter, what would that
do to the gene's transcripts and protein?* It doesn't change, filter or re-rank anything
the main analysis produces.

Code: `src/bio_consequence.py` (logic) and `src/bio_annotation.py` (data and outputs).
Config: `config/bio_annotation.yaml`. Tests: `tests/test_bio_annotation.py`.
[Summary](summary.tsv) · [Loci](loci.tsv) · [Transcript consequences](consequences.tsv) · [VEP comparisons](vep_comparison.tsv)

![Biological context of panel homopolymers](../figures/bio/01_biological_context.png)

## 1. Audit of the data and the existing pipeline

| Item | Finding |
|---|---|
| Raw data | 67 FASTQ files (38 tumor, 29 blood): **24,936,275 reads, 3,380,165,167 bases**, 0 malformed records |
| Homopolymer runs (≥ 4) in raw reads | **55,965,202 runs in 22,904,329 reads** (92 % of reads). These are counts in the raw reads, not loci. ATG/TAA/TAG/TGA inside raw reads were **not** treated as start or stop codons. |
| Unique loci | 448 in `results/main_summary/regions.tsv`: 430 primary plus 18 runs at panel edges. Each has hg19 coordinates (0-based, half-open BED convention) and a reference length. |
| How length is measured | A read counts for a locus only if both exact 9-base hg19 flanks are present with an uninterrupted run between them. The run length in the read minus the hg19 length gives `delta`. An independent minimap2 alignment check also exists (private outputs). |
| Candidate lengths | `allele_classes.tsv`: 1,486 locus × observed-change rows, each with pooled cohort read counts (`alt_reads`, `total_depth`, `pooled_vaf`) and the final class (`noise` / `germline` / `somatic` / `unresolved`). 36,229,679 locus-level read measurements in total. |
| Probabilities | The pipeline has **no calibrated per-length probability**. The per-length numbers are *shares of reads*, mostly sequencing error. They are carried here as read shares and never presented as genotype probabilities. |
| Strand / gene / transcript | Gene labels come from CHP2 hotspot names. There were no transcript IDs or transcription strand until this layer. |
| Assembly | `data/hg19.fasta`: UCSC hg19 (chr-prefixed). Same nuclear sequence as GRCh37. No locus is on chrM (whose hg19 and GRCh37 sequences differ), so the mitochondrial genetic code is not needed. |
| Baseline (before any change) | 76 tracked result files fingerprinted (SHA-256). Test suite: 59 passed, 1 failed (needs pysam), 3 modules not loadable (need pysam): pysam has no Windows build. The warm-up step reran in 1.3 s with identical TSV/CSV output. The full pipeline (~1 h, pysam/minimap2) can't run on Windows. |

## 2. Is biological annotation applicable here? Yes

* **Source:** Ensembl GRCh37 REST (`grch37.rest.ensembl.org`), assembly **GRCh37.p13**,
  gene set last updated **2013-09**. That gene set is Ensembl 75 = **GENCODE 19**, the
  last GENCODE release for GRCh37. It is served by Ensembl software release 116. Ensembl
  data is free to use without restriction. All answers are cached in
  `ensembl_cache.json` (committed), so reruns are offline and reproducible. The project's
  `popfreq.py` already uses this service.
* **Compatibility checks:**
  * chromosome names: Ensembl `2` ↔ hg19 `chr2`;
  * coordinates: BED 0-based half-open → Ensembl 1-based inclusive (`start + 1 … end`);
  * every one of the 448 catalogue runs matches the FASTA;
  * strand and CDS phase are handled by rebuilding each transcript exon by exon;
  * **263 of 263 complete protein-coding transcripts rebuilt from hg19 are identical to
    Ensembl's CDS, and their translations are identical to Ensembl's proteins.**
  * 15 more transcripts are 5′-incomplete models. Ensembl pads their CDS with `N` to set
    the reading frame. They are matched, flagged, and their protein effect is not
    interpreted.
* **Coverage:**

| | count |
|---|---|
| unique loci | 448 |
| unambiguously placed in hg19 (sequence matches, inside ≥ 1 transcript) | 448 |
| inside a CDS of the panel gene's canonical transcript | **273 (61 %)** |
| inside a CDS of any transcript | 275 |
| genes / transcripts touched | 61 / 391 |
| loci overlapping several genes (e.g. antisense or readthrough) | 76 |
| loci whose context differs between transcripts | 224 |
| loci with ambiguous 9-bp read flanks (existing pipeline flag) | 113 |
| loci whose canonical consequence **cannot** be determined | 5: 3 straddle an exon/intron edge (ABL1, ERBB2, AKT1), 2 straddle the CDS start/end (PIK3CA, KDR) |
| loci determined but within a splice region | 38 (flagged; interpret with care) |
| CHP2 gene label confirmed by Ensembl | 448 / 448 |

## 3. What was implemented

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
* **No file of the existing pipeline was changed.** The new config is separate on
  purpose: `config.yaml` is a make prerequisite, and editing it would trigger a rerun.

Outputs in `results/bio_annotation/`:

| file | unit | rows |
|---|---|---|
| `loci.tsv` | unique locus | 448 |
| `consequences.tsv` | locus × transcript × candidate length | 10,593 |
| `consequence_read_shares.tsv` | locus × transcript | 2,492 |
| `cds_validation.tsv` | protein-coding transcript | 278 |
| `vep_comparison.tsv` | variant × transcript | 6,881 |
| `summary.tsv` | aggregate statistics | |

The 1,934 candidate lengths are the locus × observed length change rows (including the
reference length). They are a different unit from the 55.97 M runs in raw reads and from
the 10,593 transcript-specific annotations.

## 4. Carrying the uncertainty forward

For each locus × transcript, the share of cohort reads that reports each length is summed
by consequence (`read_share_<term>`). This is an exact count of reads, not a probability
that anyone carries the variant. The terms can overlap: a frameshift can also carry
`premature_stop`. The existing read shares and classes are copied unchanged
(`read_share`, `alt_reads`, `existing_top_call`).

* Across the 273 coding loci (25.0 M read measurements), **3.4 % of reads report a length
  that would be a frameshift**. The median is 2.3 % per locus. This is the noise floor a
  frameshift caller faces at these spots.
* The top five, all ≥ 23 %:
  * PDGFRA G4: 38.7 % (the one-direction artifact found earlier);
  * SMARCB1 A7: 24.9 %;
  * TP53 G4 (two loci): 24.3 % and 23.5 %;
  * ATM T6: 23.3 %.
* In every coding locus, a ±1 change is a frameshift (273 / 273).
* Among lengths reported by ≥ 1 % of reads, no locus mixes consequence types: they are all
  ±1 or ±2 inside a CDS, so all frameshifts.
* Counting every observed length, **36 coding loci** also show ±3 lengths, which would be
  in-frame changes.

## 5. Real examples

| locus | run | where | length change → consequence | read share | existing class |
|---|---|---|---|---|---|
| ERBB4 chr2:212578380 | A×14 | intron, splice region (− strand) | −1 … −8, +1 … +8 → intron / splice region | 96 % of reads not 14 | noise / unresolved |
| NPM1 chr5:170837514 | T×13 | intron, splice region | −7 … +4 → intron / splice region | 85 % not 13 | noise / unresolved |
| PTEN chr10:89720812 | A×6 | CDS, codons 321–323, run starts at codon position 3 | **+1 → frameshift: `ACA AAA AAT` (Thr-Lys-Asn) → `ACA AAA AAA TGA` (Thr-Lys-Lys-Stop)**: new stop at aa 324, 80 aa before the normal end (p.Asn323LysfsTer2). −1 → frameshift, stop at aa 343. ±3 → in-frame. | +1: 1.6 % | **germline** (VP_4251, VAF 0.49) |
| PIK3CA chr3:178916857 | T×6 | CDS, codons 82–83 | −1 → frameshift, new stop at aa 99 (970 aa early) | 4.7 % | **somatic** (B340) |
| PIK3CA chr3:178916781 | C×5 | CDS, codons 56–58 | −1 → frameshift, new stop at aa 71 | 2.1 % | **somatic** (B340) |
| MET chr7:116411896 | T×4 | intron, splice region | +1 → intron / splice region | 2.9 % | **somatic** |

The two least stable runs in the panel (ERBB4 A14 and NPM1 T13) are both **intronic**.
Their large read-length scatter has no direct protein consequence, but they sit in splice
regions and are flagged. Two of the three somatic calls would truncate PIK3CA early. This
is a molecular consequence only: no clinical significance is claimed, and a frameshift
doesn't make a call more or less credible.

## 6. Regression testing and comparison with VEP

* **Ensembl VEP** (REST, same assembly) was run on a representative set: every locus at ±1,
  plus coding loci at ±2 and ±3. Of 1,996 requested locus × length changes, 1,247 (62.5 %)
  had at least one matching transcript in the observed-length table. The other 749 are
  excluded from agreement calculations. The 1,247 matched changes yielded 6,881
  variant × transcript comparisons.
  * Where this layer gives a consequence (6,337), the headline consequence agrees with
    VEP **in 100 % of comparisons** (frameshift 2,894, intron 2,134, non-coding exon 883,
    3′ UTR 282, in-frame 128, 5′ UTR 16).
  * The other 544 are cases this layer deliberately leaves undetermined: runs straddling
    an exon/intron edge, incomplete CDS models, and CDS-edge runs. VEP calls most of them
    frameshifts. For a run like AKT1 C4, which is 3 bases in the exon and 1 in the intron,
    whether the splice site or the protein is hit depends on which base is lost. The brief
    asks not to simplify such cases.
* **Tests:** Hand-checkable tests on a synthetic genome:
  * CDS; + and − strand giving identical results;
  * ±1, ±2, ±3;
  * a run starting mid-codon; a start codon split by an intron;
  * premature stop by frameshift and by an in-frame loss; no change;
  * two transcripts with different consequences; UTR and non-coding transcripts;
  * intron, splice region, and a run crossing an exon edge;
  * incompatible coding coordinates; an incomplete CDS;
  * a run absent from the FASTA; a locus with no annotation;
  * a full offline run, and the disabled layer writing nothing.
* **Baseline:** all 76 existing result files are byte-identical after the work. The suite
  went from 59 passed / 1 failed to 82 passed / 1 failed (the same pysam-only failure).
  The warm-up rerun gave identical tables.
* **Runtime:** the main pipeline is unchanged. The layer takes about 10 s from the cache
  and about 5 min on the first run, which fetches from Ensembl and VEP.

Accuracy, precision and recall were not computed: there is no ground truth for true
lengths, and the layer doesn't change any prediction.

## 7. Limitations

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

## 8. How to run

```sh
python -m src.bio_annotation            # uses the committed cache; ~10 s
python -m src.bio_annotation --offline  # guarantee no network access
make bio                                # same, via make; `make all BIO=0` skips it
python -m pytest -q tests/test_bio_annotation.py
```

## 9. Short scientific rationale (for the defence)

Length errors at homopolymers are the dominant artifact of Ion Torrent sequencing.
Biologically, they are also exactly the change that shifts the reading frame. 61 % of the
panel's homopolymers sit inside a protein-coding sequence, and at every one of them a
single extra or missing base would be a frameshift. So the sequencing noise this project
filters, about 3 % of reads at a typical coding run and up to 39 %, looks like a
truncating mutation if taken at face value. That is why a noise filter must come before
any biological reading, and not the other way round.

This layer adds that biological reading after the filter. It doesn't change the filter.
It rebuilds every transcript from the reference, agrees with Ensembl's CDS, proteins and
VEP wherever it gives an answer, and refuses to give one where the biology is genuinely
ambiguous.
