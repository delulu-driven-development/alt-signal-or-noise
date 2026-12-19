# ALT submission · Signal or noise?

## Що показав аналіз панелі ALT

У [каталозі](../warmup/homopolymers.tsv) є 430 основних повторів. Для 421 вистачило даних щонайменше з 10 зразків. У [таблиці ділянок](regions.tsv) також є 18 повторів на межах ампліконів.

Найбільшу частку прочитань із довжиною, відмінною від еталонної, мають ERBB4 A×14 (96.0%), NPM1 T×13 (85.4%), ATM T×8 (45.6%). У дужках наведено медіану за зразками. Високе значення вказує на нестабільність вимірювання. Саме по собі воно не доводить наявності мутації.

Із 57083 спостережень модель віднесла 56205 до шуму. Ще 874 залишилися без остаточного висновку. Кількість імовірних спадкових варіантів становить 1, соматичних — 3. Усі соматичні сигнали походять з одного зразка. Сигналів зі спільного амплікону в одному зразку — 2. Без парних контрольних зразків походження варіантів залишається припущенням. [Докази та обмеження для кожного кандидата](candidate_evidence.tsv).

[Модель для проєктування панелей](../../notebooks/03_ml.ipynb) розрізняє повтори довжиною 4–5 нуклеотидів за порогом шуму 5 % з AUROC 0.77. Це оцінка здатності моделі ранжувати ділянки за ризиком помилки.

## Як зіставити результати

У [BED](hotspots.bed) кожен із 1486 варіантів має окремий рядок. Зіставте четверту колонку з `allele_id` у [класифікації](classification.tsv). За полями `chrom`, `start`, `end` знайдіть ділянку в [рейтингу](regions.tsv). Додатне значення `delta` означає вставку, від’ємне означає делецію. Один варіант може мати різну класифікацію в різних зразках. Стовпці `final_*` містять кількість спостережень кожного класу, а `top_call` показує найсильніший сигнал.

[Таблиця доказів](candidate_evidence.tsv) містить 9 відібраних сигналів. Статус `unresolved` означає, що даних недостатньо або перевірки суперечать одна одній. Низьке покриття саме по собі не є доказом шуму.

## Файли для перевірки

Координати в BED і таблиці ділянок наведено для hg19. Відлік починається з нуля, права межа не входить до інтервалу. Таблиця доказів містить скорочені позначення зразків.

| File                   | Contents                                                                                                                                                   |
| ---------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------- |
| hotspots.bed           | One row per observed non-reference run length, `REF=…;OBS=…;ANCHOR=…` as in the ALT example. Join column 4 to `allele_id`.                                 |
| regions.tsv            | Per locus: median / mean / SD / CV / MAD / IQR / P90 of the wrong-length read share, tissue and strand medians, rank, bootstrap 95% CI, `region_category`. |
| classification.tsv     | Per allele: counts of `final_noise`, `final_germline`, `final_somatic`, `final_unresolved` and the strongest call with its confidence.                     |
| candidate_evidence.tsv | Selected candidates with exact-flank VAF, alignment VAF, Q20 support, background, q-value, final class, confidence and main limitation.                    |
| final_classes.tsv      | Observation counts by tissue × final class × confidence.                                                                                                   |

Region categories (primary loci): stable 318, consistently_unstable 55, quality_sensitive 27, potentially_unstable 21, insufficient_coverage 9.
Final classes (observations): germline 1, noise 56205, somatic 3, unresolved 874.

Germline and somatic are predicted classes: the cohort has no matched normals.
Rebuild with `make all DATA=data/raw` (needs the private FASTQ files).

## Як читати біологічну анотацію

- У 273 із 448 ділянок (61%) повтор лежить у частині транскрипту, яка кодує білок.
- Для 273 ділянок модель прогнозує зсув рамки зчитування за зміни довжини на один нуклеотид.
- Клітина читає код трійками нуклеотидів. Втрата або додавання одного нуклеотиду змінює поділ на трійки. Через це синтез білка може завершитися раніше.
- Для 1247 із 1996 комбінацій ділянки та зміни довжини вдалося зіставити принаймні один транскрипт з Ensembl VEP.
- Модель визначила наслідок у 6337 із 6881 порівнянь транскриптів. Частка збігів за основною категорією становить 100%.

Прогноз не змінює клас сигналу. Дивіться слайд 8 та [звіт](../bio_annotation/REPORT.md).
