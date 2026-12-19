# Signal or Noise? Filtering Homopolymer Artifacts in Cancer Sequencing Panel

KSE Winter Omics Hackathon · задача від ALT

## Про що проєкт

Гомополімери — ділянки ДНК з однакових нуклеотидів підряд (`AAAAAA`). Секвенатор часто читає їх на 1–2 букви довшими або коротшими. Для кожної такої різниці ми визначаємо, звідки вона взялася:

| Клас          | Ознаки                                                                                   |
| ------------- | ---------------------------------------------------------------------------------------- |
| **Шум**       | Низька частка ридів, стабільно присутня в багатьох зразках, часто лише на одному ланцюгу |
| **Germline**  | Є і в пухлині, і в крові; VAF ≈ 50% (гетерозигота) або ≈ 100% (гомозигота)               |
| **Соматична** | Є в пухлині й статистично перевищує фон шуму цієї позиції; у крові відсутня              |

Що робить проєкт:

1. **Розминка.** Знаходить усі гомополімери довжиною ≥ 4 у 210 ампліконах панелі.
2. **Основна задача.** Рахує, як відтворюється довжина кожного гомополімера в ридах, збирає статистику по когорті, складає рейтинг нестабільних регіонів і класифікує варіанти.
3. **Бонус.** ML-модель, яка за контекстом послідовності передбачає, де з'явиться шум.

## Структура

```
alt-signal-or-noise/
├── config/config.yaml         # шляхи та пороги
├── data/                      # не в git
│   ├── raw/                   # вміст BioHackathon_ALT_2026.zip:
│   │   ├── tumor/, blood/     #   FASTQ
│   │   ├── hg19.fasta         #   референс (+ .fai, створюється автоматично)
│   │   ├── OncoPanel_Hotspot_210_Designed.bed           # 210 ампліконів
│   │   └── hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed  # COSMIC hotspot-и + гени
│   └── external/              # gnomAD / dbSNP для регіонів панелі
├── src/
│   ├── pipeline/              # align.sh, coverage.py
│   ├── homopolymers/          # find_hp.py, count_hp_lengths.py
│   ├── analysis/              # cohort_stats.py, classify_variants.py, annotate_popfreq.py
│   ├── ml/                    # features.py, train.py, predict.py, explain.py
│   ├── viz/                   # make_figures.py
│   └── utils/                 # io.py, genome.py
├── results/
│   ├── bam/                   # не в git
│   ├── tables/                # hp_catalog, hp_metrics, cohort_ranking, variants_classified
│   ├── models/
│   └── figures/
├── tests/
├── uv.lock
└── README.md
```

## Встановлення

### Python-залежності (uv)

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh   # якщо uv ще немає
uv sync
```

Індекс референсу будується один раз (~1 год, кілька ГБ RAM):

```bash
samtools faidx data/raw/hg19.fasta
bwa index data/raw/hg19.fasta
```

Кроки, для яких вихідний файл уже існує, пропускаються. Щоб перерахувати крок, видаліть його вихідний файл.

Окремі кроки:

```bash
# Розминка: каталог гомополімерів (шляхи за замовчуванням беруться з config/config.yaml)
uv run python -m src.homopolymers.find_hp

# Вирівнювання одного зразка
bash src/pipeline/align.sh data/raw/S1.fastq.gz results/bam/S1.bam

# Метрики довжин по всіх зразках
uv run python -m src.homopolymers.count_hp_lengths \
    results/tables/hp_catalog.tsv results/bam/*.bam \
    -o results/tables/hp_metrics.tsv

# Статистика по когорті та класифікація
uv run python -m src.analysis.cohort_stats
uv run python -m src.analysis.classify_variants
uv run python -m src.analysis.annotate_popfreq

# ML та графіки
uv run python -m src.ml.train
uv run python -m src.viz.make_figures
```

Тести:

```bash
uv run pytest
```

## Вихідні файли

| Файл                                     | Зміст                                                                                         |
| ---------------------------------------- | --------------------------------------------------------------------------------------------- |
| `results/tables/hp_catalog.tsv`          | `hp_id, chrom, start, end, locus, base, length, gene, amplicon_id, dist_to_edge, in_primer, hotspot_ids` |
| `results/tables/hp_catalog.bed`          | той самий каталог у BED6 для IGV / bedtools                                                   |
| `results/tables/coverage.tsv`            | `sample, amplicon_id, mean_depth`                                                             |
| `results/tables/hp_metrics.tsv`          | `sample, hp_id, depth, n_m2, n_m1, n_0, n_p1, n_p2, fwd, rev`                                 |
| `results/tables/cohort_ranking.tsv`      | `hp_id, mean_indel_frac, sd, cv, n_samples, rank`                                             |
| `results/tables/variants_classified.tsv` | `sample, hp_id, change, depth, alt_reads, vaf, p_value, strand_bias, pop_freq, class, reason` |
| `results/models/noise_model.pkl`         | модель шуму                                                                                   |
| `results/figures/*.png`                  | heatmap, розподіли VAF, топ нестабільних регіонів, SHAP                                       |

## Розминка: результат

`find_hp` знаходить **448 гомополімерів довжиною ≥ 4** у 194 з 210 ампліконів (50 генів):

| Довжина | 4 | 5 | 6 | 7 | 8 | 13 | 14 |
| ------- | - | - | - | - | - | -- | -- |
| Кількість | 311 | 96 | 25 | 9 | 5 | 1 | 1 |

Найдовші: `ERBB4` poly-A ×14 (chr2:212578380-212578393), `NPM1` poly-T ×13 (chr5:170837514-170837526), далі poly-T ×8 у `PTEN` і `ATM`.
67 гомополімерів лежать ближче ніж 5 bp до краю амплікона (`in_primer = True`), а 69 перекриваються з відомими COSMIC hotspot-ами (`hotspot_ids`).

Як рахується:

- серія на краю амплікона не обрізається межею BED, бо послідовність береться з запасом `edge_pad`;
- `dist_to_edge` — відстань до найближчого краю амплікона; від'ємне значення означає, що серія виходить за межі амплікона;
- ген визначається за перекриттям амплікона з `hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed` (`CHP2_<GENE>_<n>`); кожен з 210 ампліконів отримує рівно один ген.

## Домовленості

- **Координати.** BED і внутрішні таблиці рахують з 0 (полуінтервал `[start, end)`). VCF, gnomAD і dbSNP рахують з 1. Перерахунок робиться лише через `src/utils/genome.py`.
- **Дублікати не прибираємо.** В ампліконному секвенуванні однакові риди — норма.
- **Довжину гомополімера рахуємо безпосередньо в риді**, а не за позицією індела в CIGAR. Враховуються лише риди, що повністю перекривають гомополімер із «якорем» ≥ N баз з кожного боку (N задається в `config.yaml`).
- **Пороги** (мінімальна глибина, межі VAF, рівень значущості) зберігаються лише в `config/config.yaml`, не в коді.
- **Таблиці** читаються й записуються через `src/utils/io.py`, щоб схема колонок була однакова в усіх скриптах.
