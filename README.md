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

1. **Розминка.** Знаходить гомополімери довжиною ≥ 3 нуклеотиди, які повністю містяться в одному ампліконі. Для 210 ампліконів панелі отримано [1 393 повні повтори](results/tables/hp_catalog.tsv).
2. **Основна задача.** Рахує, як відтворюється довжина кожного гомополімера в ридах, збирає статистику по когорті, складає рейтинг нестабільних регіонів і класифікує варіанти.
3. **Бонус.** ML-модель, яка за контекстом послідовності передбачає, де з'явиться шум.

## Структура

```
alt-signal-or-noise/
├── config/config.yaml         # шляхи та пороги
├── data/                      # не в git, крім panel.bed
│   ├── raw/                   # FASTQ
│   ├── reference/             # hg19.fa + індекси
│   ├── panel/panel.bed        # 210 ампліконів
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
│   ├── tables/notebook/.gitkeep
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
samtools faidx data/reference/hg19.fa
bwa index data/reference/hg19.fa
```

Кроки, для яких вихідний файл уже існує, пропускаються. Щоб перерахувати крок, видаліть його вихідний файл.

Окремі кроки:

```bash
# Розминка: каталог гомополімерів
uv run python -m src.homopolymers.find_hp \
    --bed data/panel/panel.bed --ref data/reference/hg19.fa \
    -o results/tables/hp_catalog.tsv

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
| `results/tables/hp_catalog.tsv`          | `hp_id, chrom, start, end, base, length, gene, amplicon_id, in_primer`                        |
| `results/tables/coverage.tsv`            | `sample, amplicon_id, mean_depth`                                                             |
| `results/tables/hp_metrics.tsv`          | `sample, hp_id, depth, n_m2, n_m1, n_0, n_p1, n_p2, fwd, rev`                                 |
| `results/tables/cohort_ranking.tsv`      | `hp_id, mean_indel_frac, sd, cv, n_samples, rank`                                             |
| `results/tables/variants_classified.tsv` | `sample, hp_id, change, depth, alt_reads, vaf, p_value, strand_bias, pop_freq, class, reason` |
| `results/models/noise_model.pkl`         | модель шуму                                                                                   |
| `results/figures/*.png`                  | heatmap, розподіли VAF, топ нестабільних регіонів, SHAP                                       |

## Домовленості

- **Межі амплікона.** Якщо повтор продовжується за межами амплікона в hg19, його виключаємо повністю, навіть коли всередині є три або більше однакових основ. Повний повтор може починатися чи закінчуватися точно на межі. Фрагменти різних ампліконів не об’єднуємо.
- **Координати.** BED і внутрішні таблиці рахують з 0 (полуінтервал `[start, end)`). VCF, gnomAD і dbSNP рахують з 1. Перерахунок робиться лише через `src/utils/genome.py`.
- **Дублікати не прибираємо.** В ампліконному секвенуванні однакові риди — норма.
- **Довжину гомополімера рахуємо безпосередньо в риді**, а не за позицією індела в CIGAR. Враховуються лише риди, що повністю перекривають гомополімер із «якорем» ≥ N баз з кожного боку (N задається в `config.yaml`).
- **Пороги** (мінімальна глибина, межі VAF, рівень значущості) зберігаються лише в `config/config.yaml`, не в коді.
- **Таблиці** читаються й записуються через `src/utils/io.py`, щоб схема колонок була однакова в усіх скриптах.
