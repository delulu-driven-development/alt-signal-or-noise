# Reproducing the ALT analysis

Open [ALT.html](results/ALT.html) locally for the embedded figures and tables. The review archive supports inspection. Computation requires an authorized checkout of the private repository with symbolic links enabled.

## Setup

Reference environment: macOS, Python 3.13.18 and 16 GB RAM. See [installed versions](environment-jury.txt). Alignment shares an approximately 8 GB hg19 index and requires Unix fork support. Run from the project root. Load only trusted joblib files.

Copy the [private inputs](README.md#input-data) into `data/` before setup.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
test -s data/hg19.fasta || gzip -dk data/hg19.fasta.gz
```

## Check existing outputs

Run `make jury-check` to run tests, compare the catalog against hg19 and across three formats, check observation coverage, recompute prediction metrics and compare the metric registry with its root alias. This refreshes oof_check.tsv. Append `PY=python` to Make commands in an active environment.

The root registry, null calibration view, three summary exports and five submission paths use relative symlinks. Keep the checkout intact. Use the review ZIP for standalone copies.

## Recount from FASTQ

Run `make recount` in a separate fresh checkout. Existing BAMs stop the target before overwriting. It repeats exact counting, builds the alignment index and sorted BAMs, then runs validation, simulations, baseline training, nested validation, calibration, five ML v2 waves and report generation. Missing population or annotation caches may require network access. Avoid parallel Make jobs.

Use `make ml-v2` after baseline training, `make release` with existing measurements and predictions, or `make jury-notebooks` for five fresh kernels. Evaluation uses held-out predictions.

## Comparing runs

Compare table contents, IDs and metrics. Runtime, Excel and notebook metadata, model serialization and internal SVG IDs can differ. The review bundle is `results/ALT_review.zip`. ALT tables are in `results/submission/`. Keep raw data and sample-level records private.

## Recorded FASTQ run

The reference was local commit b9c23da, based on team version 3cf00c7. The original run performed exact counting and alignment in parallel, then BAM review, simulations, baseline training, calibration, nested validation and ML v2 with fresh experiment outputs. The recount target orders these steps sequentially.

- All 67 BAMs were rebuilt. Of 24,936,275 reads, 24,570,189 aligned.
- Core count, classification and alignment TSVs matched. Only docProps/core.xml metadata differed in the two Excel workbooks.
- Baseline short_oof.tsv predictions differed by at most 1.2 × 10⁻¹⁶. Of 71 ML v2 configurations, 68 matched byte for byte. Differences in E54 and E55 were below 6 × 10⁻¹⁷. See the [E78 metrics](notebooks/05_ml_v2_experiments.ipynb).
- Both null_calibration and fn_metrics simulations reproduced. This run did not include clinical validation.
