# Jury guide

| Criterion | Evidence | Limitation |
|---|---|---|
| Correctness and completeness (35%) | [Catalog](notebooks/01_warmup.ipynb), [analysis](notebooks/02_main_task.ipynb), [ALT files](results/submission/) | 23 loci lack ranking depth |
| Biological soundness (25%) | [Evidence](CLAIMS_AND_EVIDENCE.md), [limitations](LIMITATIONS.md) | No independent labels or matched normals |
| Cohort statistics (15%) | [Ranking](results/main/regions.tsv), [LOSO](results/final/loso.tsv) | 23 unranked loci |
| ML (15%) | [71 comparisons](results/final/oof_check.tsv), [intervals](ML_V2_REPORT.md) | Repeated selection on the same data |
| Presentation and reproducibility (10%) | [Results](notebooks/04_final_results.ipynb), [commands](REPRODUCIBILITY.md), [questions](JURY_QA.md) | Computation requires the private checkout |
