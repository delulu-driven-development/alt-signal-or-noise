# Jury guide

| Criterion | Evidence | Limitation |
|---|---|---|
| Correctness and completeness (35%) | [Catalog](notebooks/01_warmup.ipynb), [analysis](notebooks/02_main_task.ipynb), [ALT files](results/submission/) | 23 loci lack ranking depth |
| Biological soundness (25%) | [Evidence](results/submission/candidate_evidence.tsv), [limitations](METHODOLOGY.md) | No independent labels or matched normals |
| Cohort statistics (15%) | [Ranking](results/main/regions.tsv), [LOSO](results/final/loso.tsv) | 23 unranked loci |
| ML (15%) | [71 comparisons](results/final/oof_check.tsv), [intervals](notebooks/05_ml_v2_experiments.ipynb) | Repeated selection on the same data |
| Presentation and reproducibility (10%) | [Results](notebooks/04_final_results.ipynb), [commands](REPRODUCIBILITY.md) | Computation requires the private checkout |
