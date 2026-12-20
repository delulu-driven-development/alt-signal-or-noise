"""Build and execute notebooks/04_final_results.ipynb from results/final/ tables and figures."""

import nbformat as nbf
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
nb = nbf.v4.new_notebook()

cells = [
    nbf.v4.new_markdown_cell(
        "# ALT — Signal or Noise? Final Consolidated Results\n\n"
        "This notebook consolidates all verified quantitative findings, baseline comparisons, ML benchmarks, "
        "robustness analyses, and presentation figures from `results/final/` without re-running raw FASTQ alignment.\n\n"
        "- **Threshold:** `length >= 3` (confirmed by organizers)\n"
        "- **Master registry:** `KEY_NUMBERS.tsv` (190 programmatically generated metrics)"
    ),
    nbf.v4.new_code_cell(
        "from pathlib import Path\n"
        "import pandas as pd\n"
        "from IPython.display import Image, display\n\n"
        "ROOT = Path('..').resolve()\n"
        "FIN = ROOT / 'results/final'\n"
        "FIG = FIN / 'figures'\n"
        "pd.set_option('display.max_columns', 25)\n"
        "pd.set_option('display.width', 160)\n"
        "kn = pd.read_table(FIN / 'KEY_NUMBERS.tsv')\n"
        "print(f'Loaded KEY_NUMBERS.tsv: {len(kn)} metrics across {kn.section.nunique()} sections')\n"
        "kn.groupby('section').size()"
    ),
    nbf.v4.new_markdown_cell("## 1. Quantitative Picture & Panel Coverage (210 amplicons, 67 samples)"),
    nbf.v4.new_code_cell(
        "display(kn[kn.section.isin(['counts', 'records', 'classes'])][['id', 'metric', 'numerator', 'denominator', 'value', 'limitation']].head(30))\n"
        "print('\\nClass by tissue:')\n"
        "display(pd.read_table(FIN / 'class_by_tissue.tsv'))\n"
        "print('\\nClass by confidence:')\n"
        "display(pd.read_table(FIN / 'class_by_confidence.tsv'))"
    ),
    nbf.v4.new_markdown_cell("## 2. Instability vs Homopolymer Length (58/96 Short-Run Paradox Resolved)"),
    nbf.v4.new_code_cell(
        "display(pd.read_table(FIN / 'instability_definitions.tsv'))\n"
        "display(pd.read_table(FIN / 'length_conditional.tsv').round(4))\n"
        "display(Image(filename=str(FIG / 'F01_length_risk.png'), width=850))"
    ),
    nbf.v4.new_markdown_cell("## 3. Strand Asymmetry, Q20 Decomposition (Selection vs Filtering) & Indel Bias"),
    nbf.v4.new_code_cell(
        "print('Strand asymmetry by length:')\n"
        "display(pd.read_table(FIN / 'strand_by_length.tsv').round(4))\n"
        "print('\\nQ20 coverage retention by length:')\n"
        "display(pd.read_table(FIN / 'q20_coverage_by_length.tsv').round(4))\n"
        "print('\\nQ20 median shift decomposition (pp):')\n"
        "display(pd.read_table(FIN / 'q20_decomposition_by_length.tsv').round(3))\n"
        "print('\\nDeletion vs Insertion asymmetry by length:')\n"
        "display(pd.read_table(FIN / 'indel_asymmetry_by_length.tsv').round(4))\n"
        "display(Image(filename=str(FIG / 'F03_strand_q20_indel.png'), width=950))"
    ),
    nbf.v4.new_markdown_cell("## 4. Tissue / Run Batch Effect (Blood vs Tumor)"),
    nbf.v4.new_code_cell(
        "display(pd.read_table(FIN / 'blood_vs_tumor_by_length.tsv').round(3))\n"
        "display(Image(filename=str(FIG / 'F06_blood_vs_tumor.png'), width=850))"
    ),
    nbf.v4.new_markdown_cell("## 5. Classification Value vs Baseline Rules & Null Calibration"),
    nbf.v4.new_code_cell(
        "display(pd.read_table(FIN / 'classification_baselines.tsv'))\n"
        "print('\\nNull simulation calibration (3 scenarios x 430 blocks = 1,290 blocks):')\n"
        "display(pd.read_table(FIN / 'null_calibration_copy.tsv'))\n"
        "display(Image(filename=str(FIG / 'F04_classification_baselines.png'), width=850))"
    ),
    nbf.v4.new_markdown_cell("## 6. Unified ML Benchmark (All 1,392 Loci & Short 3–5 bp Loci)"),
    nbf.v4.new_code_cell(
        "ml = pd.read_table(FIN / 'ml_unified_benchmark.tsv')\n"
        "cols = ['scope', 'model', 'roc_auc', 'roc_auc_lo', 'roc_auc_hi', 'ap', 'ap_lo', 'ap_hi', 'hits@20', 'hits@50', 'hits@100', 'lift@50', 'panel_frac_rec50', 'panel_frac_rec80']\n"
        "display(ml[cols].round(3))\n"
        "print('\\nPaired amplicon-cluster bootstrap (ML_compact vs H1_length):')\n"
        "display(pd.read_table(FIN / 'ml_compact_vs_length_significance.tsv'))\n"
        "display(Image(filename=str(FIG / 'F05_ml_budget_curves.png'), width=850))"
    ),
    nbf.v4.new_markdown_cell("## 7. Robustness, Sensitivity & Sample B340"),
    nbf.v4.new_code_cell(
        "display(pd.read_table(FIN / 'robustness_table.tsv').round(3))\n"
        "display(Image(filename=str(FIG / 'F02_robustness_b340.png'), width=850))"
    ),
]

nb["cells"] = cells
nb["metadata"] = {
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
    "language_info": {"name": "python", "version": "3.13"},
}
out_path = ROOT / "notebooks/04_final_results.ipynb"
nbf.write(nb, out_path)
print("Wrote", out_path)
