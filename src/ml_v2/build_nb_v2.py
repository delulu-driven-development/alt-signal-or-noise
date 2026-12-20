"""Build notebooks/05_ml_v2_experiments.ipynb."""

from pathlib import Path
import nbformat as nbf

ROOT = Path(__file__).resolve().parents[2]
nb = nbf.v4.new_notebook()

cells = [
    nbf.v4.new_markdown_cell(
        "# ML v2 · Autonomous Experimental Benchmark (Sequence-Only Ion Torrent Noise Prediction)\n\n"
        "- **Strict Protocol:** Exact same 1,392 loci (`noise_tumor >= 0.05` -> 96 unstable all, 58 unstable on 3–5 bp), "
        "3-seed × 5-fold amplicon-grouped CV (`GroupKFold` by `amplicon_id`), sequence-only features (zero sequencing measurements at inference).\n"
        "- **Baseline Preserved:** `results/ml/` untouched (`E02_base_compact` = official baseline)."
    ),
    nbf.v4.new_code_cell(
        "from pathlib import Path\n"
        "import pandas as pd\n"
        "from IPython.display import Image, display\n\n"
        "ROOT = Path('..').resolve()\n"
        "OUT = ROOT / 'results/ml_v2'\n"
        "FIG = OUT / 'figures'\n"
        "pd.set_option('display.max_columns', 25)\n"
        "pd.set_option('display.width', 180)\n"
        "log = pd.read_table(OUT / 'experiment_log.tsv')\n"
        "print(f'Total logged experiments: {len(log)}')\n"
        "display(log.sort_values('short_ap', ascending=False)[['exp_id','name','family','all_ap','all_hits50','short_ap','short_auc','short_hits20','short_hits50','delta_short_ap_vs_base','runtime_sec']].head(20))"
    ),
    nbf.v4.new_markdown_cell("## 1. Experiment Trajectory Across All Controlled Runs"),
    nbf.v4.new_code_cell("display(Image(filename=str(FIG / 'ML01_experiment_trajectory.png'), width=850))"),
    nbf.v4.new_markdown_cell("## 2. Feature Ablation & Practical Triage Gain (Top-20 Short Runs)"),
    nbf.v4.new_code_cell("display(Image(filename=str(FIG / 'ML03_ablation_and_hits20.png'), width=900))"),
    nbf.v4.new_markdown_cell("## 3. Precision-Recall & Review-Budget Curves (All & Short 3–5 bp)"),
    nbf.v4.new_code_cell(
        "fcmp = pd.read_table(OUT / 'final_comparison.tsv')\n"
        "cols = ['model','all_auc','all_ap','all_hits@20','all_hits@50','all_hits@100','all_frac_rec50','all_frac_rec80','short_auc','short_ap','short_hits@20','short_hits@50','short_hits@100','short_frac_rec50','short_frac_rec80']\n"
        "display(fcmp[cols].round(3))\n"
        "display(Image(filename=str(FIG / 'ML02_pr_and_budget_curves.png'), width=920))"
    ),
    nbf.v4.new_markdown_cell("## 4. Paired Amplicon-Cluster Bootstrap Significance (1,000 draws)"),
    nbf.v4.new_code_cell(
        "sig = pd.read_table(OUT / 'final_significance.tsv')\n"
        "display(sig[['model','baseline','scope','delta_ap','delta_ap_lo','delta_ap_hi','p_ap','delta_auc','p_auc','delta_h20','delta_h50']].round(4))"
    ),
    nbf.v4.new_markdown_cell("## 5. Full Experiment Log (All Runs, Including Failed / Non-Improving Hypotheses)"),
    nbf.v4.new_code_cell("display(log[['exp_id','name','family','feature_set','target','all_ap','short_ap','short_auc','short_hits20','short_hits50','delta_all_ap_vs_base','delta_short_ap_vs_base']])"),
]

nb["cells"] = cells
nb["metadata"] = {
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
    "language_info": {"name": "python", "version": "3.13"},
}
out = ROOT / "notebooks/05_ml_v2_experiments.ipynb"
nbf.write(nb, out)
print("Wrote", out)
