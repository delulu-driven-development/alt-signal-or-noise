"""Aggregate diagnostics shared by the two analysis notebooks."""

import matplotlib.pyplot as plt
import pandas as pd
from sklearn.metrics import precision_recall_curve

from src.shared.figures import export, style
from src.shared.inputs import root


def main():
    style()
    d = root / "results/main_summary"
    x = pd.read_table(d / "filter_benchmark.tsv").groupby("signal").sum()
    f, axes = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    a, b = axes
    (100 * x[["old_any_candidate", "retained"]].div(x.trials, axis=0)).rename(
        columns={
            "old_any_candidate": "Previous candidates",
            "retained": "Primary + review",
        },
        index=lambda i: f"{i:.0%}",
    ).plot.bar(ax=a, rot=0, color=["#67829d", "#007e77"])
    a.set(
        title="Simulated signals retained",
        xlabel="Added signal",
        ylabel="Retained (%)",
        ylim=(0, 115),
    )
    r = (
        pd.read_table(d / "regions.tsv")
        .dropna(subset=["rank_lo"])
        .nlargest(12, "median_nonref")
        .iloc[::-1]
    )
    y = range(len(r))
    b.hlines(y, r.rank_lo, r.rank_hi, color="#007e77", lw=3)
    b.scatter(r["rank"], y, color="#193555", zorder=3)
    b.set_yticks(
        list(y), r.gene.fillna("–") + " · " + r.chrom + ":" + r.start.astype(str)
    )
    b.set(
        title="Cohort rank stability", xlabel="Observed rank and 95% bootstrap interval"
    )
    export(f, "main", "11_validation")
    d = root / "results/ml"
    x = pd.read_table(d / "nested_predictions.tsv").query("length <= 5")
    c = pd.read_table(d / "calibration.tsv").query("n >= 10")
    f, (a, b) = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
    y = x.noise_tumor >= 0.05
    for m in ["compact", "tuned", "ensemble"]:
        p, r, _ = precision_recall_curve(y, x[m])
        a.plot(r, p, label=m)
        z = c[c.model == m]
        b.plot(z.predicted, z.observed, "o-", label=m)
    a.axhline(y.mean(), ls=":", color="gray")
    a.set(
        title="Short runs · held-out predictions", xlabel="Recall", ylabel="Precision"
    )
    a.legend()
    b.axline((0, 0), slope=1, ls=":", color="gray")
    b.set(
        title="Calibration · bins with ≥10 runs",
        xlabel="Predicted noise",
        ylabel="Observed noise",
    )
    b.legend()
    export(f, "validation", "ml")


if __name__ == "__main__":
    main()
