"""Reproduce aggregate Q20 ranking and null calibration of the background model.

Writes results/main_summary/null_blocks.tsv and null_calibration.tsv.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import betabinom, false_discovery_control

from src.main.screening import background, predictive_rho
from src.shared.figures import orange, style, teal
from src.shared.inputs import out, root

style()
figures = root / "results/figures/main"
summary = root / "results/main_summary"


def ranking():
    regions = pd.read_table(out / "regions.tsv")
    regions["q_rank"] = regions.q20_median.where(regions.q20_n >= 10).rank(ascending=False, method="min")
    top = regions.nsmallest(20, "rank")
    retained = top.q_rank.le(20).sum()
    measurable = top.q_rank.count()
    fig, ax = plt.subplots(figsize=(11, 7), layout="constrained")
    ax.axvspan(0, 20.5, color="#e5eff1")
    for y, r in enumerate(top.itertuples()):
        ax.scatter(r.rank, y, color="#18344a", s=20, zorder=3)
        if pd.isna(r.q_rank):
            ax.text(26, y, f"Insufficient coverage   ·   {int(r.q20_n)} eligible", va="center", color="#657483")
        else:
            color = teal if r.q_rank <= 20 else orange
            ax.plot([r.rank,r.q_rank], [y,y], color=color, lw=1.5)
            ax.scatter(r.q_rank,y,color=color,marker="D",s=38,zorder=4)
            ax.text(max(23,r.q_rank+3), y, f"#{int(r.q_rank)}", va="center", color=color)
    ax.set_yticks(range(len(top)), [f"{r.gene} {r.base}{r.length}  ·  {r.chrom}:{r.start+1}" for r in top.itertuples()])
    ax.invert_yaxis()
    ax.set_xlim(0,max(110,top.q_rank.max()+16))
    ax.set_xlabel("Rank   ·   circle = original   /   diamond = Q20   /   shaded = top 20")
    ax.set_title(f"Q20   /   {retained} retained   ·   {measurable-retained} moved lower   ·   {len(top)-measurable} lack coverage",loc="left")
    fig.savefig(figures / "09_q20.png", dpi=160)
    plt.close(fig)


def simulate(depth, rng, mu0=0.04, rho0=0.002):
    """One null alternate length per locus; p-values for three background estimates.

    Known      — true mean and dispersion (the ideal reference).
    Fitted     — leave-one-out plug-in moments (the original screen).
    Calibrated — the same moments with the predictive dispersion used by the screen now
                 (empirical-Bayes shrinkage + uncertainty of the estimated mean).
    """
    a = mu0 * (1 / rho0 - 1)
    counts = rng.binomial(depth, rng.beta(a, (1 - mu0) / mu0 * a, size=depth.shape))
    rates = counts / np.maximum(depth, 1)
    i, j = np.where(depth >= 100)
    params = []
    for locus, sample in zip(i, j):
        mask = depth[locus] >= 30
        mask[sample] = False
        params.append(background(rates[locus], depth[locus], mask, with_depth=True))
    n, mu, rho, inv = np.array(params).T
    prior = np.nanmedian(rho)
    methods = [
        ("Fitted", mu, rho),
        ("Calibrated", mu, predictive_rho(n, rho, inv, prior)),
        ("Known", np.full(len(i), mu0), np.full(len(i), rho0)),
    ]
    for label, mean, dispersion in methods:
        p = np.ones(len(i))
        use = (n >= 10) & (counts[i, j] >= 5) & (rates[i, j] > mean)
        scale = 1 / dispersion[use] - 1
        p[use] = betabinom.cdf(
            depth[i, j][use] - counts[i, j][use],
            depth[i, j][use],
            (1 - mean[use]) * scale,
            mean[use] * scale,
        )
        for block in range(len(depth) // 32):
            yield label, block, p[i // 32 == block]


# Null scenarios: the original one plus lower-noise and higher-dispersion settings.
SCENARIOS = [(0.04, 0.002), (0.01, 0.002), (0.04, 0.01)]


def calibration():
    rng = np.random.default_rng(584)
    samples = pd.read_table(out / "samples.tsv")
    grid = np.geomspace(1e-6, 0.05, 40)
    curves = {"Known": [], "Fitted": [], "Calibrated": []}
    records = []
    for mu0, rho0 in SCENARIOS:
        for tissue, group in samples.groupby("tissue"):
            depth = group.pivot(
                index=["chrom", "start"], columns="sample", values="depth"
            ).to_numpy()
            for repeat in range(5):
                for method, block, p in simulate(depth, rng, mu0, rho0):
                    if (mu0, rho0) == SCENARIOS[0]:
                        curves[method].append(np.searchsorted(np.sort(p), grid) / len(p))
                    records.append(
                        (
                            method,
                            mu0,
                            rho0,
                            tissue,
                            repeat,
                            block,
                            len(p),
                            int((false_discovery_control(p) < 0.01).sum()),
                            float((p < 1e-3).mean()),
                            float((p < 1e-4).mean()),
                        )
                    )
    results = pd.DataFrame(
        records,
        columns=["method", "mean", "rho", "tissue", "repeat", "block", "tests", "rejections",
                 "type1_1e3", "type1_1e4"],
    )
    results.to_csv(summary / "null_blocks.tsv", sep="\t", index=False)
    # Expected under the null: P(any BH rejection in a block) <= 0.01; type I error = threshold.
    table = (
        results.assign(hit=results.rejections.gt(0))
        .groupby(["method", "mean", "rho"])
        .agg(blocks=("hit", "size"), blocks_with_hits=("hit", "sum"),
             type1_at_1e3=("type1_1e3", "mean"), type1_at_1e4=("type1_1e4", "mean"))
        .reset_index()
    )
    table.to_csv(summary / "null_calibration.tsv", sep="\t", index=False)
    print(table.to_string(index=False))
    results = results[(results["mean"] == SCENARIOS[0][0]) & (results.rho == SCENARIOS[0][1])]
    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    ax.plot(grid, grid, "--", color="gray", label="Uniform reference")
    for method, color in zip(curves, [orange, teal, "#4a3aa7"]):
        lo, hi = np.quantile(curves[method], [0.05, 0.95], axis=0)
        hits = results.loc[results.method == method, "rejections"].gt(0)
        ax.fill_between(grid, lo, hi, alpha=0.14, color=color)
        ax.plot(
            grid,
            np.mean(curves[method], axis=0),
            color=color,
            label=f"{method} background · {hits.sum()}/{len(hits)} blocks with BH hits",
        )
    ax.set_yscale("symlog", linthresh=1e-5)
    ax.set(
        xscale="log",
        xlabel="Nominal p threshold",
        ylabel="Fraction at or below threshold",
        title="Simulated null (mean 4%, ρ 0.002) · block means and 5th–95th percentiles",
    )
    ax.legend()
    fig.savefig(figures / "10_null.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    ranking()
    calibration()
