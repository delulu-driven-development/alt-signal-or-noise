"""Reproduce aggregate Q20 ranking and a one-allele null stress test."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import betabinom, false_discovery_control

from src.figures import orange, style, teal
from src.inputs import out, root
from src.screening import background

style()
figures = root / "results/figures/main"
summary = root / "results/main_summary"


def ranking():
    regions = pd.read_table(out / "regions.tsv")
    regions["q_rank"] = regions.q20_median.rank(ascending=False, method="min")
    top = regions.nsmallest(20, "rank")
    fig, ax = plt.subplots(figsize=(11, 7), layout="constrained")
    for y, r in enumerate(top.itertuples()):
        ax.plot([r.rank, r.q_rank], [y, y], color="#b4c4ce")
        ax.scatter(r.rank, y, color=teal)
        if pd.isna(r.q_rank):
            ax.text(
                30, y, f"Insufficient depth (n={r.q20_n})", va="center", color="#666666"
            )
        else:
            ax.scatter(r.q_rank, y, color=orange, marker="D")
    ax.axvline(20, ls=":", color="grey")
    ax.set_yticks(
        range(len(top)), [f"{r.gene}  {r.chrom}:{r.start}" for r in top.itertuples()]
    )
    ax.invert_yaxis()
    ax.set_xlabel(
        "Rank by median nonreference fraction    •    teal circles = original, orange diamonds = Q20"
    )
    ax.set_title(
        f"{(top.q_rank <= 20).sum()} of 20 remain in the top 20 after Q20 filtering",
        loc="left",
    )
    fig.savefig(figures / "09_q20.png", dpi=160)
    plt.close(fig)


def simulate(depth, rng):
    counts = rng.binomial(depth, rng.beta(0.04 * 499, 0.96 * 499, size=depth.shape))
    rates = counts / np.maximum(depth, 1)
    i, j = np.where(depth >= 100)
    params = []
    for locus, sample in zip(i, j):
        mask = depth[locus] >= 30
        mask[sample] = False
        params.append(background(rates[locus], depth[locus], mask))
    n, mu, rho = np.array(params).T
    for label, mean, dispersion in [
        ("Fitted", mu, rho),
        ("Known", np.full(len(i), 0.04), np.full(len(i), 0.002)),
    ]:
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


def calibration():
    rng = np.random.default_rng(584)
    samples = pd.read_table(out / "samples.tsv")
    grid = np.geomspace(1e-6, 0.05, 40)
    curves = {"Known": [], "Fitted": []}
    records = []
    for tissue, group in samples.groupby("tissue"):
        depth = group.pivot(
            index=["chrom", "start"], columns="sample", values="depth"
        ).to_numpy()
        for repeat in range(5):
            for method, block, p in simulate(depth, rng):
                curves[method].append(np.searchsorted(np.sort(p), grid) / len(p))
                records.append(
                    (
                        method,
                        tissue,
                        repeat,
                        block,
                        len(p),
                        int((false_discovery_control(p) < 0.01).sum()),
                    )
                )
    results = pd.DataFrame(
        records, columns=["method", "tissue", "repeat", "block", "tests", "rejections"]
    )
    results.to_csv(summary / "null_blocks.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    ax.plot(grid, grid, "--", color="gray", label="Uniform reference")
    for method, color in zip(curves, [teal, orange]):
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
        title="Simulated null · block means and 5th–95th percentiles",
    )
    ax.legend()
    fig.savefig(figures / "10_null.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    ranking()
    calibration()
