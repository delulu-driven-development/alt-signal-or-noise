"""Shared chart styling and exports for the two ALT notebooks."""

import itertools
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.ticker import PercentFormatter

ink, teal, orange, blue = "#18344a", "#00766d", "#ba5020", "#3069ac"
pale = "#e5eff1"
folder = Path(__file__).resolve().parents[2] / "results/figures"


def style():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 16,
            "axes.titlesize": 14,
            "axes.edgecolor": "#cad4dd",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "savefig.dpi": 165,
            "savefig.bbox": "tight",
        }
    )


def export(fig, section, name):
    path = folder / section / (name + ".png")
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    return path


def chart(title, size=(10, 4.6)):
    fig, ax = plt.subplots(figsize=size, layout="constrained")
    ax.set_title(title)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e1e9ef", lw=0.7)
    return fig, ax


def labels(frame):
    return (
        frame.gene
        + " "
        + frame.base
        + frame.length.astype(str)
        + "  ·  "
        + frame.start.astype(str)
    )


def pct():
    return PercentFormatter(1, decimals=0)


def coverage(r):
    fig, ax = chart("Coverage across the 448 panel loci")
    bins = [0, 10, 20, 30, 40, 50, 60, 68]
    for i, (key, label, color) in enumerate(
        [("primary", "Primary", teal), ("boundary", "Boundary", orange)]
    ):
        counts = np.histogram(r.loc[r.panel_set == key, "callable_samples"], bins)[0]
        bars = ax.bar(
            np.arange(7) + 0.36 * (i - 0.5), counts, 0.35, color=color, label=label
        )
        ax.bar_label(bars, labels=[str(c) if c else "" for c in counts], padding=3)
    ax.set_xticks(range(7), [f"{a}–{b - 1}" for a, b in itertools.pairwise(bins)])
    ax.set(xlabel="Samples with at least 30 spanning reads", ylabel="Loci")
    ax.margins(y=0.15)
    ax.legend(frameon=False)
    return export(fig, "main", "01_coverage")


def length(ranked):
    fig, ax = chart("Long runs show more departures from the reference")
    rng = np.random.default_rng(42)
    for i, (length, g) in enumerate(ranked.groupby("length")):
        ax.scatter(
            i + rng.uniform(-0.22, 0.22, len(g)),
            g.median_nonref,
            s=22,
            alpha=0.55,
            color=teal,
        )
        ax.hlines(g.median_nonref.median(), i - 0.27, i + 0.27, color=orange, lw=3)
    ax.set_xticks(
        range(ranked.length.nunique()),
        [f"{k} bp\nn = {len(g)}" for k, g in ranked.groupby("length")],
    )
    ax.set_ylabel("Median nonreference fraction")
    ax.yaxis.set_major_formatter(pct())
    return export(fig, "main", "02_length")


def ranking(top):
    fig, ax = chart("The 12 least stable loci", (10, 5.8))
    ax.grid(False)
    bars = ax.barh(
        labels(top),
        top.median_nonref,
        color=[orange if x else teal for x in top.direction_warning],
    )
    ax.bar_label(
        bars,
        labels=[
            f"{v:.1%}   n={n}" for v, n in zip(top.median_nonref, top.callable_samples)
        ],
        padding=5,
    )
    ax.invert_yaxis()
    ax.set_xlim(0, 1.23)
    ax.set_xticks(np.arange(0, 1.01, 0.2))
    ax.xaxis.set_major_formatter(pct())
    ax.set_xlabel(
        "Median nonreference fraction  ·  Orange marks an orientation warning  ·  n = eligible samples"
    )
    return export(fig, "main", "03_ranking")


def profiles(top, profile):
    p = top.head(5).merge(
        profile, on=["chrom", "start", "gene", "length"], validate="1:1"
    )
    cols = list(map(str, range(-3, 4)))
    assert np.allclose(p[cols].sum(axis=1), 1)
    fig, ax = chart("Read fractions by change in run length (bp)", (10, 4))
    left = np.zeros(len(p))
    for k, c, label in zip(
        cols,
        ["#943D23", "#D06436", "#F4A66C", "#DCE4EA", "#55B8AF", "#087F76", "#134A53"],
        ["≤−3", "−2", "−1", "Reference", "+1", "+2", "≥+3"],
    ):
        ax.barh(labels(p), p[k], left=left, color=c, label=label)
        left += p[k].to_numpy()
    ax.grid(False)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.xaxis.set_major_formatter(pct())
    ax.legend(ncol=7, loc="upper center", bbox_to_anchor=(0.5, -0.1), frameon=False)
    return export(fig, "main", "04_profiles")


def tissues(ranked):
    fig, ax = chart("Median nonreference fractions by tissue")
    both = ranked.dropna(subset=["blood", "tumor"])
    ax.plot([0, 1], [0, 1], ls="--", color="#8A9BAD")
    ax.scatter(both.blood, both.tumor, s=24, color=blue, alpha=0.6)
    for y, row in zip(
        [0.72, 0.62, 0.52],
        both.loc[(both.blood - both.tumor).abs().nlargest(3).index].itertuples(),
    ):
        ax.annotate(
            f"{row.gene} {row.start}",
            (row.blood, row.tumor),
            xytext=(0.055, y),
            ha="left",
            va="center",
            arrowprops={"arrowstyle": "-", "color": "#778d9f", "lw": 0.7, "shrinkA": 5},
            fontsize=9,
        )
    ax.set(xlabel="Blood", ylabel="Tumor", xlim=(-0.02, 1), ylim=(-0.02, 1))
    ax.xaxis.set_major_formatter(pct())
    ax.yaxis.set_major_formatter(pct())
    return export(fig, "main", "05_tissues")


def heatmap(top, heat):
    h = top.merge(heat, on=["chrom", "start"], how="left")
    values = h[["blood50", "tumor50", "blood90", "tumor90"]].to_numpy()
    fig, ax = chart("Median and 90th percentile by tissue", (9, 5.8))
    ax.grid(False)
    ax.imshow(values, cmap="GnBu", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(
        range(4), ["Blood · P50", "Tumor · P50", "Blood · P90", "Tumor · P90"]
    )
    ax.set_yticks(
        range(len(h)),
        labels(h) + "    " + h.blood_n.astype(str) + " / " + h.tumor_n.astype(str),
    )
    ax.set_ylabel("Locus     ·     n blood / tumor")
    for (i, j), v in np.ndenumerate(values):
        ax.text(
            j,
            i,
            f"{v:.1%}" if np.isfinite(v) else "—",
            ha="center",
            va="center",
            color="white" if v > 0.68 else ink,
        )
    return export(fig, "main", "06_heatmap")


def background(d):
    fig, ax = chart("Observed allele fractions and estimated background")
    dots = ax.scatter(
        d.bg_rate, d.vaf, c=d["count"], s=23, cmap="viridis", norm=LogNorm()
    )
    fig.colorbar(dots, ax=ax, label="Observations per 1 percentage point bin")
    ax.plot([0, 100], [0, 100], ls="--", color=orange)
    ax.set(xlabel="Same-tissue background (%)", ylabel="Variant allele fraction (%)")
    return export(fig, "main", "07_background")


def burden(b):
    rng = np.random.default_rng(42)

    fig, ax = chart("Outlier counts across the cohort")
    for i, (key, label, color) in enumerate(
        [("blood", "Blood", teal), ("tumor", "Tumor", blue)]
    ):
        g = b[b.tissue == key]
        points = np.repeat(g.outlier, g["count"])
        ax.scatter(
            points,
            i + rng.uniform(-0.15, 0.15, len(points)),
            alpha=0.6,
            s=55,
            color=color,
        )
        ax.text(33, i, f"n = {len(points)}", va="center")
    ax.set_yticks([0, 1], ["Blood", "Tumor"])
    ax.set(xlim=(-1, 37), ylim=(-0.5, 1.5), xlabel="Outlier alleles per sample")
    return export(fig, "main", "08_quality")


def leaders(main):
    leaders = main.loc[main["rank"] <= 3]
    fig, ax = plt.subplots(figsize=(10, 4.6))
    for y, row in enumerate(leaders.itertuples()):
        ax.text(
            -0.3,
            y,
            f"{row.gene}   {row.chromosome} · {row.start}",
            ha="right",
            va="center",
            size=10,
        )
        for x, base in enumerate(row.sequence):
            inside = row.in_panel_start <= row.start + x < row.in_panel_end
            ax.add_patch(
                FancyBboxPatch(
                    (x, y - 0.35),
                    0.88,
                    0.7,
                    boxstyle="round,pad=0.01,rounding_size=.1",
                    facecolor=teal if inside else orange,
                    linewidth=0,
                )
            )
            ax.text(
                x + 0.44,
                y,
                base,
                color="white",
                ha="center",
                va="center",
                weight="bold",
            )
        ax.text(row.length + 0.12, y, str(row.length), va="center", weight="bold")
    ax.set(xlim=(-6, 15), ylim=(len(leaders) - 0.4, -0.7))
    ax.axis("off")
    ax.set_title("Reference sequence and panel overlap")
    ax.legend(
        handles=[
            Patch(color=teal, label="Inside panel"),
            Patch(color=orange, label="Outside panel"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.52, 0),
        ncol=2,
        frameon=False,
    )
    return export(fig, "warmup", "01_longest")


def distribution(main):
    def bars(ax, counts, title, color):
        positions = range(len(counts))
        ax.barh(positions, [counts.max()] * len(counts), color=pale, height=0.58)
        ax.barh(positions, counts.values, color=color, height=0.58)
        ax.set_yticks(list(positions), counts.index)
        ax.invert_yaxis()
        ax.set_xlim(0, counts.max() * 1.26)
        for i, value in enumerate(counts):
            ax.text(
                counts.max() * 1.19,
                i,
                str(value),
                ha="right",
                va="center",
                weight="bold",
            )
        ax.spines[:].set_visible(False)
        ax.set_xticks([])
        ax.tick_params(length=0, pad=9)
        ax.set_title(title, loc="left", pad=14, fontsize=12)

    lengths = main.full_length.value_counts().sort_index()
    bases = main.nucleotide.value_counts()
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.7), layout="constrained")
    bars(axes[0], lengths, "Run count by length (bp)", teal)
    bars(axes[1], bases, "Run count by base", ink)
    return export(fig, "warmup", "02_distribution")


def edges(runs, main, extra):
    edges = runs.loc[runs.crosses_edge]
    counts = edges.in_panel_length.value_counts().sort_index()
    fig, ax = plt.subplots(figsize=(9, 3.4), layout="constrained")
    ax.axvspan(0.5, 3.5, color="#FFF2E9")
    ax.axvspan(3.5, 5.5, color="#E3F5F2")
    for x, total in counts.items():
        color = orange if x < 4 else teal
        ax.bar(x, total, width=0.47, color=color)
        ax.text(x, total + 0.26, str(total), ha="center", weight="bold")
    ax.text(2, 8.5, f"Supplementary  ·  {len(extra)}", ha="center", weight="bold")
    ax.text(
        4.5, 8.5, f"Primary  ·  {main.crosses_edge.sum()}", ha="center", weight="bold"
    )
    ax.set(
        xlim=(0.5, 5.5),
        ylim=(0, 9.7),
        xticks=range(1, 6),
        yticks=[],
        xlabel="Bases inside the panel",
    )
    ax.set_title("Runs crossing an amplicon edge", loc="left", pad=12)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=7)
    return export(fig, "warmup", "03_edges")
