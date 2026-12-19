"""F11 · Графіки для розминки та main task.

    python src/figures.py            # усі графіки -> results/figures/*.png

Кожна функція повертає matplotlib Figure — нотбуки викликають ті самі функції.
Кольори — валідована палітра (categorical slots, sequential blue, status не використовується).
"""

import json
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
WARMUP = ROOT / "results" / "warmup"
MAIN = ROOT / "results" / "main"
FIGURES = ROOT / "results" / "figures"

# --- палітра -----------------------------------------------------------------
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
NEUTRAL = "#c3c2b7"  # «решта» / шум

BLUE, ORANGE, AQUA, VIOLET, RED = "#2a78d6", "#eb6834", "#1baf7a", "#4a3aa7", "#e34948"
GROUP_COLORS = {"tumor": BLUE, "blood": AQUA}
CLASS_COLORS = {"somatic": ORANGE, "germline_het": VIOLET, "germline_hom": VIOLET, "uncertain": AQUA, "noise": NEUTRAL}
SEQ = LinearSegmentedColormap.from_list(
    "seq_blue", ["#fcfcfb", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
)


def style() -> None:
    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "font.family": "sans-serif",
            "font.sans-serif": ["Inter", "Segoe UI", "Helvetica", "Arial", "DejaVu Sans"],
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK_2,
            "axes.edgecolor": AXIS,
            "axes.titlesize": 12,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 24,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "xtick.labelcolor": INK_2,
            "ytick.labelcolor": INK_2,
            "legend.frameon": False,
            "legend.fontsize": 9,
            "lines.linewidth": 2,
            "figure.dpi": 110,
            "savefig.dpi": 200,
            "savefig.bbox": "tight",
        }
    )


def subtitle(ax, text: str) -> None:
    ax.text(0, 1.01, text, transform=ax.transAxes, fontsize=9, color=INK_2, va="bottom")


def pct_auto(ax, axis="y") -> None:
    """Відсотки з потрібною кількістю знаків на лог-шкалі: 0.01%, 0.1%, 1%, 10%."""
    fmt = matplotlib.ticker.FuncFormatter(lambda v, _: f"{v * 100:.{max(0, -int(np.floor(np.log10(v * 100))))}f}%"
                                          if v > 0 else "0%")
    (ax.yaxis if axis == "y" else ax.xaxis).set_major_formatter(fmt)


def pct(ax, axis="y") -> None:
    fmt = matplotlib.ticker.PercentFormatter(1.0, decimals=0)
    (ax.yaxis if axis == "y" else ax.xaxis).set_major_formatter(fmt)


# --- дані --------------------------------------------------------------------
def load_warmup() -> tuple[pd.DataFrame, pd.DataFrame]:
    hp = pd.read_csv(WARMUP / "homopolymers.tsv", sep="\t")
    extra = pd.read_csv(WARMUP / "homopolymers_additional.tsv", sep="\t")
    return hp, extra


def load_main() -> dict[str, pd.DataFrame]:
    d = {
        "qc": pd.read_csv(MAIN / "sample_qc.tsv", sep="\t"),
        "metrics": pd.read_csv(MAIN / "hp_metrics.tsv", sep="\t"),
        "ranking": pd.read_csv(MAIN / "cohort_ranking.tsv", sep="\t"),
        "variants": pd.read_csv(MAIN / "variants_classified.tsv", sep="\t", low_memory=False),
    }
    m = d["metrics"]
    m["indel_frac"] = 1 - m.n_0 / m.depth.replace(0, np.nan)
    m["length"] = m.hp_id.str.extract(r"(\d+)$")[0].astype(int)
    return d


def hp_label(hp_id: str) -> str:
    """PTEN_chr10_89711833_T8 -> PTEN T8 · chr10:89711834 (1-based)."""
    gene, chrom, start, run = hp_id.split("_")
    return f"{gene} {run} · {chrom}:{int(start) + 1}"


# --- розминка ----------------------------------------------------------------
def fig_warmup_lengths(hp: pd.DataFrame) -> plt.Figure:
    counts = hp.length.value_counts().sort_index()
    fig, ax = plt.subplots(figsize=(7, 3.6))
    x = np.arange(len(counts))
    ax.bar(x, counts.values, width=0.6, color=BLUE, edgecolor=SURFACE, linewidth=2)
    for xi, v in zip(x, counts.values):
        ax.text(xi, v + 4, str(v), ha="center", va="bottom", fontsize=9, color=INK)
    ax.set_xticks(x, [str(i) for i in counts.index])
    ax.set_xlabel("Homopolymer length, bp")
    ax.set_ylabel("Homopolymers")
    ax.grid(axis="x", visible=False)
    ax.set_title(f"{len(hp)} homopolymers ≥ 4 bp in the 210-amplicon panel")
    subtitle(ax, "Two thirds are 4-mers; only two runs exceed 8 bp (ERBB4 A14, NPM1 T13)")
    return fig


def fig_warmup_base_by_length(hp: pd.DataFrame) -> plt.Figure:
    tab = pd.crosstab(hp.nucleotide, hp.length).reindex(["A", "C", "G", "T"])
    fig, ax = plt.subplots(figsize=(7, 2.9))
    ax.imshow(np.log1p(tab.values), cmap=SEQ, aspect="auto", vmin=0)
    for i in range(tab.shape[0]):
        for j in range(tab.shape[1]):
            v = tab.values[i, j]
            ax.text(j, i, str(v) if v else "·", ha="center", va="center", fontsize=9,
                    color="white" if np.log1p(v) > 0.6 * np.log1p(tab.values.max()) else INK)
    ax.set_xticks(range(tab.shape[1]), [str(c) for c in tab.columns])
    ax.set_yticks(range(tab.shape[0]), tab.index)
    ax.set_xlabel("Homopolymer length, bp")
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    long_ = hp[hp.length >= 7]
    at = int(long_.nucleotide.isin(["A", "T"]).sum())
    ax.set_title("Nucleotide × length")
    subtitle(ax, f"A/T runs dominate the long tail (≥ 7 bp): {at} of {len(long_)}")
    return fig


def fig_warmup_genes(hp: pd.DataFrame, top: int = 20) -> plt.Figure:
    g = hp.groupby("gene").agg(n=("length", "size"), long=("length", lambda s: (s >= 6).sum()))
    g = g.sort_values("n", ascending=True).tail(top)
    fig, ax = plt.subplots(figsize=(7, 5.6))
    y = np.arange(len(g))
    ax.barh(y, g.n, height=0.62, color=BLUE, edgecolor=SURFACE, linewidth=2, label="4–5 bp")
    ax.barh(y, g.long, height=0.62, color="#184f95", edgecolor=SURFACE, linewidth=2, label="≥ 6 bp")
    for yi, (n, lg) in enumerate(zip(g.n, g.long)):
        ax.text(n + 0.4, yi, f"{n}" + (f"  ({lg} ≥ 6 bp)" if lg else ""), va="center", fontsize=8.5, color=INK_2)
    ax.set_yticks(y, g.index)
    ax.set_xlabel("Homopolymers")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower right")
    ax.set_title(f"Top {top} genes by number of homopolymers")
    subtitle(ax, "Dark segment: runs of 6 bp or longer")
    return fig


def fig_warmup_edges(hp: pd.DataFrame, extra: pd.DataFrame, zone: int = 5) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(7, 3.6))
    bins = np.arange(-6, 61, 2)
    ax.axvspan(-6, zone, color=GRID, alpha=0.7, lw=0)
    ax.text(-0.5, 0.95, f"edge zone\n(< {zone} bp)", transform=ax.get_xaxis_transform(), fontsize=8.5,
            color=INK_2, va="top", ha="center")
    ax.hist([hp.dist_to_edge.clip(upper=59.9), extra.dist_to_edge], bins=bins, stacked=True, color=[BLUE, ORANGE],
            edgecolor=SURFACE, linewidth=1.5,
            label=[f"≥ 4 bp inside panel ({len(hp)})", f"1–3 bp inside panel ({len(extra)})"])
    ax.set_ylim(0, ax.get_ylim()[1] * 1.25)
    ax.set_xlabel("Distance to the nearest amplicon edge, bp (negative = crosses the edge; last bin = 60+)")
    ax.set_ylabel("Homopolymers")
    ax.legend(loc="upper right", ncol=2)
    ax.set_title("Where homopolymers sit inside amplicons")
    n_zone = int((hp.dist_to_edge < zone).sum())
    subtitle(ax, f"{n_zone} panel homopolymers lie in the edge zone, where reads rarely carry both anchors")
    return fig


# --- main task ---------------------------------------------------------------
def fig_qc_depth(qc: pd.DataFrame) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(7, 3.6))
    rng = np.random.default_rng(0)
    for i, grp in enumerate(["tumor", "blood"]):
        d = qc[qc.group == grp].median_amplicon_depth
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(d)), d, s=36, color=GROUP_COLORS[grp],
                   edgecolor=SURFACE, linewidth=1.2, zorder=3)
        ax.hlines(d.median(), i - 0.28, i + 0.28, color=INK, lw=1.5, zorder=4)
        ax.text(i + 0.32, d.median(), f"median {d.median():,.0f}×", va="center", fontsize=9, color=INK_2)
    ax.set_yscale("log")
    ax.set_xticks([0, 1], [f"Tumor (n={int((qc.group == 'tumor').sum())})", f"Blood (n={int((qc.group == 'blood').sum())})"])
    ax.set_xlim(-0.6, 1.9)
    ax.set_ylabel("Median amplicon depth (log)")
    ax.grid(axis="x", visible=False)
    ax.set_title("Sequencing depth per sample")
    subtitle(ax, "Mapped ≥ 96% and on-target ≥ 93% in both groups; tumors are ~3× deeper")
    return fig


def fig_noise_by_length(rank: pd.DataFrame) -> plt.Figure:
    lengths = sorted(rank.length.unique())
    fig, ax = plt.subplots(figsize=(7.5, 4))
    rng = np.random.default_rng(1)
    for k, grp in enumerate(["tumor", "blood"]):
        col = f"median_indel_frac_{grp}"
        off = -0.17 if grp == "tumor" else 0.17
        med = []
        for i, L in enumerate(lengths):
            v = rank.loc[rank.length == L, col].dropna().clip(lower=1e-3)
            ax.scatter(i + off + rng.uniform(-0.09, 0.09, len(v)), v, s=12, color=GROUP_COLORS[grp], alpha=0.55,
                       edgecolor="none", zorder=3)
            med.append(v.median() if len(v) else np.nan)
        ax.plot(np.arange(len(lengths)) + off, med, color=GROUP_COLORS[grp], lw=2, zorder=4,
                marker="o", ms=6, mec=SURFACE, mew=1.5, label=grp.capitalize())
    ax.set_yscale("log")
    ax.set_xticks(range(len(lengths)), [str(L) for L in lengths])
    ax.set_xlabel("Homopolymer length, bp")
    ax.set_ylabel("Share of reads with wrong length\n(per homopolymer, cohort median)")
    pct_auto(ax)
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper left")
    all_med = rank.groupby("length").median_indel_frac.median()
    ax.set_title("Noise grows with homopolymer length")
    subtitle(ax, f"Median {all_med.get(4, np.nan):.1%} at 4 bp → {all_med.get(6, np.nan):.0%} at 6 bp → "
                 f"{all_med.get(8, np.nan):.0%} at 8 bp; blood (a different run) is noisier at short runs")
    return fig


def fig_indel_spectrum(metrics: pd.DataFrame) -> plt.Figure:
    m = metrics[metrics.depth >= 30]
    agg = m.groupby("length")[["n_m2", "n_m1", "n_p1", "n_p2", "depth"]].sum()
    lengths = [L for L in agg.index if L <= 8]
    agg = agg.loc[lengths]
    series = [("n_m1", "deletion 1 bp", RED, "-"), ("n_m2", "deletion ≥ 2 bp", RED, "--"),
              ("n_p1", "insertion 1 bp", BLUE, "-"), ("n_p2", "insertion ≥ 2 bp", BLUE, "--")]
    fig, ax = plt.subplots(figsize=(7.5, 4))
    for col, name, color, ls in series:
        y = agg[col] / agg.depth
        ax.plot(lengths, y, color=color, ls=ls, marker="o", ms=6, mec=SURFACE, mew=1.5)
        ax.text(lengths[-1] + 0.12, y.iloc[-1], name, va="center", fontsize=9, color=INK_2)
    ax.set_yscale("log")
    pct_auto(ax)
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xticks(lengths)
    ax.set_xlim(lengths[0] - 0.3, lengths[-1] + 1.6)
    ax.set_xlabel("Homopolymer length, bp")
    ax.set_ylabel("Share of reads (pooled over cohort)")
    ax.set_title("Which length errors occur")
    subtitle(ax, "Deletions outnumber insertions at every length; ≥ 2-bp errors are 10–100× rarer than 1-bp")
    return fig


def fig_top_unstable(rank: pd.DataFrame, metrics: pd.DataFrame, top: int = 20) -> plt.Figure:
    r = rank.dropna(subset=["median_indel_frac"]).head(top).iloc[::-1]
    m = metrics[metrics.depth >= 30]
    q = m.groupby("hp_id").indel_frac.quantile([0.25, 0.75]).unstack()
    fig, ax = plt.subplots(figsize=(7.5, 6.2))
    y = np.arange(len(r))
    ax.barh(y, r.median_indel_frac, height=0.6, color=BLUE, edgecolor=SURFACE, linewidth=2)
    lo = q.reindex(r.hp_id)[0.25].to_numpy()
    hi = q.reindex(r.hp_id)[0.75].to_numpy()
    ax.hlines(y, lo, hi, color=INK, lw=1.2, zorder=3)
    for yi, (v, sd) in enumerate(zip(r.median_indel_frac, r.strand_diff)):
        tag = "  strand-specific" if sd > 0.2 else ""
        ax.text(max(v, hi[yi]) + 0.012, yi, f"{v:.0%}{tag}", va="center", fontsize=8.5, color=INK_2)
    ax.set_yticks(y, [hp_label(h) + (" (edge)" if e else "") for h, e in zip(r.hp_id, r.crosses_edge)], fontsize=8.5)
    pct(ax, "x")
    ax.set_xlim(0, 1.18)
    ax.set_xlabel("Share of reads with wrong length (median over samples; line = IQR)")
    ax.grid(axis="y", visible=False)
    ax.set_title(f"Top {top} least stable homopolymers")
    subtitle(ax, "(edge) = crosses the amplicon edge · 'strand-specific': forward and reverse medians differ by > 20 pp")
    return fig


def fig_strand_bias(rank: pd.DataFrame, n_label: int = 7) -> plt.Figure:
    r = rank.dropna(subset=["median_indel_frac_fwd", "median_indel_frac_rev"])
    fig, ax = plt.subplots(figsize=(6.2, 6))
    big = r.strand_diff > 0.2
    ax.plot([0, 1], [0, 1], color=AXIS, lw=1, ls="--", zorder=1)
    ax.scatter(r.loc[~big, "median_indel_frac_fwd"], r.loc[~big, "median_indel_frac_rev"], s=18, color=NEUTRAL,
               edgecolor="none", zorder=2, label="strand-consistent")
    ax.scatter(r.loc[big, "median_indel_frac_fwd"], r.loc[big, "median_indel_frac_rev"], s=34, color=ORANGE,
               edgecolor=SURFACE, linewidth=1.2, zorder=3, label=f"differs by > 20 pp ({int(big.sum())})")
    placed: list[tuple[float, float]] = []
    for row in r[big].sort_values("strand_diff", ascending=False).head(n_label).itertuples():
        gene, _, _, run = row.hp_id.split("_")
        x, y = row.median_indel_frac_fwd, row.median_indel_frac_rev
        # підпис ліворуч, якщо праворуч уже є близький підпис
        if any(abs(x - px) < 0.12 and abs(y - py) < 0.05 for px, py in placed):
            continue  # не накладаємо підписи на сусідні точки
        ax.annotate(f"{gene} {run}", (x, y), xytext=(6, 4), textcoords="offset points", fontsize=8.5, color=INK_2)
        placed.append((x, y))
    pct(ax, "x")
    pct(ax, "y")
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.02)
    ax.set_aspect("equal")
    ax.set_xlabel("Wrong-length reads, forward strand")
    ax.set_ylabel("Wrong-length reads, reverse strand")
    ax.legend(loc="lower right")
    ax.set_title("Many artifacts live on one strand only")
    subtitle(ax, "Each dot = one homopolymer (cohort median). A real variant sits on the diagonal")
    return fig


def fig_heatmap(metrics: pd.DataFrame, rank: pd.DataFrame, top: int = 40) -> plt.Figure:
    hps = rank.dropna(subset=["median_indel_frac"]).head(top).hp_id.tolist()
    m = metrics[metrics.hp_id.isin(hps)].copy()
    m.loc[m.depth < 30, "indel_frac"] = np.nan
    order = (m[["sample", "group"]].drop_duplicates()
             .assign(g=lambda x: x.group.map({"tumor": 0, "blood": 1})).sort_values(["g", "sample"]))
    mat = m.pivot(index="hp_id", columns="sample", values="indel_frac").reindex(index=hps, columns=order["sample"])
    fig, ax = plt.subplots(figsize=(12, 8.2))
    cmap = SEQ.copy()
    cmap.set_bad(GRID)
    im = ax.imshow(mat.values, aspect="auto", cmap=cmap, vmin=0, vmax=1, interpolation="nearest")
    n_t = int((order.group == "tumor").sum())
    ax.axvline(n_t - 0.5, color=INK, lw=1.2)
    ax.text((n_t - 1) / 2, -0.9, "Tumor", ha="center", va="bottom", fontsize=10, color=INK)
    ax.text(n_t + (len(order) - n_t - 1) / 2, -0.9, "Blood", ha="center", va="bottom", fontsize=10, color=INK)
    ax.set_yticks(range(len(hps)), [hp_label(h) for h in hps], fontsize=7.5)
    ax.set_xticks(range(len(order)), order["sample"], rotation=90, fontsize=6.5)
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cb.outline.set_visible(False)
    cb.ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    cb.set_label("Share of reads with wrong length", color=INK_2)
    ax.set_title(f"Homopolymer × sample: top {top} least stable regions", pad=40)
    ax.text(0, 1.045, "Horizontal stripes = position-specific noise present in every sample; grey = depth < 30",
            transform=ax.transAxes, fontsize=9, color=INK_2, va="bottom")
    return fig


def fig_vaf_distribution(variants: pd.DataFrame) -> plt.Figure:
    v = variants[variants["class"] != "low_depth"]
    bins = np.linspace(0, 1, 51)
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.5, 5.4), sharex=True, gridspec_kw={"height_ratios": [3, 1.3]})
    noise = v[v["class"] == "noise"]
    ax.hist(noise.vaf, bins=bins, color=NEUTRAL, edgecolor=SURFACE, linewidth=0.8, label=f"noise ({len(noise):,})")
    ax.set_yscale("log")
    for a in (ax, ax2):
        for x in (0.5, 1.0):
            a.axvline(x, color=AXIS, lw=1, ls="--", zorder=0)
    for x, t in ((0.5, "het ≈ 50%"), (1.0, "hom ≈ 100%")):
        ax.text(x - 0.01, 0.98, t, transform=ax.get_xaxis_transform(), ha="right", va="top", fontsize=8.5, color=INK_2)
    ax.set_ylabel("Observations (log)")
    ax.legend(loc="upper right", bbox_to_anchor=(1, 0.88))
    ax.set_title("VAF of every observed length change")
    subtitle(ax, "Noise forms a continuum up to ~50% at long runs; real calls need background + both strands")

    rows = [("germline", "germline"), ("somatic", "somatic"), ("uncertain", "uncertain")]
    for k, (key, name) in enumerate(rows):
        sel = v[v["class"].str.startswith(key)]
        color = CLASS_COLORS["germline_het" if key == "germline" else key]
        ax2.scatter(sel.vaf, np.full(len(sel), k), s=46, color=color, edgecolor=SURFACE, linewidth=1.2, zorder=3)
        ax2.text(1.03, k, f"{name} ({len(sel)})", va="center", fontsize=9, color=INK_2,
                 transform=ax2.get_yaxis_transform())
    ax2.set_yticks([])
    ax2.set_ylim(-0.7, len(rows) - 0.3)
    ax2.grid(axis="y", visible=False)
    ax2.spines["left"].set_visible(False)
    pct(ax2, "x")
    ax2.set_xlabel("VAF (share of reads with the length change)")
    ax2.text(0, 1.04, "Called variants", transform=ax2.transAxes, fontsize=9, color=INK_2)
    fig.tight_layout()
    return fig


def fig_case_studies(metrics: pd.DataFrame) -> plt.Figure:
    cases = [
        ("B301", "KRAS_chr12_25398234_A4", "Clean 4-mer → reference length"),
        ("B301", "PDGFRA_chr4_55144123_G4", "Strand artifact → noise"),
        ("VP_4251", "PTEN_chr10_89720811_A6", "Both strands at ~50% → germline het"),
    ]
    bins = ["m2", "m1", "0", "p1", "p2"]
    names = ["≤−2", "−1", "0", "+1", "≥+2"]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True)
    x = np.arange(len(bins))
    for ax, (sample, hp, title) in zip(axes, cases):
        row = metrics[(metrics["sample"] == sample) & (metrics.hp_id == hp)].iloc[0]
        for k, (strand, color) in enumerate((("fwd", BLUE), ("rev", ORANGE))):
            tot = row[f"depth_{strand}"]
            vals = [row[f"n_{b}_{strand}"] / tot if tot else 0 for b in bins]
            ax.bar(x + (k - 0.5) * 0.36, vals, width=0.34, color=color, edgecolor=SURFACE, linewidth=1.5,
                   label=f"{'forward' if strand == 'fwd' else 'reverse'} (n={tot})")
        ax.set_xticks(x, names)
        ax.set_xlabel("Length change in read, bp")
        ax.grid(axis="x", visible=False)
        ax.set_title(title, fontsize=10.5)
        subtitle(ax, f"{hp_label(hp)} · {sample}")
        ax.legend(loc="upper right", fontsize=8)
    pct(axes[0], "y")
    axes[0].set_ylabel("Share of reads")
    fig.suptitle("Three homopolymers, three verdicts", x=0.01, ha="left", fontsize=13, fontweight="bold", y=1.04)
    fig.tight_layout()
    return fig


def fig_batch(rank: pd.DataFrame, n_label: int = 5) -> plt.Figure:
    r = rank.dropna(subset=["median_indel_frac_tumor", "median_indel_frac_blood"]).copy()
    lo = 2e-3
    t, b = r.median_indel_frac_tumor.clip(lower=lo), r.median_indel_frac_blood.clip(lower=lo)
    fig, ax = plt.subplots(figsize=(6.2, 6))
    ax.plot([lo, 1], [lo, 1], color=AXIS, lw=1, ls="--")
    ax.scatter(t, b, s=16, color=BLUE, alpha=0.7, edgecolor="none", clip_on=False)
    r["lr"] = np.log2(b / t)
    placed: list[tuple[float, float]] = []
    shown = r[(r.median_indel_frac_tumor > lo) & (r.median_indel_frac_blood > lo)]
    for row in shown.reindex(shown.lr.abs().sort_values(ascending=False).index).head(n_label).itertuples():
        gene, _, _, run = row.hp_id.split("_")
        x, y = np.log10(row.median_indel_frac_tumor), np.log10(row.median_indel_frac_blood)
        if any(abs(x - px) < 0.35 and abs(y - py) < 0.12 for px, py in placed):
            continue  # не накладаємо підписи
        ax.annotate(f"{gene} {run}", (row.median_indel_frac_tumor, row.median_indel_frac_blood), xytext=(5, 3),
                    textcoords="offset points", fontsize=8.5, color=INK_2)
        placed.append((x, y))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, 1)
    ax.set_ylim(lo, 1)
    ax.set_aspect("equal")
    pct_auto(ax, "x")
    pct_auto(ax, "y")
    ax.set_xlabel("Tumor cohort, median wrong-length share")
    ax.set_ylabel("Blood cohort, median wrong-length share")
    ratio = (r.median_indel_frac_blood.median() / r.median_indel_frac_tumor.median())
    ax.set_title("Tumor and blood were sequenced in different runs")
    subtitle(ax, f"Blood is {ratio:.1f}× noisier at the median and differs per position → separate backgrounds")
    return fig


def fig_sample_calls(variants: pd.DataFrame, metrics: pd.DataFrame, sample: str = "B340") -> plt.Figure:
    calls = variants[(variants["sample"] == sample) & variants["class"].isin(["somatic", "uncertain"])]
    calls = calls.sort_values(["class", "vaf"], ascending=[True, False])
    bin_of = {"del1": "m1", "del≥2": "m2", "ins1": "p1", "ins≥2": "p2"}
    fig, ax = plt.subplots(figsize=(8, 4.2))
    rng = np.random.default_rng(2)
    for i, (_, c) in enumerate(calls.iterrows()):
        b = bin_of[c["change"]]
        cohort = metrics[(metrics.hp_id == c.hp_id) & (metrics.group == "tumor") & (metrics.depth >= 100)
                         & (metrics["sample"] != sample)]
        vaf = cohort[f"n_{b}"] / cohort.depth
        ax.scatter(i + rng.uniform(-0.15, 0.15, len(vaf)), vaf, s=14, color=NEUTRAL, edgecolor="none", zorder=2)
        ax.scatter(i, c.vaf, s=70, color=CLASS_COLORS[c["class"]], edgecolor=SURFACE, linewidth=1.5, zorder=3)
    ax.set_xticks(range(len(calls)), [f"{c.gene} {c.hp_id.split('_')[-1]}\n{c.change}" for c in calls.itertuples()],
                  fontsize=8.5)
    pct(ax, "y")
    ax.set_ylabel("VAF")
    ax.grid(axis="x", visible=False)
    handles = [plt.Line2D([], [], marker="o", ls="", color=NEUTRAL, label="other tumors"),
               plt.Line2D([], [], marker="o", ls="", ms=8, color=CLASS_COLORS["somatic"], label=f"{sample}: somatic"),
               plt.Line2D([], [], marker="o", ls="", ms=8, color=CLASS_COLORS["uncertain"],
                          label=f"{sample}: uncertain (one strand)")]
    ax.legend(handles=handles, loc="upper right")
    ax.set_title(f"{sample}: homopolymer indels far above the cohort")
    subtitle(ax, f"{len(calls)} indels at {calls.vaf.min():.0%}–{calls.vaf.max():.0%} where other tumors stay at "
                 "background — consistent with MSI; needs MSI testing")
    return fig



# --- ML ------------------------------------------------------------------------
ML = ROOT / "results" / "ml"
MODEL_NAMES = {
    "hp_level": "v1: homopolymer level, symmetric context",
    "strand_bases": "Per strand, read-direction bases",
    "+position": "  + position in read",
    "+flows": "  + simulated Ion flows",
    "+short_runs": "  + 2–3 bp runs in training",
    "binomial": "  per-observation binomial loss",
    "binomial+blood": "  + blood cohort",
}
FEATURE_NAMES = {
    "base": "run base (read direction)", "length": "run length", "is_gc": "run is G/C",
    "up_hp_dist": "distance to previous run ≥ 3", "up_hp_len": "length of previous run",
    "dn_hp_dist": "distance to next run ≥ 3", "dn_hp_len": "length of next run",
    "gc_10": "GC ±10 bp", "gc_25": "GC ±25 bp", "amp_gc": "amplicon GC", "amp_len": "amplicon length",
    "up_run2": "2 equal bases before", "dn_run2": "2 equal bases after",
    "pos_in_read": "distance from read start", "dist_to_read_end": "distance to read end",
    "flow_index": "flow number", "flow_gap_before": "empty flows before", "flow_gap_after": "empty flows after",
    **{f"up{i}": f"base {i} before run" for i in range(1, 6)}, **{f"dn{i}": f"base {i} after run" for i in range(1, 6)},
}
CATEGORICAL_FEATURES = {"base", *(f"up{i}" for i in range(1, 6)), *(f"dn{i}" for i in range(1, 6))}


def load_ml() -> dict[str, pd.DataFrame]:
    return {
        "metrics": pd.read_csv(ML / "cv_metrics.tsv", sep="\t"),
        "cv": pd.read_csv(ML / "cv_predictions.tsv", sep="\t"),
        "importance": pd.read_csv(ML / "feature_importance.tsv", sep="\t"),
        "shap": pd.read_csv(ML / "shap_values.tsv", sep="\t"),
        "features": pd.read_csv(ML / "strand_features.tsv", sep="\t"),
        "meta": json.loads((ML / "model_meta.json").read_text()),
    }


def fig_ml_models(met: pd.DataFrame, final: str) -> plt.Figure:
    panels = [("spearman_strand_4mer", "Per-strand noise,\nwithin 4-mers (ρ)"),
              ("spearman_4mer", "Homopolymer noise,\nwithin 4-mers (ρ)"),
              ("auroc_unstable_4_5", "AUROC: noise ≥ 5%\namong 4–5-mers"),
              ("spearman_blood", "Rank correlation with\nblood run (transfer)")]
    met = met.set_index("model").loc[[m for m in MODEL_NAMES if m in set(met.model)]]
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.9), sharey=True)
    y = np.arange(len(met))[::-1]
    for ax, (col, title) in zip(axes, panels):
        colors = [BLUE if m == final else NEUTRAL for m in met.index]
        ax.barh(y, met[col], xerr=met[f"{col}_sd"], height=0.62, color=colors, edgecolor=SURFACE, linewidth=2,
                error_kw={"elinewidth": 1, "ecolor": INK_2, "capsize": 0})
        for yi, v, sd in zip(y, met[col], met[f"{col}_sd"]):
            ax.text(max(v, 0) + sd + 0.02, yi, f"{v:.2f}", va="center", fontsize=8.5, color=INK_2)
        ax.set_title(title, fontsize=10)
        lo = 0.5 if col.startswith("auroc") else 0
        ax.set_xlim(min(lo, met[col].min() - 0.05), 1.0 if lo else max(0.75, met[col].max() + 0.15))
        ax.axvline(lo, color=AXIS, lw=1)
        ax.grid(axis="y", visible=False)
    axes[0].set_yticks(y, [MODEL_NAMES[m] for m in met.index])
    fig.suptitle("Ablation: what improves the noise model", x=0.01, ha="left", fontsize=13, fontweight="bold", y=1.1)
    fig.text(0.01, 1.0, "Same grouped CV by amplicon, 3 repeats (bar = mean, line = SD). Blue = final model. "
             "Read-direction context is the gain; position, flows, short runs and binomial loss are not",
             fontsize=9, color=INK_2)
    fig.tight_layout()
    return fig


def fig_ml_cv_scatter(cv: pd.DataFrame) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(6.2, 6))
    lo = 3e-3
    obs, pred = cv.noise_tumor.clip(lower=lo), cv.pred_final.clip(lower=lo)
    ax.plot([lo, 1], [lo, 1], color=AXIS, lw=1, ls="--")
    ax.scatter(pred, obs, s=18, color=BLUE, alpha=0.7, edgecolor="none", clip_on=False)
    for L in (2.0, 0.5):
        ax.fill_between([lo, 1], [lo / L, 1 / L], [lo * L, 1 * L], color=GRID, alpha=0.35 if L == 2 else 0, lw=0)
    ratio = np.log(obs / pred)
    for r in cv.loc[ratio.sort_values(ascending=False).index[:3]].itertuples():
        ax.annotate(f"{r.gene} {r.hp_id.split('_')[-1]}", (max(r.pred_final, lo), max(r.noise_tumor, lo)),
                    xytext=(6, 0), textcoords="offset points", fontsize=8, color=INK_2, va="top")
    longest = cv[cv.length >= 13]
    if len(longest):
        names = ", ".join(f"{r.gene} {r.hp_id.split('_')[-1]}" for r in longest.itertuples())
        ax.annotate(names, (longest.pred_final.min(), longest.noise_tumor.min()), xytext=(-8, -6),
                    textcoords="offset points", fontsize=8, color=INK_2, ha="right", va="top")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, 1)
    ax.set_ylim(lo, 1)
    ax.set_aspect("equal")
    pct_auto(ax, "x")
    pct_auto(ax, "y")
    ax.set_xlabel("Predicted noise, mean of strands (out-of-fold, never saw this amplicon)")
    ax.set_ylabel("Observed noise, tumor cohort median")
    within2 = np.mean(np.abs(np.log(pred / obs)) <= np.log(2))
    ax.set_title("Predicted vs observed homopolymer noise")
    subtitle(ax, f"Band = within 2× ({within2:.0%} of runs); far above it = single-strand artifacts")
    return fig


def fig_ml_importance(imp: pd.DataFrame, top: int = 12) -> plt.Figure:
    d = imp.head(top).iloc[::-1]
    fig, ax = plt.subplots(figsize=(7, 4.6))
    y = np.arange(len(d))
    ax.barh(y, d.mean_abs_shap, height=0.6, color=BLUE, edgecolor=SURFACE, linewidth=2)
    for yi, v in zip(y, d.mean_abs_shap):
        ax.text(v + 0.003, yi, f"{v:.3f}", va="center", fontsize=8.5, color=INK_2)
    ax.set_yticks(y, [FEATURE_NAMES.get(f, f) for f in d.feature])
    ax.set_xlabel("Mean |SHAP| of the context correction (logit units)")
    ax.grid(axis="y", visible=False)
    ax.set_title("What sequence context adds on top of run length")
    meta = json.loads((ML / "model_meta.json").read_text())
    subtitle(ax, f"Per strand, read direction. Run length enters linearly: +{meta['slope_per_bp']:.2f} logit per base "
                 f"(≈ ×{np.exp(meta['slope_per_bp']):.1f} odds)")
    return fig


def fig_ml_dependence(shp: pd.DataFrame, feats: pd.DataFrame, imp: pd.DataFrame, n: int = 3) -> plt.Figure:
    top = imp.feature.head(n).tolist()
    f = shp[["hp_id", "strand"]].merge(feats, on=["hp_id", "strand"], how="left")
    fig, axes = plt.subplots(1, n, figsize=(4 * n, 3.6), sharey=True)
    rng = np.random.default_rng(3)
    for ax, feat in zip(axes, top):
        x, sv = f[feat].to_numpy(), shp[feat].to_numpy()
        if feat in CATEGORICAL_FEATURES:
            for k, b in enumerate("ACGT"):
                sel = x == k
                ax.scatter(k + rng.uniform(-0.2, 0.2, sel.sum()), sv[sel], s=5, color=BLUE, alpha=0.25,
                           edgecolor="none")
                ax.hlines(np.median(sv[sel]) if sel.any() else 0, k - 0.3, k + 0.3, color=INK, lw=1.5)
            ax.set_xticks(range(4), list("ACGT"))
            ax.set_xlabel("base (read direction)")
        else:
            xs = np.clip(x, None, 40) if feat.endswith("_dist") else x
            ax.scatter(xs, sv, s=5, color=BLUE, alpha=0.25, edgecolor="none")
            ax.set_xlabel("bp (≥ 40 shown at 40)" if feat.endswith("_dist") else
                          "GC fraction" if "gc" in feat else "")
        ax.axhline(0, color=AXIS, lw=1)
        ax.set_title(FEATURE_NAMES.get(feat, feat), fontsize=10)
    axes[0].set_ylabel("SHAP (logit; > 0 = noisier)")
    fig.suptitle("How the top context features shift predicted noise (each dot = homopolymer × strand)", x=0.01,
                 ha="left", fontsize=13, fontweight="bold", y=1.04)
    fig.tight_layout()
    return fig


def fig_ml_strands(cv: pd.DataFrame) -> plt.Figure:
    """Прогноз окремо для ланцюгів: модель бачить, на якому ланцюгу буде артефакт."""
    lo = 3e-3
    fig, axes = plt.subplots(1, 2, figsize=(10, 5), sharex=True, sharey=True)
    for ax, strand, color in ((axes[0], "fwd", BLUE), (axes[1], "rev", ORANGE)):
        p, o = cv[f"pred_{strand}"].clip(lower=lo), cv[f"obs_{strand}"].clip(lower=lo)
        ax.plot([lo, 1], [lo, 1], color=AXIS, lw=1, ls="--")
        ax.scatter(p, o, s=14, color=color, alpha=0.65, edgecolor="none", clip_on=False)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, 1)
        ax.set_ylim(lo, 1)
        ax.set_aspect("equal")
        pct_auto(ax, "x")
        pct_auto(ax, "y")
        ok = cv[f"obs_{strand}"].notna()
        rho = spearmanr(cv.loc[ok, f"pred_{strand}"], cv.loc[ok, f"obs_{strand}"]).statistic
        ax.set_title(f"{'Forward' if strand == 'fwd' else 'Reverse'} strand (ρ = {rho:.2f})", fontsize=10.5)
        ax.set_xlabel("Predicted (out-of-fold)")
    axes[0].set_ylabel("Observed, tumor cohort median")
    fig.suptitle("Per-strand prediction", x=0.01, ha="left", fontsize=13, fontweight="bold", y=1.02)
    fig.tight_layout()
    return fig


def ml_figures() -> dict[str, plt.Figure]:
    d = load_ml()
    return {
        "ml_model_comparison": fig_ml_models(d["metrics"], d["meta"]["model"]),
        "ml_predicted_vs_observed": fig_ml_cv_scatter(d["cv"]),
        "ml_strands": fig_ml_strands(d["cv"]),
        "ml_shap_importance": fig_ml_importance(d["importance"]),
        "ml_shap_dependence": fig_ml_dependence(d["shap"], d["features"], d["importance"]),
    }


# --- вихід -------------------------------------------------------------------
def warmup_figures() -> dict[str, plt.Figure]:
    hp, extra = load_warmup()
    return {
        "warmup_length_distribution": fig_warmup_lengths(hp),
        "warmup_base_by_length": fig_warmup_base_by_length(hp),
        "warmup_genes": fig_warmup_genes(hp),
        "warmup_edge_distance": fig_warmup_edges(hp, extra),
    }


def main_figures() -> dict[str, plt.Figure]:
    d = load_main()
    return {
        "main_qc_depth": fig_qc_depth(d["qc"]),
        "main_noise_by_length": fig_noise_by_length(d["ranking"]),
        "main_indel_spectrum": fig_indel_spectrum(d["metrics"]),
        "main_top_unstable": fig_top_unstable(d["ranking"], d["metrics"]),
        "main_strand_bias": fig_strand_bias(d["ranking"]),
        "main_heatmap": fig_heatmap(d["metrics"], d["ranking"]),
        "main_case_studies": fig_case_studies(d["metrics"]),
        "main_batch": fig_batch(d["ranking"]),
        "main_vaf_distribution": fig_vaf_distribution(d["variants"]),
        "main_b340_calls": fig_sample_calls(d["variants"], d["metrics"]),
    }


def save(figs: dict[str, plt.Figure]) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    for name, fig in figs.items():
        fig.savefig(FIGURES / f"{name}.png")
        plt.close(fig)
        print(f"-> results/figures/{name}.png")


style()

if __name__ == "__main__":
    matplotlib.use("Agg")
    save(warmup_figures())
    if (MAIN / "variants_classified.tsv").exists():
        save(main_figures())
    if (ML / "cv_metrics.tsv").exists():
        save(ml_figures())
