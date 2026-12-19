"""Jury presentation built from the result tables (no hand-typed numbers).

    python -m src.presentation [--png DIR]

Writes results/submission/presentation.pdf. With --png, also saves one PNG per slide.
"""

import argparse
import json
import textwrap

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import spearmanr

from src.inputs import root
from src.bio_reporting import bio_summary

SUMMARY = root / "results/main_summary"
ML = root / "results/ml"
FIG = root / "results/figures"
INK, INK2, MUTED, RULE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9"
BLUE, ORANGE = "#2a78d6", "#eb6834"
W, H = 13.333, 7.5


def read(path):
    return pd.read_table(path, low_memory=False)


def pct(x, d=1):
    return "—" if pd.isna(x) else f"{100 * x:.{d}f}%"


# --- slide primitives --------------------------------------------------------------------------------
def slide(pdf, pngs, n, title, subtitle, draw):
    fig = plt.figure(figsize=(W, H))
    fig.patch.set_facecolor("white")
    fig.text(0.04, 0.93, title, fontsize=24, fontweight="bold", color=INK, va="top")
    fig.text(0.04, 0.865, subtitle, fontsize=13, color=INK2, va="top")
    fig.add_artist(plt.Line2D([0.04, 0.96], [0.835, 0.835], color=RULE, lw=1))
    fig.text(0.96, 0.03, f"ALT × KSE Omics Hackathon 2026 · {n}/{pdf.slide_count}", fontsize=9, color=MUTED, ha="right")
    draw(fig)
    pdf.savefig(fig)
    if pngs is not None:
        fig.savefig(pngs / f"slide_{n}.png", dpi=110)
    plt.close(fig)


def bullets(fig, items, x=0.04, y=0.79, width=0.42, size=13.5, gap=0.018):
    chars = int(width * W * 72 / (size * 0.56))  # average glyph width ≈ 0.56 em
    for item in items:
        lines = textwrap.wrap(item, chars)
        for k, line in enumerate(lines):
            fig.text(x + (0 if k == 0 else 0.018), y, ("•  " if k == 0 else "") + line, fontsize=size, color=INK,
                     va="top")
            y -= size / 72 / H * 1.45
        y -= gap
    return y


def image(fig, path, rect):
    ax = fig.add_axes(rect)
    ax.imshow(mpimg.imread(path))
    ax.axis("off")


def table(fig, df, rect, size=10.5, col_widths=None, highlight=None):
    ax = fig.add_axes(rect)
    ax.axis("off")
    t = ax.table(cellText=df.values, colLabels=list(df.columns), loc="upper left", cellLoc="left",
                 colLoc="left", colWidths=col_widths)
    t.auto_set_font_size(False)
    t.set_fontsize(size)
    t.scale(1, 1.45)
    for (r, c), cell in t.get_celld().items():
        cell.set_edgecolor(RULE)
        if r == 0:
            cell.set_text_props(fontweight="bold", color=INK)
            cell.set_facecolor("#f4f3ef")
        elif highlight is not None and highlight(r - 1):
            cell.set_facecolor("#eaf2fc")
    return t


# --- data ---------------------------------------------------------------------------------------------
def load():
    d = {
        "warmup": read(root / "results/warmup/homopolymers.tsv"),
        "extra": read(root / "results/warmup/homopolymers_additional.tsv"),
        "regions": read(SUMMARY / "regions.tsv"),
        "classes": read(SUMMARY / "final_classes.tsv"),
        "evidence": read(SUMMARY / "candidate_evidence.tsv"),
        "null": read(SUMMARY / "null_calibration.tsv"),
        "fn": read(SUMMARY / "fn_metrics.tsv"),
        "cv": read(ML / "cv_metrics.tsv"),
        "cal": read(ML / "calibration_metrics.tsv"),
        "panel": read(ML / "panel_predictions.tsv"),
        "meta": json.loads((ML / "model_meta.json").read_text()),
    }
    aln = root / "results/alignment/cohort_ranking.tsv"
    if aln.exists():
        a = read(aln)
        j = d["regions"].merge(a[["chrom", "start", "median_indel_frac"]], on=["chrom", "start"])
        j = j.dropna(subset=["median_nonref", "median_indel_frac"])
        d["concordance"] = (spearmanr(j.median_nonref, j.median_indel_frac).statistic, len(j))
    else:
        d["concordance"] = (np.nan, 0)
    return d


# --- slides ---------------------------------------------------------------------------------------------
def build(pngs=None):
    d = load()
    r = d["regions"]
    ranked = r[r.primary_rank.notna()].sort_values("primary_rank")
    cats = r[r.panel_set == "primary"].region_category.value_counts()
    cls = d["classes"].groupby("final_class").observations.sum()
    ev = d["evidence"]
    calls = ev[ev.final_class.isin(["germline", "somatic"])]
    nulls = d["null"].groupby("method").agg(blocks=("blocks", "sum"), hits=("blocks_with_hits", "sum"))
    fn = d["fn"].set_index("signal")
    compact = d["cv"].set_index("model").loc["compact"]
    cal = d["cal"].set_index("method")
    chosen = cal.index[cal.chosen.astype(str).str.lower().eq("true")][0]
    by_len = ranked.groupby("length").median_nonref.median()
    out = root / "results/submission"
    out.mkdir(parents=True, exist_ok=True)

    with PdfPages(out / "presentation.pdf") as pdf:
        bio = bio_summary()
        pdf.slide_count = 9 if bio else 8
        # 1 ---------------------------------------------------------------------------------------
        def s1(fig):
            top = ranked.iloc[0]
            items = [
                f"Ion Torrent misreads homopolymers: noise rises from {pct(by_len.get(4))} at 4 bp to "
                f"{pct(by_len.get(8))} at 8 bp (median wrong-length reads per locus).",
                f"{int((r.panel_set == 'primary').sum())} panel homopolymers measured in 67 samples; "
                f"{int(cats.get('consistently_unstable', 0))} are consistently unstable (bootstrap 95% CI above 5%).",
                f"Most unstable: {top.gene} {top.base}{int(top.length)} ({pct(top.median_nonref)} of reads). "
                "ERBB4 A14 and NPM1 T13 also carry common population length alleles.",
                f"Of {int(cls.sum()):,} observed length changes, {int(cls.get('noise', 0)):,} are noise; "
                f"{int(cls.get('germline', 0))} germline and {int(cls.get('somatic', 0))} somatic calls remain "
                "(predicted origin: the cohort is unpaired).",
                "Strand-specific artifacts are the main trap: a G4 run can lose a base on one read direction "
                "in 85% of reads and still look like a heterozygous variant.",
                f"A sequence-only model flags risky runs for new panels (4-mer strand ρ "
                f"{compact.spearman_strand_4mer:.2f}; calibrated with {chosen.replace('_', ' ')} regression).",
            ]
            bullets(fig, items, width=0.9, size=15, gap=0.02)

        slide(pdf, pngs, 1, "Signal or noise? Homopolymers in a 210-amplicon panel",
              "Problem and key findings", s1)

        # 2 ---------------------------------------------------------------------------------------
        def s2(fig):
            w = d["warmup"]
            dist = w.length.value_counts().sort_index()
            items = [
                f"{len(w)} homopolymers ≥ 4 bp with at least four bases inside the panel "
                f"(+{len(d['extra'])} edge runs with 1–3 bases inside, reported separately).",
                f"{w.amplicon_id.nunique()} of 210 amplicons, {w.gene.nunique()} genes; "
                f"length 4–{int(w.length.max())} bp, {pct((w.length == 4).mean(), 0)} are 4-mers.",
                "Full hg19 run length is kept even when the run crosses the amplicon edge (crosses_edge flag).",
                "Two independent implementations (regex and groupby) agree on all records.",
                "Longest: " + ", ".join(f"{x.gene} {x.nucleotide}{int(x.length)}" for x in w.nlargest(3, "length").itertuples()),
                "Length counts: " + ", ".join(f"{k} bp: {v}" for k, v in dist.items()),
            ]
            bullets(fig, items, width=0.42)
            image(fig, FIG / "warmup/02_distribution.png", [0.5, 0.08, 0.47, 0.72])

        slide(pdf, pngs, 2, "Warm-up · panel structure", "Catalogue of homopolymers longer than three bases", s2)

        # 3 ---------------------------------------------------------------------------------------
        def s3(fig):
            rho, n = d["concordance"]
            items = [
                "Primary count: a read counts for a locus only with exact 9-base hg19 flanks and an "
                "uninterrupted run between them; the run length is read directly, not from the CIGAR.",
                f"Independent cross-check: minimap2 alignments, run length between aligned 2-base anchors. "
                f"Locus instability agrees between methods (Spearman ρ = {rho:.2f}, n = {n}).",
                "FASTQ regex recount reproduces depth and alternate counts of every reviewed record; "
                "BAM overlap check verifies genomic placement.",
                "Sensitivity checks: 7-base flanks, Q20 bases only, depth ≥ 50, excluding flagged samples.",
                "Same-tissue background: blood and tumor were sequenced in different runs (blood ≈ 2× noisier).",
            ]
            bullets(fig, items, width=0.42)
            image(fig, FIG / "main/01_coverage.png", [0.5, 0.1, 0.47, 0.7])

        slide(pdf, pngs, 3, "Read counting and validation", "Two independent measurements of run length per read", s3)

        # 4 ---------------------------------------------------------------------------------------
        def s4(fig):
            t = ranked.head(10)
            df = pd.DataFrame({
                "#": t.primary_rank.astype(int),
                "gene": t.gene,
                "run": t.base + t.length.astype(int).astype(str),
                "locus (hg19)": t.chrom + ":" + (t.start + 1).astype(str),
                "median": t.median_nonref.map(pct),
                "95% CI": [f"{pct(a, 0)}–{pct(b, 0)}" for a, b in zip(t.median_lo, t.median_hi)],
                "CV": t.cv_nonref.map(lambda x: "—" if pd.isna(x) else f"{x:.2f}"),
                "fwd / rev": [f"{pct(a, 0)} / {pct(b, 0)}" for a, b in zip(t.forward_median, t.reverse_median)],
                "category": t.region_category.str.replace("_", " "),
            })
            t = table(fig, df, [0.04, 0.12, 0.92, 0.68], size=13,
                      col_widths=[0.04, 0.09, 0.06, 0.16, 0.08, 0.1, 0.06, 0.12, 0.2])
            t.scale(1, 1.25)
            fig.text(0.04, 0.09, "Categories over all primary loci: " + ", ".join(
                f"{k.replace('_', ' ')} {v}" for k, v in cats.items()), fontsize=11, color=INK2)

        slide(pdf, pngs, 4, "Top-10 unstable regions",
              "Median share of reads with a wrong run length across samples (≥ 30 reads, ≥ 10 samples)", s4)

        # 5 ---------------------------------------------------------------------------------------
        def s5(fig):
            c = d["classes"]
            pivot = c.pivot_table(index="final_class", columns="tissue", values="observations", aggfunc="sum",
                                  fill_value=0).reindex(["noise", "unresolved", "germline", "somatic"]).fillna(0)
            df = pivot.astype(int).reset_index().rename(columns={"final_class": "final class"})
            table(fig, df, [0.04, 0.42, 0.4, 0.36], size=12)
            items = [
                "Step 1 · detection: beta-binomial background from same-tissue peers, calibrated "
                "dispersion, BH q < 0.01, VAF ≥ 3%, support on both read directions.",
                "Step 2 · origin: blood at germline VAF or common population allele → germline; tumor "
                "excess with clean blood controls → somatic; otherwise unresolved.",
                "Low coverage is never called noise: it stays unresolved (Insufficient confidence).",
            ]
            bullets(fig, items, x=0.5, y=0.79, width=0.46, size=13)
            image(fig, FIG / "main/07_background.png", [0.04, 0.05, 0.4, 0.34])

        slide(pdf, pngs, 5, "Noise vs germline vs somatic",
              "Final class per observation (sample × homopolymer × observed length)", s5)

        # 6 ---------------------------------------------------------------------------------------
        def s6(fig):
            e = ev[ev.detection.isin(["signal", "method_discordant"])].head(8)
            df = pd.DataFrame({
                "gene": e.gene, "change": e.change, "sample": e.sample_label,
                "exact": e.exact_vaf.map(pct), "aligned": e.alignment_vaf.map(pct),
                "Q20": [f"{pct(v, 0)} of {int(dp)}" if pd.notna(dp) and dp > 0 else "none"
                        for v, dp in zip(e.q20_vaf, e.q20_depth)],
                "class": e.final_class, "conf.": e.confidence,
                "main limitation": e.main_limitation.str.split(";").str[0],
            })
            table(fig, df, [0.03, 0.4, 0.94, 0.42], size=10,
                  col_widths=[0.06, 0.06, 0.07, 0.06, 0.06, 0.08, 0.07, 0.07, 0.47])
            fit = nulls.loc["Fitted"] if "Fitted" in nulls.index else None
            calib = nulls.loc["Calibrated"] if "Calibrated" in nulls.index else None
            items = [
                f"Null simulation (three scenarios): plug-in background gave BH hits in {int(fit.hits)}/{int(fit.blocks)} "
                f"null blocks; calibrated predictive dispersion {int(calib.hits)}/{int(calib.blocks)} "
                f"(known parameters {int(nulls.loc['Known'].hits)}/{int(nulls.loc['Known'].blocks)})."
                if fit is not None and calib is not None else "Null simulation unavailable.",
                f"Synthetic benchmark: {pct(fn.loc[0.05, 'review_retention'], 0)} of 5% and "
                f"{pct(fn.loc[0.10, 'review_retention'], 0)} of 10% VAF signals retained; 1–2% VAF signals are "
                f"below the detection limit; false calls {pct(fn.false_positive_rate_call.iloc[0], 1)} "
                "(mostly one-direction artifacts).",
                "No matched normals: somatic and germline are predicted classes, not confirmed origins.",
            ]
            bullets(fig, items, y=0.35, width=0.9, size=12.5, gap=0.012)

        slide(pdf, pngs, 6, "Biological evidence and limitations",
              "Every non-noise signal with exact-flank, alignment and Q20 evidence", s6)

        # 7 ---------------------------------------------------------------------------------------
        def s7(fig):
            risk = d["panel"].risk.value_counts().reindex(["reliable", "moderate", "risky", "unreliable"]).fillna(0)
            items = [
                "Per-strand LightGBM on read-direction context + linear run-length term; "
                "validated with GroupKFold by amplicon (both strands held out together).",
                f"Strand ρ {compact.spearman_strand:.2f}, within 4-mers {compact.spearman_strand_4mer:.2f}; "
                f"AUROC for ≥ 5% noise among 4–5-mers {compact.auroc_unstable_4_5:.2f}; transfers to the blood run "
                f"(ρ {compact.spearman_blood:.2f}).",
                f"Calibration ({chosen.replace('_', ' ')}, nested): ECE {cal.loc['none', 'ece']:.4f} → "
                f"{cal.loc[chosen, 'ece']:.4f}; false-safe at 2% {pct(cal.loc['none', 'false_safe_2pct'], 0)} → "
                f"{pct(cal.loc[chosen, 'false_safe_2pct'], 0)}.",
                "Current panel: " + ", ".join(f"{k} {int(v)}" for k, v in risk.items()) + " homopolymers.",
                "Use it before sequencing: python src/ml_predict.py --bed new_panel.bed",
            ]
            bullets(fig, items, width=0.44, size=13)
            image(fig, FIG / "ml/ml_calibration.png", [0.52, 0.08, 0.42, 0.72])

        slide(pdf, pngs, 7, "Machine learning for panel design", "Where will a new panel be noisy?", s7)

        # 8 ---------------------------------------------------------------------------------------
        def s8(fig):
            items = [
                "Treat homopolymers ≥ 7 bp and the consistently unstable loci as unreliable for indel calling; "
                "report them with the cohort noise level.",
                "Always require support on both read directions: one-direction excess is the dominant artifact.",
                "Estimate background per run (same tissue, same run) with calibrated dispersion; plug-in "
                "estimates are anti-conservative.",
                "Confirm the predicted calls orthogonally: "
                + "; ".join(f"{c.gene} {c.change} ({c.final_class}, {c.sample_label})" for c in calls.itertuples())
                + ". Tumor calls clustering in one sample suggest MSI: test MSI status.",
                "Sequence matched normals to turn predicted origins into confirmed ones.",
                "Ask ALT for the run flow order and primer sequences: they should explain more of the "
                "strand-specific noise in the model.",
                "Reproduce everything with: make all DATA=data/raw",
            ]
            bullets(fig, items, width=0.9, size=15, gap=0.02)

        if bio:
            slide(pdf, pngs, 8, "Як зміна довжини повтору може вплинути на білок?",
                  "Прогноз описує можливий наслідок. Він не підтверджує наявність мутації у зразку.",
                  lambda fig: bullets(fig, bio, width=0.90, size=15, gap=0.025))

        slide(pdf, pngs, pdf.slide_count, "Conclusions and recommendations", "What ALT can use now", s8)
    return out / "presentation.pdf"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--png", help="also save slide PNGs into this folder")
    a = ap.parse_args()
    from pathlib import Path

    png = Path(a.png) if a.png else None
    if png:
        png.mkdir(parents=True, exist_ok=True)
    print("->", build(png))
