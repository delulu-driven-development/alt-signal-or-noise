"""Synthetic count-level benchmarks of the screen. No patient-level performance claims.

simulate()  the original small benchmark (results/main_summary/filter_benchmark.tsv).
extended()  false-negative / false-positive grid over VAF, depth, background (by run length) and
            read-direction balance, scored with the final detection → origin classification
            (results/main_summary/fn_benchmark.tsv, fn_metrics.tsv,
             results/figures/validation/fn_sensitivity.png).
"""

import numpy as np
import pandas as pd

from src.main.screening import background, classify
from src.shared.inputs import root


def simulate(seed=584, n=100):
    rng = np.random.default_rng(seed)
    rows = []
    for dp in (80, 500, 2000):
        for signal in (0, 0.02, 0.05, 0.15, 0.45, 0.8):
            for i in range(n):
                # Re-estimate from 29 independent null peers in each trial.
                mu = 0.004 if i % 2 else 0.04
                rates = rng.beta(mu * 499, (1 - mu) * 499, 30)
                counts = rng.binomial(dp, rates[:-1])
                peers, rate, rho, inv = background(
                    counts / dp, np.full(29, dp), np.ones(29, bool), with_depth=True
                )
                true_rate = rates[-1] + (1 - rates[-1]) * signal
                a, b = rng.binomial(dp // 2, true_rate, 2)
                rows.append(
                    {
                        "signal": signal,
                        "depth": dp,
                        "forward_depth": dp // 2,
                        "reverse_depth": dp // 2,
                        "forward": a,
                        "reverse": b,
                        "alt_count": a + b,
                        "vaf": (a + b) / dp,
                        "tissue": "tumor",
                        "bg_n": peers,
                        "bg_rate": rate,
                        "rho": rho,
                        "bg_inv_depth": inv,
                        "chrom": "sim",
                        "start": i,
                        "length": 3,
                        "observed_length": 2,
                        "controls": 29,
                        "controls_ge20pct": 0,
                        "gnomad_af": np.nan,
                        "population_af": np.nan,
                    }
                )
    df = pd.DataFrame(rows)
    # Keep synthetic positives from increasing BH power for the null benchmark.
    pieces = []
    for _, group in df.groupby("signal"):
        group = group.copy()
        classify(group, TESTS)
        pieces.append(group)
    df = pd.concat(pieces)
    # Original tumor shortlist with no population or carrier flags in this simulation.
    df["old_somatic"] = (
        (df.q_value < 0.01)
        & (df.vaf >= 0.03)
        & (df.vaf < 0.30)
        & (df.vaf - df.bg_rate >= 0.03)
        & df.direction_qc.eq("pass")
        & (df.bg_rate < 0.3)
    )
    df["old_any_candidate"] = df.old_somatic | (
        (df.q_value < 0.01)
        & df.vaf.between(0.30, 0.70)
        & (df.bg_rate < 0.10)
        & df.direction_qc.eq("pass")
    )
    df["new_primary"] = df.review_tier.eq("primary")
    df["retained"] = df.review_tier.isin(["primary", "secondary"])
    return (
        df.groupby(["signal", "depth"])
        .agg(
            trials=("vaf", "size"),
            old_somatic=("old_somatic", "sum"),
            old_any_candidate=("old_any_candidate", "sum"),
            new_primary=("new_primary", "sum"),
            retained=("retained", "sum"),
        )
        .reset_index()
    )


VAFS = (0, 0.01, 0.02, 0.03, 0.05, 0.10, 0.20, 0.50, 0.80)
DEPTHS = (30, 50, 100, 250, 500, 1000, 2000)
# Background noise by run length: tumor-cohort medians (regions.tsv); "clean" = 0.4%.
MAIN = root / "results/main"
regions = pd.read_table(MAIN / "regions.tsv")
medians = regions.loc[regions.primary_rank.notna()].groupby("length").tumor.median()
BACKGROUND = {"clean": 0.004, **{f"{n} bp": medians[n] for n in range(3, 8)}}
STRANDS = {
    "balanced": (0.5, False),    # depth split 50/50, signal on both directions
    "asymmetric": (0.85, False),  # 85% of reads forward, signal on both directions
    "artifact": (0.5, True),      # the extra reads appear on the forward direction only
}
# Each observed alternative is tested in every sample with depth >= 100.
keys = ["chrom", "start"]
eligible = pd.read_table(MAIN / "samples.tsv", usecols=keys + ["depth"]).query("depth >= 100")
alternatives = pd.read_table(MAIN / "alleles.tsv", usecols=keys)
TESTS = int(eligible.groupby(keys).size().mul(alternatives.groupby(keys).size()).sum())
PREVALENCE = 0.01  # assumed share of true signals among observations, for precision


def extended(seed=584, n=60, rho=0.002):
    from src.validation.final_calls import classify_final

    rng = np.random.default_rng(seed)
    rows = []
    for bg_label, mu in BACKGROUND.items():
        run_length = 3 if bg_label == "clean" else int(bg_label.split()[0])
        for dp in DEPTHS:
            for signal in VAFS:
                for strand, (fwd_share, artifact) in STRANDS.items():
                    if signal == 0 and strand == "artifact":
                        continue
                    for i in range(n):
                        rates = rng.beta(mu * (1 / rho - 1), (1 - mu) * (1 / rho - 1), 30)
                        counts = rng.binomial(dp, rates[:-1])
                        peers, rate, rho_hat, inv = background(
                            counts / dp, np.full(29, dp), np.ones(29, bool), with_depth=True
                        )
                        fd = int(round(dp * fwd_share))
                        rd = dp - fd
                        noise = rates[-1]
                        if artifact:  # excess on one direction only
                            a = rng.binomial(fd, noise + (1 - noise) * min(1, 2 * signal))
                            b = rng.binomial(rd, noise)
                        else:
                            true = noise + (1 - noise) * signal
                            a, b = rng.binomial(fd, true), rng.binomial(rd, true)
                        rows.append(
                            dict(
                                chrom=f"{bg_label}|{dp}", start=i, length=run_length, observed_length=run_length - 1,
                                background_label=bg_label, strand=strand, signal=signal,
                                depth=dp, forward_depth=fd, reverse_depth=rd, forward=a, reverse=b,
                                alt_count=a + b, vaf=(a + b) / dp, tissue="tumor", sample=f"s{i}",
                                bg_n=peers, bg_rate=rate, rho=rho_hat, bg_inv_depth=inv,
                                controls=29, controls_ge20pct=0, gnomad_af=np.nan,
                                population_af=np.nan, q20_depth=np.nan, q20_vaf=np.nan,
                                delta=-1, gene="SIM", base="A", allele_id=f"{bg_label}|{dp}|{i}",
                            )
                        )
    df = pd.DataFrame(rows)
    pieces = []
    for _, group in df.groupby(["signal", "strand"]):  # positives must not boost BH power
        group = group.copy()
        classify(group, TESTS)
        pieces.append(classify_final(group))
    df = pd.concat(pieces, ignore_index=True)
    df["truth"] = np.select(
        [df.signal.eq(0), df.strand.eq("artifact")], ["null", "artifact"], default="signal"
    )
    df["detected"] = df.detection_status.eq("signal")
    df["called"] = df.final_class.isin(["somatic", "germline"])
    df["somatic"] = df.final_class.eq("somatic")
    df["review"] = df.final_class.ne("noise")  # anything a reviewer would see
    cells = (
        df.groupby(["truth", "background_label", "strand", "depth", "signal"])
        .agg(trials=("vaf", "size"), detected=("detected", "mean"), called=("called", "mean"),
             somatic=("somatic", "mean"), review=("review", "mean"))
        .reset_index()
    )
    return df, cells


def metrics(cells):
    """Sensitivity / FNR for true signals, FPR for nulls and strand artifacts, precision at 1%."""
    pos = cells[cells.truth.eq("signal")]
    neg = cells[cells.truth.isin(["null", "artifact"])]
    fpr_call = (neg.called * neg.trials).sum() / neg.trials.sum()
    fpr_review = (neg.review * neg.trials).sum() / neg.trials.sum()
    by = pos.groupby("signal").apply(
        lambda g: pd.Series({
            "trials": g.trials.sum(),
            "detection_sensitivity": (g.detected * g.trials).sum() / g.trials.sum(),
            "call_sensitivity": (g.called * g.trials).sum() / g.trials.sum(),
            "somatic_sensitivity": (g.somatic * g.trials).sum() / g.trials.sum(),
            "review_retention": (g.review * g.trials).sum() / g.trials.sum(),
        }), include_groups=False,
    ).reset_index()
    by["false_negative_rate"] = 1 - by.review_retention
    by["false_positive_rate_call"] = fpr_call
    by["false_positive_rate_review"] = fpr_review
    p = PREVALENCE
    by["precision_call_at_1pct"] = by.call_sensitivity * p / (
        by.call_sensitivity * p + fpr_call * (1 - p)
    ).replace(0, np.nan)
    by["review_workload_null"] = (cells[cells.truth.eq("null")].review * cells[cells.truth.eq("null")].trials).sum() / cells[cells.truth.eq("null")].trials.sum()
    return by


def figure(cells):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from src.shared.figures import style

    style()
    pos = cells[cells.truth.eq("signal") & cells.strand.eq("balanced")]
    fig, axes = plt.subplots(1, len(BACKGROUND), figsize=(16, 4.2), sharey=True, layout="constrained")
    for ax, label in zip(axes, BACKGROUND):
        m = pos[pos.background_label.eq(label)].pivot(index="signal", columns="depth", values="review")
        im = ax.imshow(m.to_numpy(), origin="lower", aspect="auto", vmin=0, vmax=1, cmap="Blues")
        ax.set_xticks(range(len(m.columns)), m.columns, rotation=45)
        ax.set_yticks(range(len(m.index)), [f"{v:.0%}" for v in m.index])
        ax.set_title(f"background {label} ({BACKGROUND[label]:.1%})", fontsize=10)
        ax.set_xlabel("depth")
        for (yi, xi), v in np.ndenumerate(m.to_numpy()):
            ax.text(xi, yi, f"{v:.0%}"[:-1] if v < 1 else "100", ha="center", va="center", fontsize=6.5,
                    color="white" if v > 0.6 else "black")
    axes[0].set_ylabel("true VAF")
    fig.colorbar(im, ax=axes, shrink=0.8, label="share retained (not noise)")
    fig.suptitle("Synthetic false-negative benchmark · balanced directions · tumor", x=0.01, ha="left")
    folder = root / "results/figures/validation"
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / "fn_sensitivity.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    simulate().to_csv(
        root / "results/main_summary/filter_benchmark.tsv", sep="\t", index=False
    )
    _, cells = extended()
    cells.to_csv(root / "results/main_summary/fn_benchmark.tsv", sep="\t", index=False)
    m = metrics(cells)
    m.to_csv(root / "results/main_summary/fn_metrics.tsv", sep="\t", index=False)
    print(m.round(3).to_string(index=False))
    figure(cells)
