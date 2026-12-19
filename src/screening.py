"""Same-tissue background estimation, multiple testing and screening rules."""

import numpy as np


def peer_mask(blood, depth, j):
    peer = (blood == blood[j]) & (depth >= 30)
    peer[j] = False
    return peer


def background(rate, depth, mask):
    """Robust same-tissue beta-binomial moments, excluding the tested sample."""
    x = rate[mask]
    n = depth[mask]
    if len(x) < 10:
        return len(x), np.nan, np.nan
    med = np.median(x)
    scale = 1.4826 * np.median(abs(x - med))
    # Do not trim intrinsically unstable loci or truncate sparse backgrounds at zero.
    if med < 0.10:
        keep = x <= min(0.25, med + max(0.03, 5 * scale))
        x, n = x[keep], n[keep]
    if len(x) < 10:
        return len(x), np.nan, np.nan
    mean = (x.sum() + 0.5 / n.mean()) / (len(x) + 1 / n.mean())
    inv = (1 / n).mean()
    rho = (x.var(ddof=1) / (mean * (1 - mean)) - inv) / (1 - inv)
    return len(x), mean, np.clip(rho, 1e-5, 0.5)


def classify(var, tests):
    from scipy.stats import betabinom, false_discovery_control, fisher_exact

    eligible = (var.depth >= 100) & (var.bg_n >= 10)
    var["p_value"] = np.nan
    var.loc[eligible, "p_value"] = 1.0
    # Pre-screened observations and zero counts remain in the multiple-test denominator.
    screen = eligible & (var.alt_count >= 5) & (var.vaf > var.bg_rate)
    x = var[screen]
    scale = 1 / x.rho - 1
    var.loc[screen, "p_value"] = np.clip(
        betabinom.sf(
            x.alt_count - 1, x.depth, x.bg_rate * scale, (1 - x.bg_rate) * scale
        ),
        1e-14,
        1,
    )
    # Avoid cancellation in 1-CDF for extreme upper tails using the reflected distribution.
    tail = var.loc[screen, "p_value"] < 1e-7
    extreme = x[tail]
    conc = 1 / extreme.rho - 1
    var.loc[extreme.index, "p_value"] = betabinom.cdf(
        extreme.depth - extreme.alt_count,
        extreme.depth,
        (1 - extreme.bg_rate) * conc,
        extreme.bg_rate * conc,
    )
    var["q_value"] = np.nan
    ps = var.loc[eligible, "p_value"].to_numpy()
    var.loc[eligible, "q_value"] = false_discovery_control(
        np.pad(ps, (0, tests - len(ps)), constant_values=1)
    )[: len(ps)]
    var["classification"] = np.select(
        [var.depth < 100, var.bg_n < 10], ["low_depth", "uncertain"], default="noise"
    )
    var["reason"] = np.select(
        [var.depth < 100, var.bg_n < 10],
        ["depth below 100", "few peers"],
        default="background or weak support",
    )
    var.loc[(var.q_value < 0.01) & (var.vaf < 0.03), ["classification", "reason"]] = [
        "below_vaf_threshold",
        "BH screen passed, VAF below 3%",
    ]
    var["strand_p"] = np.nan
    var["direction_qc"] = "untested"
    for r in var[(var.q_value < 0.01) & (var.vaf >= 0.03)].itertuples():
        fd, rd = r.forward_depth, r.reverse_depth
        a, b = r.forward / max(fd, 1), r.reverse / max(rd, 1)
        p = fisher_exact(
            [[r.forward, fd - r.forward], [r.reverse, rd - r.reverse]]
        ).pvalue
        qc = "pass"
        if min(fd, rd) < 20:
            qc = "limited direction depth"
        elif min(r.forward, r.reverse) < 2 or (p < 0.01 and min(a, b) * 3 < max(a, b)):
            qc = "direction imbalance"
        label = "uncertain"
        reason = qc
        if qc != "pass":
            if r.tissue == "tumor":
                label = "uncertain_tumor_signal"
        elif getattr(r, "af_conflict", False):
            reason = "conflicting population sources"
        elif r.bg_rate >= 0.3:
            reason = "high background"
        elif 0.30 <= r.vaf <= 0.70 and r.bg_rate < 0.10:
            label, reason = "germline_het_candidate", "near half, both directions"
        elif r.tissue != "tumor":
            reason = "blood outlier"
        elif (
            r.controls < 5
            or r.controls_ge20pct
            or r.population_af >= 0.01
            or r.gnomad_af >= 0.01
            or getattr(r, "combined_af", np.nan) >= 0.01
        ):
            reason = "control or population flag"
        elif r.vaf >= 0.30 or r.vaf - r.bg_rate < 0.03:
            reason = "ambiguous effect size"
        else:
            label, reason = "somatic_candidate", "tumor excess, both directions"
        var.loc[r.Index, ["classification", "reason", "direction_qc", "strand_p"]] = [
            label,
            reason,
            qc,
            p,
        ]
