"""Same-tissue background estimation, multiple testing and screening rules."""

import numpy as np


def peer_mask(blood, depth, j):
    peer = (blood == blood[j]) & (depth >= 30)
    peer[j] = False
    return peer


# Empirical-Bayes weight (pseudo-samples) of the pooled dispersion prior. Chosen with the null
# simulation in src/validation/sensitivity.py; see results/main_summary/null_calibration.tsv.
SHRINK_DF = 40


def background(rate, depth, mask, with_depth=False):
    """Robust same-tissue beta-binomial moments, excluding the tested sample.

    With with_depth=True also return the mean inverse depth of the peers that
    entered the estimate (needed for the predictive dispersion).
    """
    x = rate[mask]
    n = depth[mask]
    if len(x) < 10:
        return (len(x), np.nan, np.nan, np.nan) if with_depth else (len(x), np.nan, np.nan)
    med = np.median(x)
    scale = 1.4826 * np.median(abs(x - med))
    # Do not trim intrinsically unstable loci or truncate sparse backgrounds at zero.
    if med < 0.10:
        keep = x <= min(0.25, med + max(0.03, 5 * scale))
        x, n = x[keep], n[keep]
    if len(x) < 10:
        return (len(x), np.nan, np.nan, np.nan) if with_depth else (len(x), np.nan, np.nan)
    mean = (x.sum() + 0.5 / n.mean()) / (len(x) + 1 / n.mean())
    inv = (1 / n).mean()
    rho = (x.var(ddof=1) / (mean * (1 - mean)) - inv) / (1 - inv)
    rho = np.clip(rho, 1e-5, 0.5)
    return (len(x), mean, rho, inv) if with_depth else (len(x), mean, rho)


def predictive_rho(n, rho, inv_depth, prior):
    """Dispersion of the predictive beta-binomial for a new sample.

    1. Shrink the noisy per-locus dispersion (estimated from ~10–35 peers) towards a
       pooled prior with SHRINK_DF pseudo-samples (empirical Bayes), upwards only.
    2. Add the sampling variance of the estimated mean rate:
       Var(mu_hat) = mu(1-mu) * (rho + (1-rho) * mean(1/depth)) / n_peers.
    Plug-in p-values that ignore both are anti-conservative (21/140 null blocks with BH hits).
    """
    n = np.asarray(n, float)
    d = np.maximum(n - 1, 1)
    # One-sided: the prior may only raise a low estimate. Shrinking a genuinely noisy locus
    # (e.g. a G4 strand artifact) towards the pool would make its test anti-conservative.
    shrunk = np.maximum(rho, (d * rho + SHRINK_DF * prior) / (d + SHRINK_DF))
    return np.clip(shrunk + (shrunk + (1 - shrunk) * inv_depth) / n, 1e-5, 0.5)


def dispersion_prior(var):
    """Pooled dispersion per tissue and run length (≥ 8 bp pooled), median over loci."""
    one = var.drop_duplicates(["chrom", "start", "observed_length", "tissue"])
    one = one[np.isfinite(one.rho)].assign(L=one.length.clip(upper=8))
    prior = one.groupby(["tissue", "L"]).rho.median()
    key = list(zip(var.tissue, var.length.clip(upper=8)))
    fallback = one.groupby("tissue").rho.median()
    return np.array([prior.get(k, fallback.get(k[0], np.nan)) for k in key])


def classify(var, tests):
    from scipy.stats import betabinom, false_discovery_control, fisher_exact

    if "rho_raw" not in var:
        var["rho_raw"] = var.rho
        if "bg_inv_depth" in var:
            var["rho"] = predictive_rho(
                var.bg_n, var.rho_raw, var.bg_inv_depth, dispersion_prior(var)
            )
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
    if len(ps):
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
    # Secondary review is separate from the primary BH family. The low-depth
    # multiplier is exploratory and does not establish FDR control.
    var["review_tier"] = "none"
    var["review_reason"] = ""
    var["low_depth_adjusted_p"] = np.nan
    low = (
        var.depth.between(30, 99)
        & (var.bg_n >= 10)
        & (var.alt_count >= 5)
        & (var.vaf > var.bg_rate)
    )
    z = var[low]
    scale = 1 / z.rho - 1
    var.loc[low, "low_depth_adjusted_p"] = np.minimum(
        1,
        max(tests, len(var))
        * betabinom.cdf(
            z.depth - z.alt_count, z.depth, (1 - z.bg_rate) * scale, z.bg_rate * scale
        ),
    )
    strict = (var.q_value < 0.01) & (var.vaf >= 0.03)
    extra = (
        ((var.q_value < 0.05) | (var.low_depth_adjusted_p < 0.01))
        & (var.forward >= 2)
        & (var.reverse >= 2)
    )
    for r in var[strict | extra].itertuples():
        fd, rd = r.forward_depth, r.reverse_depth
        a, b = r.forward / max(fd, 1), r.reverse / max(rd, 1)
        p = fisher_exact(
            [[r.forward, fd - r.forward], [r.reverse, rd - r.reverse]]
        ).pvalue
        # Each direction tested on its own against the background: a real allele raises both.
        scale = 1 / r.rho - 1
        pf, pr = (
            betabinom.sf(k - 1, d, r.bg_rate * scale, (1 - r.bg_rate) * scale) if d else 1.0
            for k, d in ((r.forward, fd), (r.reverse, rd))
        )
        qc = "pass"
        if min(fd, rd) < 20:
            qc = "limited direction depth"
        elif (
            min(r.forward, r.reverse) < 2
            or (p < 0.01 and min(a, b) * 3 < max(a, b))
            or (min(pf, pr) < 0.001 and max(pf, pr) >= 0.05)
        ):
            qc = "direction imbalance"
        var.loc[r.Index, ["direction_qc", "strand_p"]] = [qc, p]
        if not strict.at[r.Index]:
            if qc == "pass" and r.bg_rate < 0.30:
                why = (
                    "limited total depth"
                    if r.depth < 100
                    else ("low allele fraction" if r.vaf < 0.03 else "borderline BH")
                )
                var.loc[r.Index, ["review_tier", "review_reason"]] = ["secondary", why]
            continue
        label = "uncertain"
        reason = qc
        if qc != "pass":
            if r.tissue == "tumor":
                label = "uncertain_tumor_signal"
        elif getattr(r, "af_conflict", False):
            reason = "conflicting population sources"
        elif r.bg_rate >= 0.3:
            reason = "high background"
        elif r.tissue == "blood" and 0.30 <= r.vaf <= 0.70 and r.bg_rate < 0.10:
            label, reason = "germline_het_candidate", "near half, both directions"
        elif r.tissue != "tumor":
            reason = "blood outlier"
        elif np.isfinite(getattr(r, "normal_depth", np.nan)):
            if r.normal_depth < 100 or getattr(r, "normal_alt", np.nan) != 0:
                label, reason = (
                    "tumor_origin_uncertain",
                    "insufficient normal depth or shared support",
                )
            elif r.vaf - r.bg_rate >= 0.03:
                label, reason = (
                    "somatic_candidate",
                    "tumor excess, zero support in confirmed normal",
                )
            else:
                reason = "ambiguous effect size"
        elif (
            r.controls < 5
            or r.controls_ge20pct
            or r.population_af >= 0.01
            or r.gnomad_af >= 0.01
            or getattr(r, "combined_af", np.nan) >= 0.01
        ):
            reason = "control or population flag"
        elif r.vaf >= 0.30:
            label, reason = (
                "tumor_origin_uncertain",
                "high tumor VAF, no matched normal",
            )
        elif r.vaf - r.bg_rate < 0.03:
            reason = "ambiguous effect size"
        else:
            label, reason = "somatic_candidate", "tumor excess, both directions"
        var.loc[r.Index, ["classification", "reason", "direction_qc", "strand_p"]] = [
            label,
            reason,
            qc,
            p,
        ]

        if label.endswith("_candidate"):
            var.loc[r.Index, ["review_tier", "review_reason"]] = ["primary", reason]
        elif qc == "pass" and r.bg_rate < 0.30:
            var.loc[r.Index, ["review_tier", "review_reason"]] = ["secondary", reason]
        elif qc != "pass":
            var.loc[r.Index, ["review_tier", "review_reason"]] = ["technical", qc]
