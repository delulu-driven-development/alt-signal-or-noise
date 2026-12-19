"""Sample-stratified bootstrap and residual instability estimates."""

import warnings

import numpy as np
from scipy.special import entr
from scipy.stats import rankdata

LOCUS = ["chrom", "start"]


def stability_metrics(samples, var, repeats=1000, seed=584):
    key = LOCUS + ["sample"]
    calls = var[var.review_tier.eq("primary")].groupby(key).alt_count.sum()
    x = samples.loc[samples.depth >= 30].set_index(key).copy()
    x["candidate_reads"] = calls.reindex(x.index, fill_value=0)
    x["residual"] = (x.depth - x.reference_count - x.candidate_reads) / (
        x.depth - x.candidate_reads
    ).replace(0, np.nan)
    x["has_candidate"] = x.candidate_reads.gt(0)
    terms = var.assign(term=entr(var.vaf)).groupby(key).term.sum()
    x["bits"] = (
        entr(x.reference_count / x.depth) + terms.reindex(x.index, fill_value=0)
    ) / np.log(2)
    result = x.groupby(LOCUS).agg(
        technical_noise_proxy=("residual", "median"),
        biological_signal_rate=("has_candidate", "mean"),
        length_entropy_bits=("bits", "median"),
        residual_n=("residual", "count"),
        n=("depth", "size"),
    )
    result.loc[result.n < 10, ["biological_signal_rate", "length_entropy_bits"]] = (
        np.nan
    )
    result.loc[result.residual_n < 10, "technical_noise_proxy"] = np.nan
    eligible = result.index[result.n >= 10]
    ids = samples[["tissue", "sample"]].drop_duplicates()
    mat = (
        x.nonref_fraction.unstack("sample")
        .reindex(index=eligible, columns=ids["sample"])
        .to_numpy()
    )
    rng = np.random.default_rng(seed)
    draws = np.column_stack(
        [
            rng.choice(idx, (repeats, len(idx)))
            for idx in ids.groupby("tissue").indices.values()
        ]
    )
    estimates = []
    for batch in np.array_split(draws, max(1, repeats // 25)):
        values = mat[:, batch]
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "All-NaN slice encountered")
            score = np.nanmedian(values, axis=2)
        score[np.isfinite(values).sum(2) < 10] = np.nan
        estimates.append(score)
    scores = np.hstack(estimates)
    ranks = rankdata(-scores, axis=0, method="min", nan_policy="omit")
    result.loc[eligible, "bootstrap_eligible"] = np.isfinite(scores).mean(1)
    for k in [10, 20]:
        result.loc[eligible, f"top{k}_probability"] = (ranks <= k).mean(1)
    for matrix, label in [(scores, "median"), (ranks, "rank")]:
        result.loc[eligible, [label + "_lo", label + "_hi"]] = np.nanquantile(
            matrix, [0.025, 0.975], axis=1
        ).T
    return result.drop(columns="n")
