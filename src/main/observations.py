"""Build per-sample measurements and alternate-length observations."""

from collections import Counter

import numpy as np
import pandas as pd

from src.main.screening import background, peer_mask

keys = ["chrom", "start", "end", "gene", "base", "length"]


def observations(sites, files, samples):
    tests = 0
    rows = []
    variants = []

    # Index primary counts once instead of rescanning the full panel per locus.
    depths = np.zeros((len(sites), len(samples)), dtype=np.int64)
    observed = [set() for _ in range(len(sites))]
    for j, (_, counts) in enumerate(samples):
        for (i, direction, length), value in counts.items():
            if direction < 2:
                depths[i, j] += value
                observed[i].add(length)
    for i, r in sites.iterrows():
        ref = r.length
        loc = (r.chromosome, r.start, r.end, r.gene, r.nucleotide, ref)
        depth = depths[i]
        blood = np.array([p.parent.name == "blood" for p in files])
        lengths = sorted(observed[i] | {ref})
        forward_depth = sum(np.array([c[i, 0, l] for _, c in samples]) for l in lengths)
        for l in lengths:
            fwd, rev = [np.array([c[i, d, l] for _, c in samples]) for d in (0, 1)]
            v = (fwd + rev) / np.maximum(depth, 1)
            if l != ref:
                tests += int((depth >= 100).sum())
            for j, p in enumerate(files):
                if l == ref:
                    rows.append(
                        (
                            *loc,
                            p.stem,
                            p.parent.name,
                            samples[j][0],
                            depth[j],
                            fwd[j] + rev[j],
                            1 - v[j] if depth[j] else np.nan,
                            forward_depth[j],
                            depth[j] - forward_depth[j],
                            fwd[j],
                            rev[j],
                        )
                    )
                    continue
                n = fwd[j] + rev[j]
                if not n:
                    continue
                mask = blood & (depth >= 30)
                mask[j] = False
                bg = v[mask]
                baseline = np.median(bg) if len(bg) else np.nan
                recurrent = sum(bg >= 0.2)
                peer = peer_mask(blood, depth, j)
                stats = background(v, depth, peer, with_depth=True)
                fd = forward_depth[j]
                rd = depth[j] - fd
                variants.append(
                    (
                        *loc,
                        p.stem,
                        p.parent.name,
                        l,
                        l - ref,
                        depth[j],
                        fwd[j],
                        rev[j],
                        v[j],
                        len(bg),
                        baseline,
                        recurrent,
                        *stats,
                        fd,
                        rd,
                    )
                )
    df = pd.DataFrame(
        rows,
        columns=keys
        + [
            "sample",
            "tissue",
            "reads",
            "depth",
            "reference_count",
            "nonref_fraction",
            "forward_depth",
            "reverse_depth",
            "forward_ref",
            "reverse_ref",
        ],
    )
    var = pd.DataFrame(
        variants,
        columns=keys
        + [
            "sample",
            "tissue",
            "observed_length",
            "delta",
            "depth",
            "forward",
            "reverse",
            "vaf",
            "controls",
            "blood_median",
            "controls_ge20pct",
            "bg_n",
            "bg_rate",
            "rho",
            "bg_inv_depth",
            "forward_depth",
            "reverse_depth",
        ],
    )
    var["alt_count"] = var.forward + var.reverse
    var["event"] = np.where(var.delta > 0, "insertion", "deletion")
    # Wilson interval for a read fraction, not a patient-level probability.
    z = 1.96
    p = var.vaf
    n = var.depth
    mid = p + z * z / (2 * n)
    margin = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    var["low95"] = (mid - margin) / (1 + z * z / n)
    var["high95"] = (mid + margin) / (1 + z * z / n)
    idx = keys + ["sample"]
    events = var.groupby(idx + ["event"]).alt_count.sum().unstack(fill_value=0)
    df = df.join(events, on=idx).fillna({"insertion": 0, "deletion": 0})
    if not ((df.reference_count + df.insertion + df.deletion == df.depth).all()):
        raise ValueError(
            "Invariant failed: (df.reference_count + df.insertion + df.deletion == df.depth).all()"
        )
    for event in ["insertion", "deletion"]:
        df[event + "_fraction"] = df[event] / df.depth.where(df.depth > 0)

    add_sensitivity_counts(df, var, sites, files, samples)
    return df, var, tests


def add_sensitivity_counts(df, var, sites, files, samples):
    # Compare independent denominators for the sensitivity filters.
    for group, name in [(2, "flank7"), (4, "q20")]:
        totals = Counter()
        alleles = Counter()
        for path, (_, c) in zip(files, samples):
            for (i, d, l), value in c.items():
                if d in (group, group + 1):
                    k = (path.stem, i)
                    totals[k] += value
                    alleles[k, l] += value
        indices = {(r.chromosome, r.start): i for i, r in sites.iterrows()}
        for frame in (df, var):
            ids = [
                (s, indices[ch, a])
                for s, ch, a in zip(frame["sample"], frame.chrom, frame.start)
            ]
            frame[name + "_depth"] = [totals[k] for k in ids]
            lengths = frame.length if frame is df else frame.observed_length
            values = np.array([alleles[k, l] for k, l in zip(ids, lengths)])
            frac = values / frame[name + "_depth"].replace(0, np.nan)
            if frame is df:
                frame[name + "_nonref"] = 1 - frac
            else:
                frame[name + "_vaf"] = frac
    if not ((df.flank7_depth >= df.depth).all() and (df.q20_depth <= df.depth).all()):
        raise ValueError(
            "Invariant failed: (df.flank7_depth >= df.depth).all() and (df.q20_depth <= df.depth).all()"
        )
