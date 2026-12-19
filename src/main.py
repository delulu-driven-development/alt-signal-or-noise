"""Run with python src/main.py after warm-up. All data stay local."""

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import ahocorasick
import numpy as np
import pandas as pd
from pyfaidx import Fasta

root = Path(__file__).resolve().parents[1]
out = root / "results/main"
sites = pd.read_csv(root / "results/warmup/homopolymers.csv")
sites = pd.concat(
    [
        sites.assign(panel_set="primary"),
        pd.read_csv(root / "results/warmup/homopolymers_additional.csv").assign(
            panel_set="boundary"
        ),
    ],
    ignore_index=True,
)
sites = sites.merge(
    pd.read_table(root / "results/main_summary/flank_audit.tsv"),
    on=["chromosome", "start", "end"],
    how="left",
    validate="1:1",
)
if sites.hg19_matches9.isna().any():
    raise ValueError("Refresh hg19 flank audit")
sites["ambiguous9"] = sites.hg19_matches9 > 1
sites["near_edge_5bp"] = sites.in_primer
sites["rank"] = sites.index + 1
files = sorted((root / "data").glob("*/*.fastq"))
anchors = []
patterns = defaultdict(list)
with Fasta(str(root / "data/hg19.fasta")) as genome:
    for i, r in sites.iterrows():
        chrom = genome[r.chromosome]
        left = str(chrom[r.start - 9 : r.start]).upper()
        right = str(chrom[r.end : r.end + 9]).upper()
        assert str(chrom[r.start : r.end]).upper() == r.sequence
        anchors.append(left[-1])
        for d in (0, 1):

            def orient(s, d=d):
                return s.translate(str.maketrans("ACGT", "TGCA"))[::-1] if d else s

            a, b = (orient(right), orient(left)) if d else (left, right)
            patterns[a[-7:]].append((i, d, orient(r.nucleotide), a, b))
matcher = ahocorasick.Automaton()
for flank, options in patterns.items():
    matcher.add_word(flank, options)
matcher.make_automaton()


def count(path):
    counts = Counter()
    reads = 0
    with path.open(encoding="ascii") as stream:
        for header in stream:
            seq = stream.readline().rstrip()
            plus = stream.readline()
            quality = stream.readline().rstrip()
            if not (
                header.startswith("@")
                and plus.startswith("+")
                and seq
                and len(seq) == len(quality)
            ):
                raise ValueError((path, reads))
            reads += 1
            seen = set()
            for end, options in matcher.iter(seq):
                for i, direction, base, left, right in options:
                    j = end + 1
                    while j < len(seq) and seq[j] == base:
                        j += 1
                    if not seq.startswith(right[:7], j):
                        continue
                    # Direction codes 0/1 primary, 2/3 relaxed, 4/5 Q20.
                    for group in (2, 0, 4):
                        if group == 0 and (
                            end < 8
                            or seq[end - 8 : end + 1] != left
                            or not seq.startswith(right, j)
                        ):
                            break
                        if group == 4 and min(quality[end : j + 1]) < "5":
                            break
                        if (i, group) not in seen:
                            counts[i, direction + group, j - end - 1] += 1
                            seen.add((i, group))
    if not reads:
        raise ValueError(path)
    print(path.name, reads, flush=True)
    return reads, counts


def check_inputs(paths):
    import hashlib

    inventory = "\n".join(sorted(f.parent.name + "/" + f.name for f in paths))
    if (
        hashlib.sha256(inventory.encode()).hexdigest()
        != "ab577b274de59616bc5221033fbb031312f50e847046100fa7b6a6a1eef01d4e"
    ):
        raise ValueError("Expected complete 29 blood / 38 tumor input manifest")
    for f in paths:
        with f.open("rb") as stream:
            if stream.read(1) != b"@":
                raise ValueError("Missing FASTQ payload. Check Git LFS.")


def main():
    check_inputs(files)
    out.mkdir(exist_ok=True, parents=True)
    if (
        not files
        or len({f.stem for f in files}) != len(files)
        or {f.parent.name for f in files} != {"blood", "tumor"}
    ):
        raise ValueError("Expected distinct blood and tumor FASTQ names")
    with ProcessPoolExecutor(5) as pool:
        samples = list(pool.map(count, files))
    if sum(n for n, _ in samples) != 24936275:
        raise ValueError("Incomplete cohort read count")
    report(sites, files, samples, out)


def align_review(review):
    """Independent local haplotype competition on shortlisted sample/locus pairs."""
    import edlib

    paths = {p.stem: p for p in files}
    result = []
    with Fasta(str(root / "data/hg19.fasta")) as genome:
        for row in review.itertuples():
            chrom = genome[row.chrom]
            left = str(chrom[row.start - 12 : row.start]).upper()
            right = str(chrom[row.end : row.end + 12]).upper()
            templates = [
                left + row.base * l + right
                for l in range(max(row.length, row.observed_length) + 5)
            ]
            hits = Counter()
            ties = 0
            with paths[row.sample].open() as stream:
                for header in stream:
                    seq = next(stream).strip()
                    next(stream)
                    next(stream)
                    best = 3
                    winners = set()
                    for read in (seq, seq.translate(COMPLEMENT)[::-1]):
                        if left[:8] not in read and right[-8:] not in read:
                            continue
                        for length, template in enumerate(templates):
                            distance = edlib.align(
                                template, read, mode="HW", k=min(2, best)
                            )["editDistance"]
                            if distance < 0:
                                continue
                            if distance < best:
                                winners.clear()
                                best = distance
                            winners.add(length)
                    if len(winners) == 1:
                        hits[winners.pop()] += 1
                    elif winners:
                        ties += 1
            depth = sum(hits.values())
            alt = hits[row.observed_length]
            result.append((depth, alt, alt / depth if depth else np.nan, ties))
    return review.join(
        pd.DataFrame(
            result,
            index=review.index,
            columns=["aligned_depth", "aligned_alt", "aligned_vaf", "alignment_ties"],
        )
    )


COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reference_table():
    """Cache only public rows near the designed panel. Never upload sample data."""
    import gzip
    import urllib.request

    table = out / "common.tsv"
    if not table.exists():
        bins = set()
        for line in (
            (root / "data/OncoPanel_Hotspot_210_Designed.bed").read_text().splitlines()
        ):
            if line.startswith("chr"):
                chrom, a, b, *_ = line.split()
                bins.update((chrom, k) for k in range(int(a) // 100, int(b) // 100 + 1))
        url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/snp151Common.txt.gz"
        with (
            urllib.request.urlopen(url, timeout=120) as src,
            gzip.GzipFile(fileobj=src) as records,
            table.with_suffix(".tmp").open("wb") as dest,
        ):
            for line in records:
                _, chrom, pos, _ = line.split(b"\t", 3)
                if (chrom.decode(), int(pos) // 100) in bins:
                    dest.write(line)
        table.with_suffix(".tmp").replace(table)
    lookup = defaultdict(list)
    for line in table.read_text().splitlines():
        x = line.split("\t")
        if x[11] not in ("insertion", "deletion", "in-del") or x[17] != "1":
            continue
        for allele, freq in zip(
            x[22].strip(",").split(","), x[24].strip(",").split(",")
        ):
            if not freq:
                continue
            alt = allele.replace("-", "")
            if x[6] == "-":
                alt = alt.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            lookup[x[1]].append(
                (int(x[2]), int(x[3]), x[4], x[8].replace("-", ""), alt, float(freq))
            )
    matches = {}
    for r in sites.itertuples():
        for a, b, rs, ref, alt, af in lookup[r.chromosome]:
            if (
                r.start <= a <= b <= r.end
                and ref == r.nucleotide * (b - a)
                and alt == r.nucleotide * len(alt)
                and len(alt) != len(ref)
            ):
                matches[r.chromosome, r.start, len(alt) - len(ref)] = (rs, af)
    return matches


def normalize_alt(value):
    return "" if value == "-" else value


def peer_mask(blood, depth, j):
    peer = (blood == blood[j]) & (depth >= 30)
    peer[j] = False
    return peer


def primary_depth(c, i):
    return sum(n for (k, d, l), n in c.items() if k == i and d < 2)


def tissue_summary(df, keys):
    groups = df.groupby(keys).nonref_fraction
    return groups.count(), groups.median().where(groups.count() >= 10)


def validate(var, df, samples, keys):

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
    assert (df.flank7_depth >= df.depth).all() and (df.q20_depth <= df.depth).all()
    matches = reference_table()
    var["rsid"], var["population_af"] = zip(
        *(matches.get(k, ("", np.nan)) for k in zip(var.chrom, var.start, var.delta))
    )
    # Exact allele match only. Never transfer clinical labels across a multiallelic rsID.
    snapshot = pd.read_table(root / "results/main_summary/population_snapshot.tsv")
    parsed = snapshot.hp_id.str.extract(r"_(chr[^_]+)_(\d+)_")
    catalog = {(r.chromosome, r.start): r for r in sites.itertuples()}
    annotations = {}
    for i, row in snapshot.iterrows():
        chrom, start = parsed.iloc[i]
        locus = catalog.get((chrom, int(start)))
        if (
            locus is None
            or row.ref_allele != locus.sequence
            or normalize_alt(row.alt_allele)
            != locus.nucleotide * (locus.length + row.delta)
        ):
            continue
        annotations[chrom, int(start), row.delta] = (row.rsid, row.gnomad_af)
    var["snapshot_rsid"], var["gnomad_af"] = zip(
        *(
            annotations.get(k, ("", np.nan))
            for k in zip(var.chrom, var.start, var.delta)
        )
    )
    pop = pd.read_table(root / "results/main_summary/gnomad_counts.tsv")
    parts = pop.hp_id.str.split("_", expand=True)
    pop["chrom"] = parts[1]
    pop["start"] = parts[2].astype(int)
    pop["delta"] = pop.change.str[3:].astype(int) * np.where(
        pop.change.str.startswith("del"), -1, 1
    )
    pop["combined_af"] = pop.ac / pop.an
    cols = ["ac", "an", "combined_af", "variant_id"]
    extra = var[["chrom", "start", "delta"]].join(
        pop.set_index(["chrom", "start", "delta"])[cols],
        on=["chrom", "start", "delta"],
        validate="m:1",
    )
    var[cols] = extra[cols]
    var["af_conflict"] = (var.population_af - var.combined_af).abs() > 0.10
    # Include zero-support samples in per-allele cohort denominators.
    callable_df = df[df.depth >= 30]
    denominators = callable_df.groupby(keys).agg(
        eligible=("sample", "size"), total_depth=("depth", "sum")
    )
    summary = (
        var[var.depth >= 30]
        .groupby(keys + ["delta"])
        .agg(
            positive=("sample", "size"),
            alt_reads=("alt_count", "sum"),
            max_vaf=("vaf", "max"),
        )
    )
    frame = (
        var[keys + ["delta", "rsid", "population_af", "snapshot_rsid", "gnomad_af"]]
        .drop_duplicates()
        .join(denominators, on=keys)
        .join(summary, on=keys + ["delta"])
    )
    for col in ["eligible", "total_depth", "positive", "alt_reads"]:
        frame[col] = frame[col].fillna(0).astype(int)
    frame["prevalence"] = frame.positive / frame.eligible.replace(0, np.nan)
    frame["pooled_vaf"] = frame.alt_reads / frame.total_depth.replace(0, np.nan)
    frame = frame.merge(
        var[keys + ["delta", *cols, "af_conflict"]].drop_duplicates(),
        on=keys + ["delta"],
        validate="1:1",
    )
    return frame.sort_values(["chrom", "start", "delta"])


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


def report(sites, files, samples, out):
    tests = 0
    rows = []
    variants = []

    for i, r in sites.iterrows():
        ref = r.length
        loc = (r.chromosome, r.start, r.end, r.gene, r.nucleotide, ref)
        depth = np.array([primary_depth(c, i) for _, c in samples])
        blood = np.array([p.parent.name == "blood" for p in files])
        lengths = sorted(
            {l for _, c in samples for k, d, l in c if k == i and d < 2} | {ref}
        )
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
                stats = background(v, depth, peer)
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
    keys = ["chrom", "start", "end", "gene", "base", "length"]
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
    assert (df.reference_count + df.insertion + df.deletion == df.depth).all()
    for event in ["insertion", "deletion"]:
        df[event + "_fraction"] = df[event] / df.depth.where(df.depth > 0)
    alleles = validate(var, df, samples, keys)
    classify(var, tests)
    meta = sites.rename(columns={"chromosome": "chrom"}).set_index(["chrom", "start"])[
        ["panel_set", "near_edge_5bp", "hg19_matches9", "ambiguous9"]
    ]
    var = var.join(meta, on=["chrom", "start"])
    original = df.join(meta, on=["chrom", "start"])
    qc = (
        var.assign(
            outlier=(var.q_value < 0.01) & (var.vaf >= 0.03),
            candidate=var.classification.eq("somatic_candidate"),
            biased=var.direction_qc.eq("direction imbalance"),
        )
        .groupby(["sample", "tissue"])[["outlier", "candidate", "biased"]]
        .sum()
        .reset_index()
    )
    qc["eligible_sites"] = qc["sample"].map(
        df[df.depth >= 100].groupby("sample").size()
    )
    hits = var[(var.q_value < 0.01) & (var.vaf >= 0.03)].drop_duplicates(
        ["sample", "chrom", "start"]
    )
    qc["outlier_loci"] = (
        qc["sample"].map(hits.groupby("sample").size()).fillna(0).astype(int)
    )
    qc["outlier_rate"] = qc.outlier_loci / qc.eligible_sites.replace(0, np.nan)
    grouped = qc.groupby("tissue").outlier_rate
    qc["qc_flag"] = qc.outlier_rate > grouped.transform(
        lambda x: x.quantile(0.75) + 3 * (x.quantile(0.75) - x.quantile(0.25))
    )
    qc = qc.sort_values("outlier_rate", ascending=False)
    var = var.join(qc.set_index("sample").qc_flag, on="sample")

    # The same stable allele ID links the BED, classification and review.
    by_locus = (
        sites.rename(columns={"chromosome": "chrom"})
        .assign(anchor=anchors)
        .set_index(["chrom", "start"])
    )
    for frame in [alleles, var]:
        frame["allele_id"] = [
            f"HP{by_locus.at[(c, a), 'rank']}_{length + delta}"
            for c, a, length, delta in zip(
                frame.chrom, frame.start, frame.length, frame.delta
            )
        ]
    assert alleles.allele_id.is_unique
    counts = var.groupby(["allele_id", "classification"]).size().unstack(fill_value=0)
    alleles = alleles.join(counts, on="allele_id", validate="1:1")
    alleles["observations"] = counts.sum(axis=1).reindex(alleles.allele_id).values
    assert alleles.observations.sum() == len(var)
    alleles = alleles.join(
        by_locus[["amplicon_id", "anchor", "panel_set"]], on=["chrom", "start"]
    )
    alleles.to_csv(out / "alleles.tsv", sep="\t", index=False, na_rep="NA")
    original.to_csv(out / "samples.tsv", sep="\t", index=False)
    with open(out / "hotspots.bed", "w") as f:
        print('track name="HP" type=bedDetail', file=f)
        for r in alleles.itertuples():
            details = f"REF={r.base * r.length};OBS={r.base * (r.length + r.delta)};ANCHOR={r.anchor}"
            print(
                r.chrom,
                r.start,
                r.end,
                r.allele_id,
                details,
                r.amplicon_id,
                sep="\t",
                file=f,
            )
    df.loc[df.depth < 30, "nonref_fraction"] = np.nan
    cohort = df.groupby(keys).agg(
        callable_samples=("nonref_fraction", "count"),
        median_depth=("depth", "median"),
        median_nonref=("nonref_fraction", "median"),
        p90_nonref=("nonref_fraction", lambda x: x.quantile(0.9)),
    )
    for t in ["blood", "tumor"]:
        n, med = tissue_summary(df[df.tissue == t], keys)
        cohort[t + "_n"] = n
        cohort[t] = med
    cohort["primary_rank"] = cohort.median_nonref.where(
        (cohort.callable_samples >= 10)
        & cohort.index.isin(
            original[original.panel_set == "primary"].set_index(keys).index
        )
    ).rank(ascending=False, method="min")
    cohort["rank"] = cohort.median_nonref.where(cohort.callable_samples >= 10).rank(
        ascending=False, method="min"
    )
    for event in ["insertion", "deletion"]:
        cohort["median_" + event] = (
            df[df.depth >= 30].groupby(keys)[event + "_fraction"].median()
        )
    for name in ["flank7", "q20"]:
        valid = df[df[name + "_depth"] >= 30].groupby(keys)[name + "_nonref"]
        cohort[name + "_n"] = valid.count().reindex(cohort.index, fill_value=0)
        cohort[name + "_median"] = valid.median().where(valid.count() >= 10)
    # Robustness of ranking under depth changes and exclusion of flagged samples.
    for name, keep in [
        ("depth50", df.depth >= 50),
        ("without_flags", ~df["sample"].isin(qc.loc[qc.qc_flag, "sample"])),
    ]:
        subset = df[keep].groupby(keys).nonref_fraction
        cohort[name + "_n"] = subset.count().reindex(cohort.index, fill_value=0)
        cohort[name + "_median"] = subset.median().where(subset.count() >= 10)
    cohort["amplicon_id"] = (
        cohort.reset_index()[["chrom", "start"]]
        .join(by_locus.amplicon_id, on=["chrom", "start"])
        .amplicon_id.values
    )
    regions = cohort.sort_values("rank").reset_index().join(meta, on=["chrom", "start"])
    for direction in ("forward", "reverse"):
        depth_col = direction + "_depth"
        original[direction + "_fraction"] = 1 - original[direction + "_ref"] / original[
            depth_col
        ].replace(0, np.nan)
        agg = original.groupby(keys).agg(
            **{
                depth_col: (depth_col, "sum"),
                direction + "_median": (direction + "_fraction", "median"),
            }
        )
        regions = regions.join(agg, on=keys)
    regions["forward_share"] = regions.forward_depth / (
        regions.forward_depth + regions.reverse_depth
    )
    regions["strand_gap"] = (regions.forward_median - regions.reverse_median).abs()
    regions["direction_warning"] = (
        (regions.strand_gap > 0.20)
        | (regions.forward_share < 0.10)
        | (regions.forward_share > 0.90)
    )
    panel = pd.read_table(
        root / "data/OncoPanel_Hotspot_210_Designed.bed",
        skiprows=1,
        header=None,
        usecols=[0, 1, 2, 3],
        names=["chrom", "start", "end", "amplicon_id"],
    )
    rows = []
    for a in panel.itertuples():
        selected = regions[
            (regions.chrom == a.chrom)
            & (regions.start < a.end)
            & (regions.end > a.start)
        ]
        scores = selected.loc[selected["rank"].notna(), "median_nonref"]
        rows.append(
            (
                a.amplicon_id,
                a.chrom,
                a.start,
                a.end,
                len(selected),
                len(scores),
                scores.median(),
                scores.max(),
            )
        )
    amps = pd.DataFrame(
        rows,
        columns=[
            "amplicon_id",
            "chrom",
            "start",
            "end",
            "overlaps",
            "ranked",
            "median_instability",
            "worst_locus",
        ],
    ).sort_values("worst_locus", ascending=False)
    amps.to_csv(out / "amplicons.tsv", sep="\t", index=False, na_rep="NA")
    review = var[var.classification.str.endswith("_candidate")]
    print(var.classification.value_counts(), qc.head(3), flush=True)
    for name, frame in [("regions", regions), ("variants", var), ("qc", qc)]:
        frame.to_csv(out / (name + ".tsv"), sep="\t", index=False)
    review = align_review(review)
    review["quality_check"] = np.select(
        [review.q20_depth < 30, review.q20_vaf == 0],
        ["insufficient Q20 depth", "no Q20 support"],
        default="Q20 support",
    )
    review["interpretation"] = np.select(
        [
            review.quality_check.eq("no Q20 support"),
            review.qc_flag,
            review.classification.eq("germline_het_candidate"),
        ],
        [
            "quality-sensitive, verify independently",
            "sample QC warning, verify independently",
            "heterozygous pattern, unconfirmed",
        ],
        default="unconfirmed tumor candidate",
    )
    review.to_csv(out / "review.tsv", sep="\t", index=False)
    best = regions.iloc[0]
    notes = [
        (
            "Screen only",
            "BH q < 0.01 does not guarantee 1% FDR. Audit null simulation flagged 18 of 140 blocks. No confirmed somatic mutations.",
        ),
        (
            "Shared reads",
            "Two PIK3CA deletions co-occur on 20 of 1,176 jointly measurable reads. Treat them as dependent observations. MET loses all Q20 support.",
        ),
        (
            "Mapping",
            "ambiguous9 flags multiple possible hg19 matches with variable repeat length. Counts are panel measurements without genome-wide alignment.",
        ),
        (
            "AF warning",
            "UCSC and combined gnomAD differ by >10 percentage points for flagged alleles. Do not interpret these frequencies in isolation.",
        ),
        (
            "Coverage",
            f"{len(files)} samples, {sum(n for n, _ in samples):,} reads, {len(sites)} runs including 18 boundary overlaps. {regions['rank'].count()} regions ranked.",
        ),
        (
            "Main finding",
            f"{best.gene} {best.base}{best.length} has the highest median nonreference fraction ({best.median_nonref:.2%}). Blood {best.blood:.2%}, tumor {best.tumor:.2%}.",
        ),
        (
            "Interpretation",
            "Shared signals may mix technical errors and common alleles. ERBB4 A14 has a common deletion (rs67894136).",
        ),
        (
            "Review",
            f"{sum(var.classification == 'germline_het_candidate')} possible heterozygotes. {sum(var.classification == 'uncertain_tumor_signal')} tumor signals failed direction checks. No matched normals established.",
        ),
        (
            "Regions",
            "hg19 BED coordinates. Rank by median nonreference fraction at depth ≥30 across ≥10 samples. Blank rank means insufficient coverage.",
        ),
        (
            "Samples",
            "Depth counts reads with two exact 9-base flanks and a pure repeat between them. Missing fractions mean zero depth.",
        ),
        (
            "Variants",
            "One row per observed alternate length per sample. Absent lengths have zero support. VAF = alternate reads / depth. Wilson 95% intervals assume independent reads.",
        ),
        (
            "Background",
            "Leave-one-out beta-binomial by tissue, ≥10 peers. Test depth ≥100, ≥5 alternate reads, BH q<0.01. Unobserved counts included for cohort-observed lengths.",
        ),
        (
            "Germline",
            "Outlier VAF 30–70% with peer background <10%. A tumor-only observation cannot establish inheritance.",
        ),
        (
            "Somatic",
            "Tumor excess ≥3 percentage points, VAF <30%, both directions, no common allele or blood carrier ≥20%. Check SampleQC for outlier burden.",
        ),
        (
            "Limits",
            "Noise means compatible with background. Thresholds are exploratory. Flank changes, partial reads and interrupted repeats are excluded. Blank AF means no exact match in the public subset.",
        ),
    ]
    notes.extend(
        [
            (
                "Alleles",
                "Each observed length change includes all eligible samples in the denominator, even those without support. Pooled VAF weights samples by depth.",
            ),
            (
                "Sensitivity",
                "flank7 allows shorter exact flanks. Q20 requires quality ≥20 across the repeat and adjacent bases. Both use the same FASTQ and are sensitivity checks.",
            ),
            (
                "Direction",
                "Two-sided Fisher exact test compares alternate and other reads by orientation for shortlisted variants. P-values are descriptive and unadjusted.",
            ),
            (
                "Population",
                f"{alleles.rsid.ne('').sum()} length changes match UCSC hg19 snp151Common. AF describes population alleles, not within-sample read fractions.",
            ),
            (
                "Source",
                "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/snp151Common.txt.gz",
            ),
        ]
    )
    notes.append(
        (
            "Alignment",
            "Review compares repeat lengths with 12-base flanks using edlib HW, one exact outer 8-mer and ≤2 edits. Equal best lengths are excluded. Local checks share the original reads.",
        )
    )
    for r in review[review.classification == "germline_het_candidate"].itertuples():
        notes.append(
            (
                r.gene,
                f"{r.tissue} {r.base}{r.length} to {r.base}{r.observed_length}. Primary VAF {r.vaf:.2%}, local alignment {r.aligned_vaf:.2%}. Compatible with heterozygosity.",
            )
        )
    notes.append(
        (
            "Candidate status",
            f"{sum(var.classification == 'somatic_candidate')} tumor candidates. Neither q-values nor read realignment establish somatic origin. Check matched normals and independent material.",
        )
    )
    for sample in qc[qc.qc_flag].itertuples():
        notes.append(
            (
                "Sample QC",
                f"{sample.sample} has {sample.outlier} outliers including {sample.biased} directional imbalances. Outlier burden per eligible site exceeds the tissue upper quartile plus 3 IQR.",
            )
        )
    notes.append(
        (
            "Direction QC",
            "Direction warning flags a median gap >20 percentage points or pooled orientation share outside 10–90%. Direction medians exclude samples with zero reads on that strand.",
        )
    )
    for r in regions[
        (regions.chrom == "chr3") & (regions.start == 178928155)
    ].itertuples():
        notes.append(
            (
                "PIK3CA edge",
                f"At {r.start}, median nonreference fractions differ by orientation ({r.forward_median:.1%} vs {r.reverse_median:.1%}). Forward share {r.forward_share:.1%}. The pooled estimate depends on read selection.",
            )
        )
    for r in review[review.quality_check == "no Q20 support"].itertuples():
        notes.append(
            (
                "Quality warning",
                f"{r.gene} {r.chrom} {r.start} has no alternate support among {r.q20_depth} Q20 reads. Treat as quality-sensitive. Q20 selection may also bias length estimates.",
            )
        )
    regions["locus"] = (
        regions.gene
        + " "
        + regions.base
        + regions.length.astype(str)
        + " @ "
        + regions.start.astype(str)
    )
    notes.extend(
        [
            (
                "Amplicons",
                "All designed intervals. Worst locus is the largest ranked median among overlapping runs. Overlapping amplicons can share a locus.",
            ),
            (
                "Sensitivity",
                "depth50 raises the ranking depth to 50. without_flags excludes QC-flagged samples. Each median still requires at least ten eligible samples.",
            ),
            (
                "Allele matching",
                "UCSC population_af and the Dmytro snapshot gnomad_af are separate sources. Missing AF is unknown. rsIDs do not transfer clinical interpretations.",
            ),
            (
                "Classification",
                "Counts per allele include every observed sample call. Low depth and unresolved signals are explicitly withheld. Review is a shortlist for follow-up only.",
            ),
        ]
    )
    import xlsxwriter

    with xlsxwriter.Workbook(out / "Main.xlsx", {"constant_memory": True}) as book:
        header = book.add_format(
            {"bold": True, "bg_color": "#124559", "font_color": "white"}
        )
        pct = book.add_format({"num_format": "0.00%"})
        wrap = book.add_format({"text_wrap": True, "valign": "vcenter"})
        for name, frame in [
            (
                "Summary",
                pd.DataFrame(notes, columns=["ALT panel", "Homopolymer analysis"]),
            ),
            ("Regions", regions),
            ("Amplicons", amps),
            ("Review", review),
            ("SampleQC", qc),
            ("Alleles", alleles),
            ("Variants", var),
            ("Samples", original),
        ]:
            sheet = book.add_worksheet(name)
            sheet.freeze_panes(1, 1)
            if name == "Regions":
                j = frame.columns.get_loc("median_nonref")
                sheet.conditional_format(
                    1, j, len(frame), j, {"type": "data_bar", "bar_color": "#73CEC0"}
                )
            if name == "Summary":
                chart = book.add_chart({"type": "bar"})
                for field, color in [("blood", "#21867A"), ("tumor", "#DE7849")]:
                    j = regions.columns.get_loc(field)
                    k = regions.columns.get_loc("locus")
                    chart.add_series(
                        {
                            "name": field,
                            "categories": ["Regions", 1, k, 10, k],
                            "values": ["Regions", 1, j, 10, j],
                            "fill": {"color": color},
                        }
                    )
                chart.set_title(
                    {"name": "Top 10 regions by median nonreference fraction"}
                )
                chart.set_x_axis({"num_format": "0%", "min": 0, "max": 1})
                chart.set_y_axis({"reverse": True})
                chart.set_size({"width": 710, "height": 440})
                sheet.insert_chart("D2", chart)
            sheet.write_row(0, 0, list(frame.columns), header)
            sheet.set_row(0, 24)
            for j, col in enumerate(frame):
                fmt = (
                    pct
                    if col
                    in [
                        "aligned_vaf",
                        "q20_median",
                        "flank7_median",
                        "population_af",
                        "prevalence",
                        "pooled_vaf",
                        "max_vaf",
                        "q20_vaf",
                        "flank7_vaf",
                        "flank7_nonref",
                        "q20_nonref",
                        "median_nonref",
                        "p90_nonref",
                        "blood",
                        "tumor",
                        "median_insertion",
                        "median_deletion",
                        "vaf",
                        "blood_median",
                        "bg_rate",
                        "forward_fraction",
                        "reverse_fraction",
                        "forward_median",
                        "reverse_median",
                        "forward_share",
                        "strand_gap",
                        "outlier_rate",
                        "low95",
                        "high95",
                        "nonref_fraction",
                        "insertion_fraction",
                        "deletion_fraction",
                    ]
                    else None
                )
                sheet.set_column(
                    j,
                    j,
                    (
                        [22, 100][j]
                        if name == "Summary"
                        else max(
                            len(col) + 5,
                            34
                            if col
                            in (
                                "sample",
                                "classification",
                                "reason",
                                "locus",
                            )
                            else 13,
                        )
                    ),
                    wrap if name == "Summary" else fmt,
                )
            for k, row in enumerate(frame.itertuples(index=False, name=None), 1):
                if name == "Summary":
                    sheet.set_row(k, 44)
                sheet.write_row(k, 0, [None if pd.isna(x) else x for x in row])
            if name != "Summary":
                sheet.autofilter(0, 0, len(frame), len(frame.columns) - 1)


def compare():
    """Compare fixed published branch snapshots without switching branches."""
    import subprocess
    from io import BytesIO

    target = out / "comparison"
    target.mkdir(exist_ok=True)
    region_keys = ["chrom", "start", "end"]

    def candidates(x, name):
        x["sample"] = x["sample"].str.replace(
            r"^IonXpress_\d+-|_HS_v2$", "", regex=True
        )
        assert not x.duplicated(["sample", "chrom", "start", "change"]).any()
        return x.set_index(["sample", "chrom", "start", "change"])[
            ["gene", "class", "depth", "vaf"]
        ].add_prefix(name + "_")

    regions = pd.read_csv(out / "regions.tsv", sep="\t").set_index(region_keys)
    v = pd.read_csv(out / "variants.tsv", sep="\t", low_memory=False)
    v["change"] = v.delta.map(lambda d: ("del" if d < 0 else "ins") + str(abs(d)))
    variants = candidates(v.rename(columns={"classification": "class"}), "local")

    def matrix(x):
        tumor = x.loc[(x.tissue == "tumor") & (x.depth >= 30)].copy()
        tumor["sample"] = tumor["sample"].str.replace(
            r"^IonXpress_\d+-", "", regex=True
        )
        return tumor.pivot(
            index="sample", columns=region_keys, values="nonref_fraction"
        ).sort_index()

    matrices = {"local": matrix(pd.read_table(out / "samples.tsv"))}
    for name, commit, folder in [
        ("team", "d850eb84be305389d8b1395b5c714556de220017", "tables"),
        ("dmytro", "2f6ff0097cd95b65b2b988707198292414240229", "main"),
    ]:

        def read(table, commit=commit, folder=folder):
            raw = subprocess.check_output(
                ["git", "show", f"{commit}:results/{folder}/{table}.tsv"], cwd=root
            )
            return pd.read_csv(BytesIO(raw), sep="\t", low_memory=False)

        a = read("cohort_ranking")
        metrics = read("hp_metrics").merge(
            a[["hp_id", *region_keys]], on="hp_id", validate="m:1"
        )
        metrics["nonref_fraction"] = 1 - metrics.n_0 / metrics.depth.replace(0, np.nan)
        matrices[name] = matrix(metrics.rename(columns={"group": "tissue"}))
        cols = ["rank", "median_indel_frac", "n_samples"]
        regions = regions.join(
            a.set_index(region_keys)[cols].add_prefix(name + "_"), validate="1:1"
        )
        x = (
            read("variants_classified")
            .drop(columns=["chrom"], errors="ignore")
            .merge(a[["hp_id", "chrom", "start"]], on="hp_id", validate="m:1")
        )
        if name == "dmytro":
            pooled = x.change.isin(["del2", "ins2"])
            x.loc[pooled, "change"] = x.loc[pooled, "change"] + "plus"
        variants = variants.join(candidates(x, name), how="outer")
    # Choose the sample by the pre-existing local outlier metric, not by cross-method agreement.
    qc = pd.read_table(out / "qc.tsv")
    sample = (
        qc[qc.tissue == "tumor"]
        .nlargest(1, "outlier_rate")["sample"]
        .iloc[0]
        .split("-", 1)[-1]
    )
    shared = matrices["local"].dropna(axis=1).columns
    for mat in matrices.values():
        if not mat.index.equals(matrices["local"].index):
            raise ValueError("Tumor sample sets differ")
        shared = shared.intersection(mat.dropna(axis=1).columns)
    if not len(shared):
        raise ValueError("No common tumor loci")
    summary = []
    for name, mat in matrices.items():
        means = mat[shared].mean(axis=1)
        summary.append(
            (
                name,
                len(shared),
                len(means),
                means[sample],
                means.median(),
                means.rank(ascending=False, method="min")[sample],
            )
        )
    pd.DataFrame(
        summary,
        columns=[
            "method",
            "common_loci",
            "tumors",
            "flagged_mean",
            "median_of_means",
            "rank",
        ],
    ).to_csv(target / "burden_check.tsv", sep="\t", index=False)
    regions.to_csv(target / "regions.tsv", sep="\t")
    selected = (
        variants.filter(regex="_class$")
        .isin(
            ["somatic", "somatic_candidate", "germline_het", "germline_het_candidate"]
        )
        .any(axis=1)
    )
    selected_calls = variants[selected].copy()
    classes = selected_calls.filter(regex="_class$").replace(
        {"somatic_candidate": "somatic", "germline_het_candidate": "germline_het"}
    )
    selected_calls["somatic_votes"] = classes.eq("somatic").sum(axis=1)
    selected_calls["heterozygous_votes"] = classes.eq("germline_het").sum(axis=1)
    selected_calls.to_csv(target / "candidates.tsv", sep="\t")
    selected_calls.groupby(["somatic_votes", "heterozygous_votes"]).size().reset_index(
        name="observations"
    ).to_csv(target / "agreement.tsv", sep="\t", index=False)
    common = regions[["rank", "team_rank", "dmytro_rank"]].dropna()
    print(len(common), common.corr(method="spearman"))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--compare",
        action="store_true",
        help="Compare existing local outputs to pinned Git snapshots",
    )
    if parser.parse_args().compare:
        compare()
    else:
        main()
