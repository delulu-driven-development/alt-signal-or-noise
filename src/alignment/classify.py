"""F7 · Classification of homopolymer length changes: noise / germline_het / germline_hom / somatic.

    python -m src.alignment.classify

Unit of analysis: (sample, homopolymer, length shift), shift ∈ {-2, -1, +1, +2} (±2 = "by 2 or more").

1. The noise background for each position and shift is estimated across the cohort separately for tumor
   and blood (these are different runs: median noise in blood is ~1.9 times higher, and at some positions
   the profile differs), and separately for all reads, the forward and the reverse strand. The background
   uses samples with VAF < bg_max_vaf, without outliers (> median + k·MAD). Between-sample spread exceeds
   binomial, so the background is a beta-binomial distribution (method-of-moments parameters).
   If the position's median VAF ≥ noisy_position_vaf (noise itself ~0.1–0.5, as in T8), the background is
   the whole cohort without outliers: otherwise the bg_max_vaf cutoff underestimates the noise spread.
   Likewise, if fewer than bg_min_samples samples have VAF < bg_max_vaf (the shift is in almost all of them),
   the position is "systematic". With background ≥ max_bg_rate, calls are unreliable -> uncertain.
2. p-value is the probability of observing this many alt reads under background noise; q-value is BH over
   all tests.
3. A true variant must be significant on each strand separately (against that strand's background).
   Strand bias → noise if, at sufficient depth, one strand is not significant. If both are significant
   but the strand VAFs differ by more than 1/sb_min_ratio times (Fisher) → uncertain.
4. A true signal is split by VAF:
   ≥ germline_hom_min → germline_hom; within germline_het → germline_het;
   tumor with VAF ≥ somatic_min_vaf outside the germline ranges → somatic;
   the rest → uncertain (blood with atypical VAF: mosaicism/CHIP; tumor 0.70–0.85: possible LOH).
   gnomAD frequencies (popfreq.py) are an additional argument: a tumor "somatic" variant with
   gnomAD AF ≥ common_pop_freq is treated as a polymorphism -> uncertain.
   ALT did not confirm tumor/blood pairing; if a pairs_file appears, germline vs somatic is decided by
   the presence of the variant in the matching blood sample.

Output: results/alignment/variants_classified.tsv (+ variant_summary.tsv).
"""

import numpy as np
import pandas as pd
from pysam import FastaFile
from scipy.stats import betabinom, false_discovery_control, fisher_exact

from src.shared.common import (
    ALT_BINS,
    BIN_DELTA,
    data_path,
    load_catalog,
    load_config,
    out_dir,
    rel,
    write_tsv,
)

STRAND_ALPHA = 0.05


def fit_betabinom(alt: np.ndarray, depth: np.ndarray) -> tuple[float, float]:
    """Mean fraction p and overdispersion rho by the method of moments."""
    p = (alt.sum() + 0.5) / (depth.sum() + 1.0)
    if len(alt) < 3:
        return p, 1e-6
    f = alt / depth
    inv_n = np.mean(1.0 / depth)
    binom_var = p * (1 - p) * inv_n
    rho = (np.var(f, ddof=1) - binom_var) / (p * (1 - p) * (1 - inv_n))
    return p, float(np.clip(rho, 1e-6, 0.5))


def bb_sf(alt, depth, p, rho):
    """P(X >= alt) under the beta-binomial background."""
    s = 1.0 / rho - 1.0
    a, b = p * s, (1 - p) * s
    return betabinom.sf(np.asarray(alt) - 1, np.asarray(depth), a, b)


def background(df: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """Background for each (bg_group, hp_id, bin): p and rho for all reads and for each strand."""
    c = cfg["classify"]
    rows = []
    for (grp, hp, b), g in df[df.depth >= c["min_depth"]].groupby(["bg_group", "hp_id", "bin"]):
        vaf = g.vaf.to_numpy()
        noisy = np.median(vaf) >= c["noisy_position_vaf"]
        sel = np.ones_like(vaf, dtype=bool) if noisy else vaf < c["bg_max_vaf"]
        systematic = sel.sum() < c["bg_min_samples"]
        if systematic:
            sel = np.ones_like(vaf, dtype=bool)
        med = np.median(vaf[sel])
        mad = 1.4826 * np.median(np.abs(vaf[sel] - med))
        sel &= vaf <= med + c["bg_mad_k"] * max(mad, 0.005)
        bg = g[sel]
        rec = {"bg_group": grp, "hp_id": hp, "bin": b, "bg_n": int(sel.sum()), "systematic": systematic, "noisy_position": noisy,
               "bg_median_vaf": med, "carriers_frac": float((vaf >= c["bg_max_vaf"]).mean())}
        for suf, a_col, d_col in (("", "alt", "depth"), ("_fwd", "alt_fwd", "depth_fwd"), ("_rev", "alt_rev", "depth_rev")):
            ok = bg[d_col] > 0
            rec[f"bg_p{suf}"], rec[f"bg_rho{suf}"] = fit_betabinom(bg.loc[ok, a_col].to_numpy(), bg.loc[ok, d_col].to_numpy())
        rows.append(rec)
    return pd.DataFrame(rows)


def long_format(m: pd.DataFrame) -> pd.DataFrame:
    parts = []
    for b in ALT_BINS:
        x = m[["sample", "group", "hp_id", "depth", "depth_fwd", "depth_rev", "n_0_fwd", "n_0_rev"]].copy()
        x["bin"] = b
        x["alt"] = m[f"n_{b}"]
        x["alt_fwd"] = m[f"n_{b}_fwd"]
        x["alt_rev"] = m[f"n_{b}_rev"]
        parts.append(x)
    df = pd.concat(parts, ignore_index=True)
    d = df.depth.replace(0, np.nan)
    df["vaf"] = df.alt / d
    df["vaf_fwd"] = df.alt_fwd / df.depth_fwd.replace(0, np.nan)
    df["vaf_rev"] = df.alt_rev / df.depth_rev.replace(0, np.nan)
    return df


def classify_row(r, c: dict, paired_blood: dict) -> tuple[str, str]:
    het_lo, het_hi = c["germline_het"]
    hom = c["germline_hom_min"]
    if r.depth < c["min_depth"]:
        return "low_depth", f"depth {r.depth} < {c['min_depth']}"
    bg_txt = f"position background {r.bg_p:.3f}{' (noisy position)' if r.noisy_position else ''}"
    if r.alt < c["min_alt_reads"] or not (r.q_value < c["alpha"]):
        return "noise", f"VAF {r.vaf:.3f} within noise ({bg_txt}, q={r.q_value:.2g})"
    if r.strand_bias:
        return "noise", (f"strand bias: VAF fwd {r.vaf_fwd:.3f} / rev {r.vaf_rev:.3f}, "
                         f"not confirmed on both strands ({bg_txt})")
    if r.strand_imbalance:
        return "uncertain", (f"significant on both strands, but VAF fwd {r.vaf_fwd:.3f} / rev {r.vaf_rev:.3f} "
                             f"differ > {1 / c['sb_min_ratio']:.0f}× ({bg_txt})")
    if r.bg_p >= c["max_bg_rate"]:
        return "uncertain", f"VAF {r.vaf:.3f} above background, but position background {r.bg_p:.2f} ≥ {c['max_bg_rate']}: unreliable call"
    if not r.both_strands:
        return "uncertain", f"VAF {r.vaf:.3f} significant, but too few reads on one strand"

    pair = paired_blood.get((r.sample, r.hp_id, r.bin))
    if r.group == "tumor" and pair is not None:
        if pair["depth"] < max(100,c["min_depth"]) or pair["alt"] != 0:
            return "uncertain", "Insufficient normal depth or shared support"
        return "somatic", "Tumor signal with no alternate reads in confirmed normal"

    if r.group == "tumor" and r.vaf >= het_lo:
        return "uncertain", "High tumor VAF without informative matched normal"

    carriers = f"; carriers in cohort blood: {r.n_carriers_blood}"
    if pd.notna(r.pop_freq):
        carriers += f"; gnomAD AF {r.pop_freq:.2g} ({r.rsids})"
    elif isinstance(r.rsids, str):
        carriers += f"; known in dbSNP ({r.rsids}), no gnomAD frequency"
    if r.vaf >= hom:
        return "germline_hom", f"VAF {r.vaf:.2f} ≈ 100% on both strands (q={r.q_value:.2g}){carriers}"
    if het_lo <= r.vaf <= het_hi:
        return "germline_het", f"VAF {r.vaf:.2f} ≈ 50% on both strands (q={r.q_value:.2g}){carriers}"
    if r.group == "tumor":
        if pd.notna(r.pop_freq) and r.pop_freq >= c["common_pop_freq"]:
            return "uncertain", f"VAF {r.vaf:.3f} outside germline ranges, but a common polymorphism{carriers}"
        if r.vaf >= c["somatic_min_vaf"] and r.vaf < het_lo:
            return "somatic", (f"VAF {r.vaf:.3f} above background {r.bg_p:.3f} (q={r.q_value:.2g}) on both strands, "
                               f"outside germline ranges{carriers}")
        if r.vaf < c["somatic_min_vaf"]:
            return "uncertain", f"significant, but VAF {r.vaf:.3f} < {c['somatic_min_vaf']}"
        return "uncertain", f"VAF {r.vaf:.2f} between het and hom: germline with LOH or clonal somatic{carriers}"
    return "uncertain", f"blood: significant VAF {r.vaf:.3f} outside germline ranges (mosaicism/CHIP or noise)"


def population_annotation(main_dir) -> pd.DataFrame:
    """For (homopolymer, shift): gnomAD r2.1 frequency (exomes+genomes), rsID and ClinVar from popfreq.py."""
    path = main_dir / "hp_population_variants.tsv"
    cols = ["hp_id", "bin", "pop_freq", "rsids", "clinical_significance"]
    if not path.exists():
        return pd.DataFrame(columns=cols)
    pv = pd.read_csv(path, sep="\t")
    gn = pv[pv.source == "gnomAD_r2.1"].groupby(["hp_id", "bin"]).af.max().rename("pop_freq")
    db = pv[pv.source == "dbSNP"].groupby(["hp_id", "bin"])
    rs = db.variant_id.apply(lambda x: ",".join(sorted(set(x)))).rename("rsids")
    clin = db.clinical_significance.apply(
        lambda x: ",".join(sorted({c for v in x for c in str(v).split(",") if c not in (".", "nan")})) or "."
    ).rename("clinical_significance")
    return pd.concat([gn, rs, clin], axis=1).reset_index()


def load_pairs(cfg: dict) -> dict:
    path = cfg["classify"].get("pairs_file")
    if not path:
        return {}
    pairs = pd.read_csv(rel(path), sep="\t", names=["tumor", "blood"], comment="#")
    return dict(zip(pairs.tumor, pairs.blood))


def main() -> None:
    cfg = load_config()
    c = cfg["classify"]
    main_dir = out_dir(cfg, "main_dir")
    cat = load_catalog(cfg)
    m = pd.read_csv(main_dir / "hp_metrics.tsv", sep="\t")
    df = long_format(m)
    df["bg_group"] = df.group if c.get("background_by_group", True) else "all"

    bg = background(df, cfg)
    df = df.merge(bg, on=["bg_group", "hp_id", "bin"], how="left")
    tested = df.depth >= c["min_depth"]

    df["p_value"] = np.nan
    t = df[tested]
    df.loc[tested, "p_value"] = bb_sf(t.alt, t.depth, t.bg_p, t.bg_rho)
    df.loc[tested, "q_value"] = false_discovery_control(df.loc[tested, "p_value"].clip(0, 1), method="bh")
    for s in ("fwd", "rev"):
        ok = tested & (df[f"depth_{s}"] > 0)
        t = df[ok]
        df.loc[ok, f"p_{s}"] = bb_sf(t[f"alt_{s}"], t[f"depth_{s}"], t[f"bg_p_{s}"], t[f"bg_rho_{s}"])

    sd = c["strand_min_depth"]
    fwd_ok, rev_ok = df.depth_fwd >= sd, df.depth_rev >= sd
    fwd_sig, rev_sig = df.p_fwd < STRAND_ALPHA, df.p_rev < STRAND_ALPHA
    cand = tested & (df.alt >= c["min_alt_reads"]) & (df.q_value < c["alpha"])
    df["strand_fisher_p"] = np.nan
    df.loc[cand, "strand_fisher_p"] = [
        fisher_exact([[r.alt_fwd, r.depth_fwd - r.alt_fwd], [r.alt_rev, r.depth_rev - r.alt_rev]]).pvalue
        for r in df[cand].itertuples()
    ]
    vmin = df[["vaf_fwd", "vaf_rev"]].min(axis=1)
    vmax = df[["vaf_fwd", "vaf_rev"]].max(axis=1)
    lopsided = fwd_ok & rev_ok & (vmin < c["sb_min_ratio"] * vmax) & (df.strand_fisher_p < c["sb_fisher_p"])
    df["strand_bias"] = (fwd_ok & ~fwd_sig) | (rev_ok & ~rev_sig)
    df["both_strands"] = fwd_ok & rev_ok & fwd_sig & rev_sig
    # Significant on each strand, but the strand VAFs differ > 1/sb_min_ratio times: not noise, but not
    # a clean variant either (e.g. NOTCH1 G4 ins1 in B340: 42% fwd / 10% rev at 1.5% background) -> uncertain.
    df["strand_imbalance"] = df.both_strands & lopsided

    real = cand & df.both_strands & ~df.strand_bias & ~df.strand_imbalance
    carriers = df[real & (df.vaf >= c["germline_het"][0])].groupby(["hp_id", "bin", "group"]).size().unstack(fill_value=0)
    carriers = carriers.reindex(columns=["blood", "tumor"], fill_value=0).add_prefix("n_carriers_").reset_index()
    df = df.merge(carriers, on=["hp_id", "bin"], how="left")
    df[["n_carriers_blood", "n_carriers_tumor"]] = df[["n_carriers_blood", "n_carriers_tumor"]].fillna(0).astype(int)

    pairs = load_pairs(cfg)
    paired_blood = {}
    if pairs:
        idx = df.set_index(["sample", "hp_id", "bin"])
        for r in df[(df.group == "tumor") & df["sample"].isin(pairs)].itertuples():
            key = (pairs[r.sample], r.hp_id, r.bin)
            if key in idx.index:
                paired_blood[(r.sample, r.hp_id, r.bin)] = {
                    "depth": idx.loc[key].depth, "alt": idx.loc[key].alt}

    keep = (df.alt > 0) & ((df.vaf >= c["report_min_vaf"]) | real)
    out = df[keep].merge(population_annotation(main_dir), on=["hp_id", "bin"], how="left")
    labels = [classify_row(r, c, paired_blood) for r in out.itertuples()]
    out["class"] = [x[0] for x in labels]
    out["reason"] = [x[1] for x in labels]

    info = cat[["hp_id", "chrom", "start", "end", "base", "length", "gene", "amplicon_id", "in_primer", "crosses_edge"]]
    out = out.merge(info, on="hp_id", how="left")
    out["change"] = out.bin.map(BIN_DELTA)
    out["change_label"] = out.change.map({-2: "del≥2", -1: "del1", 1: "ins1", 2: "ins≥2"})
    # VCF-like record with an anchor base (1-based POS = the base before the homopolymer).
    with FastaFile(str(data_path(cfg, "reference"))) as fa:
        anchor = {h: fa.fetch(ch, s - 1, s).upper() for h, ch, s in out[["hp_id", "chrom", "start"]].drop_duplicates().itertuples(index=False)}
    out["pos"] = out.start  # 0-based homopolymer start == 1-based POS of the anchor base
    out["ref"] = out.hp_id.map(anchor) + out.base * out.length
    out["alt_allele"] = out.hp_id.map(anchor) + out.base * (out.length + out.change)
    out.loc[out.in_primer, "reason"] += "; homopolymer near the amplicon edge"

    cols = ["sample", "group", "hp_id", "gene", "chrom", "pos", "ref", "alt_allele", "base", "length", "change_label",
            "depth", "alt", "vaf", "depth_fwd", "alt_fwd", "vaf_fwd", "depth_rev", "alt_rev", "vaf_rev",
            "bg_p", "bg_rho", "bg_n", "noisy_position", "systematic", "p_value", "q_value", "p_fwd", "p_rev", "strand_fisher_p",
            "strand_bias", "strand_imbalance", "both_strands", "n_carriers_blood", "n_carriers_tumor", "pop_freq", "rsids",
            "clinical_significance", "in_primer", "class", "reason"]
    out = out[cols].rename(columns={"alt": "alt_reads", "change_label": "change"})
    order = {"somatic": 0, "germline_hom": 1, "germline_het": 2, "uncertain": 3, "noise": 4, "low_depth": 5}
    out = out.sort_values(["class", "gene", "pos", "sample"], key=lambda s: s.map(order) if s.name == "class" else s)
    float_cols = ["vaf", "vaf_fwd", "vaf_rev", "bg_p", "bg_rho"]
    out[float_cols] = out[float_cols].round(4)
    write_tsv(out, main_dir / "variants_classified.tsv")

    summary = (out[out["class"] != "noise"].groupby(["hp_id", "gene", "change", "class"])
               .agg(n_samples=("sample", "size"), n_tumor=("group", lambda s: (s == "tumor").sum()),
                    n_blood=("group", lambda s: (s == "blood").sum()), median_vaf=("vaf", "median"))
               .reset_index().sort_values(["class", "n_samples"], ascending=[True, False]))
    write_tsv(summary.round(3), main_dir / "variant_summary.tsv")

    print("\nClasses (rows with VAF ≥ {:.0%}):".format(c["report_min_vaf"]))
    print(pd.crosstab(out["class"], out.group, margins=True).to_string())
    print(f"\nTests: {int(tested.sum())}; positions×shifts×groups: {len(bg)}, of which noisy {int(bg.noisy_position.sum())}, "
          f"systematic {int(bg.systematic.sum())}")


if __name__ == "__main__":
    main()
