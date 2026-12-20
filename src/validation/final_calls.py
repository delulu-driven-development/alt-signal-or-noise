"""Final classification: detection first, biological origin second.

Run after src/validation/finalize.py (it needs evidence.tsv with the alignment cross-check):

    python -m src.validation.final_calls

Two separate questions per observation (sample × homopolymer × observed length):

1. Detection. Does the observation differ from the technical background of this locus?
   background           compatible with the same-tissue beta-binomial background          -> noise
   strand_artifact      significant, but the excess sits on one read direction           -> noise
   insufficient         depth < 30, fewer than ten peers, or one direction too shallow   -> unresolved
   weak_signal          borderline (BH q < 0.05, depth 30–99 tail test) or VAF < 3%      -> unresolved
   high_background      significant at a locus whose own noise is ≥ 30%                  -> unresolved
   signal               BH q < 0.01, VAF ≥ 3%, both directions                           -> step 2

2. Origin of a detected signal (unpaired cohort: origin is predicted, never confirmed).
   germline   blood at a germline-compatible VAF, or common in the population, or carried by
              other blood samples
   somatic    tumor excess ≥ 3 pp over background with clean blood controls and no population
              flag; with a confirmed normal pair, zero support in that normal
   unresolved conflicting population sources, germline-compatible tumor VAF without other
              evidence, blood signals outside germline VAF (mosaicism/CHIP), too few controls

Confidence is graded separately for the signal and for its origin (High / Moderate / Low /
Insufficient); the overall confidence is the weaker of the two. Low coverage never means noise.

Outputs
  results/main/classification.tsv                 per observation (private, sample level)
  results/main_summary/final_classes.tsv          counts by tissue, class and confidence
  results/main_summary/candidate_evidence.tsv     compact evidence table for every non-noise signal
  results/main_summary/allele_classes.tsv         final-class counts per allele (joins hotspots.bed)
"""

import numpy as np
import pandas as pd

from src.shared.inputs import out, root

summary = root / "results/main_summary"
LEVELS = ["Insufficient", "Low", "Moderate", "High"]
HET, HOM = (0.35, 0.65), 0.85  # germline-compatible VAF bands
COMMON = 0.01


class Row(dict):
    """A record with attribute access (r.depth) and dict access (r.get("qc_flag"))."""

    __getattr__ = dict.get


def truthy(x):
    """TSV booleans arrive as numpy.bool_, strings or NaN."""
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return False
    return str(x).lower() in ("true", "1")


def weaker(a, b):
    return LEVELS[min(LEVELS.index(a), LEVELS.index(b))]


def population_max(r):
    values = [r.get(k) for k in ("population_af", "gnomad_af", "combined_af")]
    values = [v for v in values if pd.notna(v)]
    return max(values) if values else np.nan


def detect(r):
    """Detection status, signal confidence and flags for one observation."""
    flags = []
    if r.depth < 30:
        return "insufficient", "Insufficient", ["low_depth"]
    if r.bg_n < 10:
        return "insufficient", "Insufficient", ["few_peers"]
    q = r.q_value
    if r.depth < 100:
        flags.append("limited_depth")
        if r.review_tier == "secondary":
            return "weak_signal", "Low", flags + ["low_depth_tail_test"]
        return "background", "Low", flags
    if not (q < 0.01):
        if r.review_tier == "secondary":
            return "weak_signal", "Low", flags + ["borderline_bh"]
        level = "High" if not (r.p_value < 0.05) else "Moderate"
        return "background", level, flags
    if r.vaf < 0.03:
        return "weak_signal", "Low", flags + ["below_3pct_vaf"]
    if r.direction_qc == "direction imbalance":
        return "strand_artifact", "Moderate", flags + ["direction_imbalance"]
    if r.direction_qc != "pass":
        return "insufficient", "Low", flags + ["limited_direction_depth"]
    if r.bg_rate >= 0.30:
        return "high_background", "Low", flags + ["high_background"]

    level = "High"
    if pd.isna(r.q20_depth) or r.q20_depth < 30:
        level, flags = "Moderate", flags + ["insufficient_q20_depth"]
    elif r.q20_vaf == 0:
        level, flags = "Low", flags + ["no_q20_support"]
    if pd.notna(r.get("alignment_vaf")) and r.vaf > 0:
        ratio = max(r.alignment_vaf, r.vaf) / max(min(r.alignment_vaf, r.vaf), 1e-9)
        if ratio > 2:
            level, flags = weaker(level, "Moderate"), flags + ["method_discordant"]
        else:
            flags.append("alignment_concordant")
    if truthy(r.get("qc_flag")):
        cap = "Low" if "insufficient_q20_depth" in flags else "Moderate"
        level, flags = weaker(level, cap), flags + ["sample_qc_warning"]
    if truthy(r.get("ambiguous9")):
        level, flags = weaker(level, "Moderate"), flags + ["ambiguous_locus"]
    return "signal", level, flags


def origin(r):
    """Origin of a detected signal: class, origin confidence, extra flags."""
    pop = population_max(r)
    common = pd.notna(pop) and pop >= COMMON
    carriers = r.controls_ge20pct > 0
    het = HET[0] <= r.vaf <= HET[1]
    hom = r.vaf >= HOM
    if truthy(r.get("af_conflict")):
        return "unresolved", "Low", ["population_conflict"]
    flags = ["population_common"] if common else []
    if r.tissue == "blood":
        if 0.30 <= r.vaf <= 0.70 or hom:
            return "germline", "High" if common else "Moderate", flags + ["germline_compatible_vaf"]
        return "unresolved", "Low", flags + ["blood_signal_outside_germline_vaf"]

    if pd.notna(r.get("normal_depth")):  # confirmed pair
        if r.normal_depth >= 100 and r.normal_alt == 0:
            return "somatic", "High", ["absent_in_matched_normal"]
        if r.normal_alt > 0:
            return "germline", "Moderate", ["shared_with_matched_normal"]
        return "unresolved", "Low", ["insufficient_normal_depth"]

    flags = flags + ["unpaired"]
    if common or carriers:
        return "germline", "Moderate", flags + (["blood_carriers"] if carriers else [])
    if het or hom:
        # Item 8: a high tumor VAF does not exclude a somatic origin, but a germline-compatible
        # VAF without any other evidence cannot be resolved without a matched normal.
        return "unresolved", "Low", flags + ["germline_compatible_vaf"]
    if r.controls < 5:
        return "unresolved", "Low", flags + ["few_blood_controls"]
    if r.vaf - r.bg_rate < 0.03:
        return "unresolved", "Low", flags + ["small_excess"]
    if r.vaf >= 0.30:
        return "somatic", "Low", flags + ["high_vaf_outside_germline_bands"]
    return "somatic", "Moderate", flags


def classify_final(var, evidence=None):
    v = var.copy()
    if evidence is not None and len(evidence):
        cols = ["sample", "chrom", "start", "delta", "alignment_vaf", "alignment_class", "agreement"]
        v = v.merge(evidence[cols].dropna(subset=["sample"]), on=cols[:4], how="left", validate="m:1")
    for c in ("alignment_vaf", "alignment_class", "agreement"):
        if c not in v:
            v[c] = np.nan
    rows = []
    for r in map(Row, v.to_dict("records")):
        status, sig_conf, flags = detect(r)
        if truthy(r.get("near_edge_5bp")):
            flags.append("near_amplicon_edge")
        if status in ("background", "strand_artifact"):
            final, org, org_conf, conf = "noise", "not_assessed", "", sig_conf
        elif status == "signal":
            org, org_conf, extra = origin(r)
            flags += extra
            final = org
            conf = weaker(sig_conf, org_conf)
        else:
            final, org, org_conf, conf = "unresolved", "not_assessed", "", sig_conf
        rows.append((status, sig_conf, org, org_conf, final, conf, ";".join(dict.fromkeys(flags))))
    cols = ["detection_status", "signal_confidence", "origin_assessment", "origin_confidence",
            "final_class", "confidence", "evidence_flags"]
    v[cols] = pd.DataFrame(rows, index=v.index, columns=cols)
    # Signals in the same sample and amplicon share reads: not independent evidence (two PIK3CA runs).
    detected = v.detection_status.eq("signal")
    key = ["sample", "amplicon"] if "amplicon" in v else ["sample", "gene"]
    linked = v[detected].groupby(key).chrom.transform("size")
    idx = linked[linked > 1].index
    v.loc[idx, "evidence_flags"] = v.loc[idx, "evidence_flags"] + ";linked_signal_same_amplicon"
    return v


LIMITS = {
    "method_discordant": "exact-flank and alignment VAF differ > 2×",
    "no_q20_support": "no support among Q20 bases",
    "linked_signal_same_amplicon": "second signal in the same sample and amplicon (not independent)",
    "insufficient_q20_depth": "too few Q20 reads to check quality",
    "blood_signal_outside_germline_vaf": "blood VAF outside germline range (mosaic/CHIP or noise)",
    "germline_compatible_vaf": "germline-compatible VAF without a matched normal",
    "population_conflict": "population sources disagree",
    "sample_qc_warning": "sample has an outlier burden",
    "direction_imbalance": "excess on one read direction",
    "limited_direction_depth": "one direction too shallow to verify",
    "below_3pct_vaf": "VAF below 3%",
    "borderline_bh": "borderline significance (BH q 0.01–0.05)",
    "low_depth_tail_test": "depth 30–99, exploratory tail test only",
    "unpaired": "no matched normal: origin predicted, not confirmed",
}


def main_limitation(flags, n=2):
    present = set(flags.split(";"))
    found = [text for key, text in LIMITS.items() if key in present][:n]
    return "; ".join(found) if found else "none recorded"


def candidate_table(v, evidence):
    keep = v[(v.final_class != "noise") & v.detection_status.isin(["signal", "high_background"])]
    weak = v[v.detection_status.eq("weak_signal") & v.review_tier.eq("secondary")]
    sel = pd.concat([keep, weak])
    sel = sel.assign(source="exact-flank screen")
    only = evidence[evidence.agreement.eq("alignment only")] if len(evidence) else evidence
    if len(only):
        extra = only.assign(
            source="alignment only",
            detection_status="method_discordant",
            final_class="unresolved",
            confidence="Low",
            signal_confidence="Low",
            origin_confidence="",
            evidence_flags="method_discordant",
        )
        sel = pd.concat([sel, extra], ignore_index=True)
    label = sel["sample"].astype(str).str.split("-", n=1).str[-1].str.replace(r"_HS_v\d+$", "", regex=True)
    t = pd.DataFrame(
        {
            "gene": sel.gene,
            "locus": sel.chrom + ":" + (sel.start + 1).astype(int).astype(str),
            "change": sel.base + sel.length.astype(int).astype(str) + " " + sel.delta.map(lambda d: f"{int(d):+d}"),
            "sample_label": label,
            "tissue": sel.tissue,
            "depth": sel.depth,
            "alt_fwd": sel.forward,
            "alt_rev": sel.reverse,
            "exact_vaf": sel.vaf,
            "alignment_vaf": sel.alignment_vaf,
            "q20_depth": sel.q20_depth,
            "q20_vaf": sel.q20_vaf,
            "background": sel.bg_rate,
            "q_value": sel.q_value,
            "population_af": [population_max(Row(r)) for r in sel.to_dict("records")],
            "detection": sel.detection_status,
            "final_class": sel.final_class,
            "signal_confidence": sel.signal_confidence,
            "origin_confidence": sel.origin_confidence,
            "confidence": sel.confidence,
            "main_limitation": sel.evidence_flags.fillna("").map(main_limitation),
            "evidence_flags": sel.evidence_flags,
            "source": sel.source,
        }
    )
    order = {"germline": 0, "somatic": 1, "unresolved": 2}
    return t.sort_values(["final_class", "exact_vaf"], key=lambda s: s.map(order) if s.name == "final_class" else -s)


def run():
    var = pd.read_table(out / "variants.tsv", low_memory=False)
    evidence = pd.read_table(out / "evidence.tsv", low_memory=False) if (out / "evidence.tsv").exists() else pd.DataFrame()
    amps = pd.read_table(out / "alleles.tsv")[["chrom", "start", "amplicon_id"]].drop_duplicates(["chrom", "start"])
    var = var.merge(amps.rename(columns={"amplicon_id": "amplicon"}), on=["chrom", "start"], how="left")
    v = classify_final(var, evidence)
    if len(v) != len(var):
        raise ValueError("Final classification changed the number of observations")
    v.to_csv(out / "classification.tsv", sep="\t", index=False)

    counts = (
        v.groupby(["tissue", "final_class", "confidence"]).size().reset_index(name="observations")
    )
    counts.to_csv(summary / "final_classes.tsv", sep="\t", index=False)
    candidate_table(v, evidence).to_csv(summary / "candidate_evidence.tsv", sep="\t", index=False, na_rep="NA")

    per = v.groupby(["allele_id", "final_class"]).size().unstack(fill_value=0)
    per = per.reindex(columns=["noise", "germline", "somatic", "unresolved"], fill_value=0).add_prefix("final_")
    rank = {"germline": 3, "somatic": 3, "unresolved": 2, "noise": 1}
    lvl = {k: i for i, k in enumerate(LEVELS)}
    best = (
        v.assign(_r=v.final_class.map(rank), _c=v.confidence.map(lvl))
        .sort_values(["_r", "_c"], ascending=False)
        .drop_duplicates("allele_id")
        .set_index("allele_id")[["final_class", "confidence"]]
        .rename(columns={"final_class": "top_call", "confidence": "top_call_confidence"})
    )
    alleles = pd.read_table(summary / "alleles.tsv")
    alleles = alleles.drop(columns=[c for c in alleles if c.startswith("final_") or c.startswith("top_call")])
    alleles = alleles.join(per, on="allele_id").join(best, on="allele_id")
    alleles.to_csv(summary / "allele_classes.tsv", sep="\t", index=False, na_rep="NA")
    print(v.final_class.value_counts().to_string())
    print(counts[counts.final_class != "noise"].to_string(index=False))


if __name__ == "__main__":
    run()
