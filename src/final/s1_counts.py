"""S1. Units and counts: reads, samples, loci, sample x locus pairs, records, classes, coverage of 210 amplicons."""

import numpy as np
import pandas as pd

from src.final.common import OUT, RES, key, regions, samples, variants, wilson

S, V, R = samples(), variants(), regions()
src = "results/main/samples.tsv; results/main/classification.tsv; results/main/regions.tsv"
rep = "python -m src.final.s1_counts"

# ---- samples and reads -------------------------------------------------------------------------
rd = S.groupby(["sample", "tissue"]).reads.first().reset_index()
n_s = rd["sample"].nunique()
key("N01", "counts", "Samples", "distinct FASTQ files", int(n_s), "", int(n_s), src, rep, "B351_26/_27 and B355/_2 look like repeats, identity unconfirmed")
for t in ("tumor", "blood"):
    key(f"N02{t[0]}", "counts", f"Samples ({t})", "distinct FASTQ files", int((rd.tissue == t).sum()), int(n_s), int((rd.tissue == t).sum()), src, rep, "tumor and blood are unpaired")
key("N03", "counts", "FASTQ reads processed", "sum of reads over all samples", int(rd.reads.sum()), "", int(rd.reads.sum()), src, rep, "reads, not observations; a read can span several loci")
for t in ("tumor", "blood"):
    x = rd[rd.tissue == t].reads
    key(f"N03{t[0]}", "counts", f"Reads per sample median ({t})", "median over samples", "", "", float(x.median()), src, rep, f"range {x.min()}–{x.max()}")

# ---- panel -----------------------------------------------------------------------------------
n_amp = R.amplicon_id.nunique()
key("N04", "counts", "Amplicons in panel", "BED rows", n_amp, "", n_amp, "data/OncoPanel_Hotspot_210_Designed.bed", rep, "")
key("N05", "counts", "Unique homopolymers (length>=3, complete)", "rows in warm-up catalogue", len(R), "", len(R), "results/warmup/homopolymers.tsv", rep, "8 runs clipped by amplicon ends are reported separately (clipped_runs.tsv)")
bylen = R.groupby("length").size()
amp_has = R.groupby("amplicon_id").size()
key("N06", "counts", "Amplicons containing >=1 homopolymer", "amplicons with a catalogue run", int((amp_has > 0).sum()), n_amp, float((amp_has > 0).mean()), src, rep, f"homopolymers per amplicon: median {amp_has.median():.0f}, range {amp_has.min()}–{amp_has.max()}")

# ---- sample x locus observations -----------------------------------------------------------
tot = len(S)
d30 = (S.depth >= 30).sum()
key("N07", "counts", "Sample x locus pairs", "67 samples x 1,393 loci", tot, "", tot, src, rep, "one pair = one locus in one sample; 100% of the grid is present")
key("N08", "counts", "Pairs with depth>=30 (usable)", "pairs with >=30 spanning reads", int(d30), tot, float(d30 / tot), src, rep, "30 = cohort-statistics minimum")
for th in (50, 100):
    c = (S.depth >= th).sum()
    key(f"N08_{th}", "counts", f"Pairs with depth>={th}", f"pairs with >={th} spanning reads", int(c), tot, float(c / tot), src, rep, "")
low = S[S.depth < 30]
key("N09", "counts", "Pairs excluded (depth<30)", "pairs with <30 spanning reads", len(low), tot, float(len(low) / tot), src, rep, "excluded from cohort statistics; never called noise")
key("N09z", "counts", "of which depth=0", "pairs with no spanning read", int((S.depth == 0).sum()), len(low), float((S.depth == 0).sum() / max(len(low), 1)), src, rep, "")
low_loc = low.groupby("locus").size()
key("N10", "counts", "Loci that lose >=1 sample to depth<30", "loci with >=1 excluded pair", int(len(low_loc)), len(R), float(len(low_loc) / len(R)), src, rep, "")
ranked = R[R.callable_samples >= 10]
key("N11", "counts", "Loci ranked (>=10 usable samples)", "loci with >=10 samples at depth>=30", len(ranked), len(R), float(len(ranked) / len(R)), src, rep, "23 loci are 'insufficient coverage' (see region_category)")
cov = R.region_category.value_counts()
for c, n in cov.items():
    key(f"N12_{c}", "counts", f"Loci: {c}", "region_category in regions.tsv", int(n), len(R), float(n / len(R)), "results/main/regions.tsv", rep, "category rule: bootstrap CI of median vs 5% (README)")
# why are 23 loci insufficient?
ins = R[R.region_category == "insufficient_coverage"]
ins_tab = ins[["gene", "base", "length", "callable_samples", "median_depth", "amplicon_id", "near_edge_5bp", "ambiguous9"]]
ins_tab.to_csv(OUT / "insufficient_coverage_loci.tsv", sep="\t", index=False)

# ---- amplicon coverage -------------------------------------------------------------------------
a = S.groupby(["locus"]).agg(depth=("depth", "median")).reset_index().merge(R[["locus", "amplicon_id", "gene", "length"]], on="locus")
ac = a.groupby("amplicon_id").depth.agg(["median", "min", "max"]).rename(columns=lambda c: f"loc_depth_{c}")
ac["n_loci"] = a.groupby("amplicon_id").size()
ac["n_ranked"] = ranked.groupby("amplicon_id").size().reindex(ac.index).fillna(0).astype(int)
ac["gene"] = a.groupby("amplicon_id").gene.agg(lambda x: ",".join(sorted(set(x))))
ac.reset_index().to_csv(OUT / "amplicon_coverage.tsv", sep="\t", index=False)
key("N13", "counts", "Amplicons with >=1 ranked homopolymer", "amplicons with >=1 locus at >=10 usable samples", int((ac.n_ranked > 0).sum()), n_amp, float((ac.n_ranked > 0).mean()), src, rep, "all 210 amplicons are represented in the analysis")
key("N13m", "counts", "Median locus depth per amplicon (median of amplicons)", "median over amplicons of per-locus median depth", "", "", float(ac.loc_depth_median.median()), src, rep, f"lowest amplicon median {ac.loc_depth_median.min():.0f}")

# ---- variant records ---------------------------------------------------------------------------
n_rec = len(V)
key("N14", "records", "Alt-length records", "sample x locus x observed non-reference length with >=1 read", n_rec, "", n_rec, "results/main/classification.tsv", rep, "includes single-read records; this is NOT a count of variants")
pairs = V.groupby(["sample", "locus"]).ngroups
key("N15", "records", "Sample x locus pairs with >=1 alt-length record", "pairs with at least one non-reference read", pairs, tot, float(pairs / tot), "results/main/classification.tsv", rep, "")
key("N16", "records", "Distinct alleles (locus x alt length)", "unique allele_id", int(V.allele_id.nunique()), "", int(V.allele_id.nunique()), "results/main/classification.tsv", rep, "= rows of hotspots.bed")
ins_n, del_n = int((V.delta > 0).sum()), int((V.delta < 0).sum())
key("N17i", "records", "Insertion records", "records with delta>0", ins_n, n_rec, float(ins_n / n_rec), "results/main/classification.tsv", rep, "")
key("N17d", "records", "Deletion records", "records with delta<0", del_n, n_rec, float(del_n / n_rec), "results/main/classification.tsv", rep, "")
key("N17a", "records", "Records with |delta|=1", "records with |delta|=1", int((V.delta.abs() == 1).sum()), n_rec, float((V.delta.abs() == 1).mean()), "results/main/classification.tsv", rep, "")

# testable subsets: this is what the statistical screen actually tests
testable = V[(V.depth >= 100) & (V.alt_count >= 5)]
key("N18", "records", "Records testable by the screen (depth>=100, alt>=5)", "records with depth>=100 and >=5 alt reads", len(testable), n_rec, float(len(testable) / n_rec), "results/main/classification.tsv", rep, "config classify.min_depth / min_alt_reads")
vaf1 = V[(V.vaf >= 0.01) & (V.depth >= 30)]
key("N19", "records", "Records with VAF>=1% at depth>=30", "records with VAF>=1%, depth>=30", len(vaf1), n_rec, float(len(vaf1) / n_rec), "results/main/classification.tsv", rep, "")
low_depth = (V.depth < 30).sum()
key("N20", "records", "Records at depth<30", "records at depth<30", int(low_depth), n_rec, float(low_depth / n_rec), "results/main/classification.tsv", rep, "unresolved (insufficient), never noise")

# ---- classes ------------------------------------------------------------------------------------
cls = V.groupby("final_class").size()
for c in ("noise", "unresolved", "germline", "somatic"):
    n = int(cls.get(c, 0))
    lo, hi = wilson(n, n_rec)
    key(f"C_{c}", "classes", f"Records classified {c}", "final_class in classification.tsv", n, n_rec, float(n / n_rec), "results/main/classification.tsv", rep, f"Wilson 95% CI {lo:.5f}-{hi:.5f}; share is dominated by single-read records")
ct = pd.crosstab(V.tissue, V.final_class)
ct.to_csv(OUT / "class_by_tissue.tsv", sep="\t")
t_cls = testable.groupby("final_class").size()
for c in ("noise", "unresolved", "germline", "somatic"):
    n = int(t_cls.get(c, 0))
    key(f"CT_{c}", "classes", f"Testable records classified {c}", "final_class among depth>=100 & alt>=5", n, len(testable), float(n / len(testable)), "results/main/classification.tsv", rep, "denominator = records the screen can actually test")
det = V.detection_status.value_counts()
for c, n in det.items():
    key(f"D_{c}", "classes", f"Detection status {c}", "detection_status", int(n), n_rec, float(n / n_rec), "results/main/classification.tsv", rep, "")
conf = V.groupby(["final_class", "confidence"]).size().unstack(fill_value=0)
conf.to_csv(OUT / "class_by_confidence.tsv", sep="\t")

# ---- distributions over samples, genes, amplicons --------------------------------------------
ps = V.groupby(["sample", "tissue"]).agg(records=("delta", "size"), testable=("alt_count", lambda x: 0)).reset_index().drop(columns="testable")
ps["testable"] = V[(V.depth >= 100) & (V.alt_count >= 5)].groupby("sample").size().reindex(ps["sample"]).fillna(0).values
ps["unresolved"] = V[V.final_class == "unresolved"].groupby("sample").size().reindex(ps["sample"]).fillna(0).values
ps["signal"] = V[V.detection_status == "signal"].groupby("sample").size().reindex(ps["sample"]).fillna(0).values
ps = ps.merge(rd, on=["sample", "tissue"])
ps["median_depth"] = S.groupby("sample").depth.median().reindex(ps["sample"]).values
ps.to_csv(OUT / "per_sample_counts.tsv", sep="\t", index=False)
pg = V.groupby("gene").agg(records=("delta", "size"), signal=("detection_status", lambda x: (x == "signal").sum()), unresolved=("final_class", lambda x: (x == "unresolved").sum()))
pg["loci"] = R.groupby("gene").size()
pg["unstable_loci"] = R[R.region_category == "consistently_unstable"].groupby("gene").size()
pg = pg.fillna(0).astype(int).sort_values("loci", ascending=False)
pg.to_csv(OUT / "per_gene_counts.tsv", sep="\t")
pa = V.merge(R[["locus", "amplicon_id"]], on="locus").groupby("amplicon_id").agg(records=("delta", "size"), unresolved=("final_class", lambda x: (x == "unresolved").sum()))
pa["loci"] = R.groupby("amplicon_id").size()
pa["unstable_loci"] = R[R.region_category == "consistently_unstable"].groupby("amplicon_id").size()
pa = pa.fillna(0).astype(int)
pa.to_csv(OUT / "per_amplicon_counts.tsv", sep="\t")
key("N21", "counts", "Genes (labels) with >=1 catalogue homopolymer", "distinct gene labels", int(R.gene.nunique()), "", int(R.gene.nunique()), src, rep, "")
unst_amp = pa[pa.unstable_loci > 0]
key("N22", "counts", "Amplicons containing >=1 'consistently unstable' locus", "amplicons with unstable_loci>0", len(unst_amp), n_amp, float(len(unst_amp) / n_amp), "results/main/regions.tsv", rep, "")
# unresolved concentration
unr = V[V.final_class == "unresolved"]
top_s = unr.groupby("sample").size().sort_values(ascending=False)
key("N23", "classes", "Share of unresolved records in 5 samples", "top-5 samples by unresolved records / all unresolved", int(top_s.head(5).sum()), len(unr), float(top_s.head(5).sum() / len(unr)), "results/main/classification.tsv", rep, f"top-5: {', '.join(top_s.head(5).index.str.replace(r'^IonXpress_\d+-', '', regex=True))}")
print(len(S), n_rec, len(testable), cls.to_dict(), t_cls.to_dict())
print(ps.sort_values("unresolved", ascending=False).head(6))
print(unr.evidence_flags.str.split(";").explode().value_counts().head(8))
print(unr.groupby("detection_status").size())
