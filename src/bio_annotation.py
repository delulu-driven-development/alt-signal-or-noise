"""Biological Consequence Annotation Layer: python -m src.bio_annotation

Independent downstream post-processing of the finished analysis. It READS
results/main_summary/{regions,allele_classes}.tsv and never writes outside
results/bio_annotation/, so the hackathon outputs, length calls, classes, scores and
rankings are identical with the layer on or off (switch: config/bio_annotation.yaml
`enabled`, or `make all BIO=0`).

For every unique homopolymer locus x overlapping Ensembl GRCh37 transcript x candidate
length (the reference length plus every length change observed in the cohort) it
rebuilds the transcript from hg19, locates the run relative to exons/CDS/splice sites,
re-translates the altered CDS and reports Sequence Ontology consequences. The cohort
share of reads reporting each length is carried along as a *read share*: an empirical
frequency of read lengths (mostly sequencing error), not a probability that a person
carries that allele. Consequences never feed back into the length calls.

Ensembl answers are cached in results/bio_annotation/ensembl_cache.json (committed), so
reruns are offline and reproducible; --offline forbids any network call.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import yaml

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.bio_consequence import Transcript, consequence, locate, translate  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config" / "bio_annotation.yaml"
HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}

COLUMNS = [
    "locus_id", "panel_set", "gene_id", "gene_symbol", "chp2_gene", "transcript_id", "transcript_biotype",
    "is_canonical", "chromosome", "genomic_start", "genomic_end", "strand", "base", "left_flank",
    "right_flank", "genomic_context", "cds_position", "reading_frame", "reference_length",
    "candidate_length", "length_delta", "reference_codon", "alternative_codon", "reference_amino_acid",
    "alternative_amino_acid", "protein_position", "first_changed_aa", "ref_protein_length",
    "alt_protein_length", "new_stop_aa_position", "aa_to_ref_stop", "is_frameshift", "premature_stop",
    "start_lost", "stop_lost", "no_stop_in_transcript", "consequence_type", "annotation_status",
    "read_share", "alt_reads", "total_depth", "existing_top_call", "existing_top_call_confidence",
    "annotation_source", "annotation_version",
]


# ------------------------------------------------------------------------------ Ensembl
class Ensembl:
    def __init__(self, server: str, cache_path: Path, offline: bool):
        self.server, self.path, self.offline = server, cache_path, offline
        self.c = json.loads(cache_path.read_text()) if cache_path.exists() else {}
        for k in ("info", "overlap", "lookup", "cds", "protein", "vep"):
            self.c.setdefault(k, {})

    def _call(self, url: str, payload=None, retries: int = 5):
        if self.offline:
            raise RuntimeError(f"offline and not cached: {url}")
        data = json.dumps(payload).encode() if payload is not None else None
        for i in range(retries):
            try:
                req = urllib.request.Request(self.server + url, data=data, headers=HEADERS,
                                             method="POST" if data else "GET")
                with urllib.request.urlopen(req, timeout=120) as r:
                    return json.load(r)
            except Exception as e:      # 429 rate limit / transient errors
                if i == retries - 1:
                    raise
                print(f"  retry after: {e}", file=sys.stderr)
                time.sleep(2 ** (i + 1))

    def save(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(self.c, sort_keys=True))

    def info(self):
        if not self.c["info"]:
            a = self._call("/info/assembly/homo_sapiens")
            self.c["info"] = {
                "data_release": self._call("/info/data")["releases"],
                "assembly_name": a["assembly_name"], "assembly_accession": a["assembly_accession"],
                "genebuild_last_geneset_update": a["genebuild_last_geneset_update"],
                "retrieved": time.strftime("%Y-%m-%d"),
            }
        return self.c["info"]

    def overlap(self, key: str, region: str):
        if key not in self.c["overlap"]:
            self.c["overlap"][key] = self._call(f"/overlap/region/human/{region}?feature=transcript")
            time.sleep(0.07)
        return self.c["overlap"][key]

    def lookup(self, ids: list[str], expand: bool):
        todo = sorted({i for i in ids if i not in self.c["lookup"]})
        for k in range(0, len(todo), 500):
            res = self._call(f"/lookup/id?expand={int(expand)}", {"ids": todo[k:k + 500]})
            self.c["lookup"].update({i: v for i, v in res.items() if v})
        return {i: self.c["lookup"].get(i) for i in ids}

    def sequences(self, ids: list[str], kind: str):
        todo = sorted({i for i in ids if i not in self.c[kind]})
        for k in range(0, len(todo), 50):
            res = self._call(f"/sequence/id?type={kind}", {"ids": todo[k:k + 50]})
            self.c[kind].update({r["id"]: r["seq"] for r in res})
        return {i: self.c[kind].get(i) for i in ids}

    def vep(self, variants: list[str]):
        todo = [v for v in variants if v not in self.c["vep"]]
        for k in range(0, len(todo), 200):
            res = self._call("/vep/homo_sapiens/region", {"variants": todo[k:k + 200]})
            for r in res:
                self.c["vep"][r["input"]] = [
                    {"transcript_id": t["transcript_id"], "terms": t["consequence_terms"],
                     "protein_start": t.get("protein_start"), "amino_acids": t.get("amino_acids")}
                    for t in r.get("transcript_consequences", [])]
            for v in todo[k:k + 200]:
                self.c["vep"].setdefault(v, [])
        return {v: self.c["vep"][v] for v in variants}


# --------------------------------------------------------------------------- helpers
def load_cfg(path=CONFIG) -> dict:
    return yaml.safe_load(Path(path).read_text())


def comparable(terms: str | list) -> str:
    """One headline category, for comparison with VEP (priority order)."""
    t = set(terms.split(",") if isinstance(terms, str) else terms)
    for key, name in [("frameshift_variant", "frameshift"), ("stop_gained", "stop_gained"),
                      ("stop_lost", "stop_lost"), ("start_lost", "start_lost"),
                      ("inframe_insertion", "inframe"), ("inframe_deletion", "inframe"),
                      ("splice_donor_variant", "splice_site"), ("splice_acceptor_variant", "splice_site"),
                      ("5_prime_UTR_variant", "5utr"), ("3_prime_UTR_variant", "3utr"),
                      ("non_coding_transcript_exon_variant", "noncoding_exon"),
                      ("intron_variant", "intron"), ("splice_region_variant", "splice_region")]:
        if key in t:
            return name
    return "other"


def vcf(chrom: str, start0: int, base: str, k: int, fetch) -> str:
    """VCF-style allele with the anchor base before the run (start0 = 0-based run start)."""
    anchor = fetch(chrom, start0, start0)          # 1-based position start0 = base before run
    if k < 0:
        ref, alt = anchor + base * -k, anchor
    else:
        ref, alt = anchor, anchor + base * k
    return f"{chrom.removeprefix('chr')} {start0} . {ref} {alt} . . ."


# ----------------------------------------------------------------------------- main
def run(cfg: dict, offline: bool = False) -> dict:
    t0 = time.time()
    out = ROOT / cfg["out_dir"]
    out.mkdir(parents=True, exist_ok=True)
    from pyfaidx import Fasta
    fa = Fasta(str(ROOT / cfg["reference"]), as_raw=True, sequence_always_upper=True)

    def fetch(chrom, s, e):
        return fa[chrom][s - 1:e]

    regions = pd.read_table(ROOT / cfg["regions"])
    alleles = pd.read_table(ROOT / cfg["alleles"])
    ens = Ensembl(cfg["ensembl_server"], ROOT / cfg["cache"], offline)
    info = ens.info()
    version = (f"Ensembl GRCh37 REST (release {info['data_release'][0]}), {info['assembly_name']}, "
               f"geneset {info['genebuild_last_geneset_update']}")

    # 1. transcripts overlapping each run
    loci = []
    for r in regions.itertuples():
        g1, g2 = int(r.start) + 1, int(r.end)               # BED 0-based half-open -> 1-based incl.
        key = f"{r.chrom}:{g1}-{g2}"
        ov = ens.overlap(key, f"{r.chrom.removeprefix('chr')}:{g1}-{g2}")
        loci.append((r, key, g1, g2, [o["id"] for o in ov]))
    ens.save()
    tids = sorted({t for *_, ts in loci for t in ts})
    look = ens.lookup(tids, expand=True)
    genes = ens.lookup(sorted({v["Parent"] for v in look.values() if v}), expand=False)
    ens.save()

    # 2. rebuild transcripts from hg19 and check them against Ensembl CDS / protein
    txs: dict[str, Transcript] = {}
    for tid in tids:
        v = look[tid]
        tr = v.get("Translation")
        g = genes.get(v["Parent"]) or {}
        txs[tid] = Transcript(
            transcript_id=tid, gene_id=v["Parent"], gene_symbol=g.get("display_name", ""),
            biotype=v["biotype"], chrom="chr" + v["seq_region_name"], strand=v["strand"],
            exons=[(e["start"], e["end"]) for e in v["Exon"]],
            coding=(tr["start"], tr["end"]) if tr else None,
            is_canonical=bool(v.get("is_canonical")),
        ).build(fetch)
    coding_ids = [t for t, x in txs.items() if x.coding]
    cds_ens = ens.sequences(coding_ids, "cds")
    pid = {t: look[t]["Translation"]["id"] for t in coding_ids}         # proteins are keyed by ENSP
    prot_by_p = ens.sequences(sorted(pid.values()), "protein")
    prot_ens = {t: prot_by_p.get(p) for t, p in pid.items()}
    ens.save()
    val = []
    for t in coding_ids:
        x = txs[t]
        ours = x.cds
        prot = translate(ours)[0] if ours else ""
        ens_cds = cds_ens.get(t) or ""
        pad = len(ens_cds) - len(ens_cds.lstrip("N"))     # Ensembl pads a 5'-incomplete CDS with N
        val.append({"transcript_id": t, "gene_symbol": x.gene_symbol, "strand": x.strand,
                    "biotype": x.biotype, "is_canonical": x.is_canonical,
                    "n_exons": len(x.exons), "cds_length": len(ours),
                    "cds_matches_ensembl": ours == ens_cds,
                    "ensembl_5prime_N_padding": pad,
                    "matches_after_padding": pad > 0 and ours == ens_cds[pad:],
                    "protein_matches_ensembl": prot == (prot_ens.get(t) or "").rstrip("*"),
                    "problems": "; ".join(x.cds_problems)})
        if ours != ens_cds:
            x.cds_problems.append("5'-incomplete CDS (start phase padded by Ensembl)" if pad and ours == ens_cds[pad:]
                                  else "rebuilt CDS differs from Ensembl")
    val = pd.DataFrame(val)

    # 3. candidates per locus: reference length + every length change observed in the cohort
    cand = defaultdict(dict)
    for r in alleles.itertuples():
        cand[(r.chrom, int(r.start))][int(r.delta)] = r
    rows, loc_rows = [], []
    for r, key, g1, g2, ts in loci:
        ref_seq = fetch(r.chrom, g1, g2)
        ref_ok = ref_seq == r.base * int(r.length)
        obs = cand.get((r.chrom, int(r.start)), {})
        share0 = 1 - sum(float(a.pooled_vaf) for a in obs.values())
        deltas = sorted(set(obs) | {0})
        common = {
            "locus_id": key, "panel_set": r.panel_set, "chp2_gene": r.gene, "chromosome": r.chrom,
            "genomic_start": g1, "genomic_end": g2, "base": r.base,
            "left_flank": fetch(r.chrom, g1 - 10, g1 - 1), "right_flank": fetch(r.chrom, g2 + 1, g2 + 10),
            "annotation_source": cfg["ensembl_server"], "annotation_version": version,
        }
        contexts = {}
        targets = [txs[t] for t in ts] or [None]
        for x in targets:
            if x is None:
                loc_ctx, status = "intergenic", "no_transcript"
            else:
                loc = locate(x, g1, g2)
                loc_ctx, status = loc.context, loc.status
            if not ref_ok:
                status = "reference_mismatch"
            contexts[x.transcript_id if x else ""] = (loc_ctx, status)
            for d in deltas:
                if x is None:
                    c = {"consequence_type": "no_change" if d == 0 else "intergenic_variant",
                         "length_delta": d, "reference_length": int(r.length),
                         "candidate_length": int(r.length) + d}
                elif not ref_ok:
                    c = {"consequence_type": "not_determined", "length_delta": d,
                         "reference_length": int(r.length), "candidate_length": int(r.length) + d}
                else:
                    c = consequence(x, loc, r.base, int(r.length), d)
                a = obs.get(d)
                rows.append({
                    **common, **c,
                    "gene_id": x.gene_id if x else "", "gene_symbol": x.gene_symbol if x else "",
                    "transcript_id": x.transcript_id if x else "",
                    "transcript_biotype": x.biotype if x else "", "is_canonical": x.is_canonical if x else "",
                    "strand": ("+" if x.strand > 0 else "-") if x else "",
                    "genomic_context": loc_ctx, "annotation_status": status,
                    "read_share": round(share0 if d == 0 else float(a.pooled_vaf), 6),
                    "alt_reads": int(a.alt_reads) if a is not None else "",
                    "total_depth": int(a.total_depth) if a is not None else
                    (int(next(iter(obs.values())).total_depth) if obs else ""),
                    "existing_top_call": a.top_call if a is not None else "reference",
                    "existing_top_call_confidence": a.top_call_confidence if a is not None else "",
                })
        loc_rows.append((r, key, ts, contexts, ref_ok))

    table = pd.DataFrame(rows)[COLUMNS]
    table.to_csv(out / "consequences.tsv", sep="\t", index=False)

    # 4. read-share-weighted consequence distribution per locus x transcript
    shares = []
    for (locus, tid), g in table.groupby(["locus_id", "transcript_id"], sort=False):
        terms = Counter()
        for row in g.itertuples():
            for t in row.consequence_type.split(","):
                terms[t] += row.read_share
        plaus = g[g.read_share >= cfg["plausible_min_read_share"]]
        alt_plaus = plaus[plaus.length_delta != 0]
        kinds = {comparable(c) for c in alt_plaus.consequence_type}       # among ALTERED plausible lengths
        pm1 = g[g.length_delta.abs() == 1]
        shares.append({
            "locus_id": locus, "transcript_id": tid, "gene_symbol": g.gene_symbol.iloc[0],
            "is_canonical": g.is_canonical.iloc[0], "genomic_context": g.genomic_context.iloc[0],
            "annotation_status": g.annotation_status.iloc[0], "n_candidates": len(g),
            "n_plausible_candidates": len(plaus),
            **{f"read_share_{t}": round(v, 6) for t, v in sorted(terms.items())},
            "one_nt_change_is_frameshift": bool(len(pm1) and pm1.is_frameshift.eq(True).all()),
            "plausible_lengths_differ_in_consequence": len(kinds) > 1,
            "plausible_consequences": ",".join(sorted(kinds)),
            "observed_lengths_differ_in_consequence":
                len({comparable(c) for c in g[g.length_delta != 0].consequence_type}) > 1,
        })
    shares = pd.DataFrame(shares).fillna(0)
    shares.to_csv(out / "consequence_read_shares.tsv", sep="\t", index=False)

    # 5. one row per unique locus
    loci_out = []
    reg = regions.set_index(["chrom", "start"])
    for r, key, ts, contexts, ref_ok in loc_rows:
        xs = [txs[t] for t in ts]
        # canonical transcript of the panel's target gene (CHP2 label) first, then others
        canon = sorted((x for x in xs if x.is_canonical), key=lambda x: x.gene_symbol != r.gene)
        sym = sorted({x.gene_symbol for x in xs})
        ctx = sorted({c for c, _ in contexts.values()})
        ccx = contexts[canon[0].transcript_id] if canon else (("intergenic", "no_transcript") if not xs else ("", ""))
        loci_out.append({
            "locus_id": key, "panel_set": r.panel_set, "base": r.base, "length": r.length,
            "chp2_gene": r.gene, "ensembl_genes": ",".join(sym), "chp2_gene_confirmed": r.gene in sym,
            "n_transcripts": len(xs), "n_protein_coding": sum(x.biotype == "protein_coding" for x in xs),
            "canonical_transcript": canon[0].transcript_id if canon else "",
            "canonical_context": ccx[0], "canonical_status": ccx[1],
            "contexts_all_transcripts": ",".join(ctx),
            "context_differs_between_transcripts": len(ctx) > 1,
            "overlaps_several_genes": len(sym) > 1,
            "read_localisation_ambiguous_9bp": bool(reg.loc[(r.chrom, r.start), "ambiguous9"]),
            "reference_matches_fasta": ref_ok,
            "in_cds_any_transcript": "cds" in ctx,
            "in_cds_any_canonical": any(contexts[x.transcript_id][0] == "cds" for x in canon),
        })
    loci_df = pd.DataFrame(loci_out)
    loci_df.to_csv(out / "loci.tsv", sep="\t", index=False)
    val.to_csv(out / "cds_validation.tsv", sep="\t", index=False)

    # 6. comparison with Ensembl VEP on a representative set (every locus, +-1; CDS loci also +-2, +-3)
    vep_rows = []
    todo = {}
    if cfg.get("vep_compare"):
        for r, key, ts, contexts, ref_ok in loc_rows:
            if not ts:
                continue
            ks = [-1, 1] + ([-3, -2, 2, 3] if any(c == "cds" for c, _ in contexts.values()) else [])
            for k in ks:
                todo[(key, k)] = vcf(r.chrom, int(r.start), r.base, k, fetch)
        vres = ens.vep(sorted(set(todo.values())))
        ens.save()
        ours = table.set_index(["locus_id", "transcript_id", "length_delta"]).consequence_type
        status_of = {(k, t): st for (_, k, _, ctx, _) in loc_rows for t, (_, st) in ctx.items()}
        for (key, k), v in todo.items():
            for t in vres[v]:
                idx = (key, t["transcript_id"], k)
                if idx not in ours.index:
                    continue
                mine = ours.loc[idx]
                ok = status_of.get((key, t["transcript_id"])) in ("annotated", "splice_caveat")
                vep_rows.append({"locus_id": key, "length_delta": k, "vcf": v,
                                 "transcript_id": t["transcript_id"],
                                 "ours": mine, "vep": ",".join(t["terms"]),
                                 "ours_category": comparable(mine), "vep_category": comparable(t["terms"]),
                                 "agree": comparable(mine) == comparable(t["terms"]),
                                 "ours_determined": ok and mine != "not_determined"})
    vep_df = pd.DataFrame(vep_rows)
    vep_df.to_csv(out / "vep_comparison.tsv", sep="\t", index=False)

    elapsed = time.time() - t0
    reads_total = alleles.drop_duplicates(["chrom", "start"]).total_depth.sum()
    summary = summarise(loci_df, table, shares, val, vep_df, info, elapsed, reads_total, len(todo))
    summary.to_csv(out / "summary.tsv", sep="\t", index=False)
    try:
        figure(loci_df, table, out.parent / "figures/bio/01_biological_context.png")
    except Exception as e:          # a missing plotting library must not break the layer
        print(f"figure skipped: {e}", file=sys.stderr)
    return {"summary": summary, "elapsed": elapsed}


CONTEXT_LABEL = {"cds": "coding sequence (CDS)", "intron": "intron", "3utr": "3\u2032 UTR",
                 "5utr": "5\u2032 UTR", "noncoding_exon": "non-coding exon",
                 "exon_intron": "crosses exon/intron edge", "cds_boundary": "crosses CDS start/end",
                 "intergenic": "intergenic"}
CATEGORY_LABEL = {"frameshift": "frameshift", "inframe": "in-frame insertion/deletion",
                  "stop_gained": "stop gained", "intron": "intron", "splice_site": "splice site (\u00b12 bp)",
                  "splice_region": "splice region only", "3utr": "3\u2032 UTR", "5utr": "5\u2032 UTR",
                  "noncoding_exon": "non-coding exon", "other": "not determined"}


def figure(loci, table, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, teal, orange = "#18344a", "#00766d", "#ba5020"
    plt.rcParams.update({"font.size": 9, "text.color": ink, "axes.labelcolor": ink, "xtick.color": ink,
                         "ytick.color": ink, "axes.edgecolor": "#cad4dd", "axes.spines.top": False,
                         "axes.spines.right": False})
    own = table[table.is_canonical.eq(True) & table.gene_symbol.eq(table.chp2_gene)]
    alt = own[own.length_delta != 0]
    a = loci.canonical_context.map(CONTEXT_LABEL).value_counts().sort_values()
    b = alt.consequence_type.map(comparable).map(CATEGORY_LABEL).value_counts().sort_values()
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.6), gridspec_kw={"wspace": 0.75})
    for ax, ser, title, unit in [
        (axes[0], a, f"Location of {len(loci):,} complete homopolymers", "unique loci"),
        (axes[1], b, "What the observed length changes would do", "locus \u00d7 observed length change"),
    ]:
        cols = [orange if k.startswith(("coding", "frameshift")) else teal for k in ser.index]
        ax.barh(range(len(ser)), ser.values, color=cols, height=0.62)
        ax.set_yticks(range(len(ser)), ser.index)
        for i, v in enumerate(ser.values):
            ax.text(v + ser.max() * 0.015, i, f"{v}", va="center", fontsize=8.5)
        ax.set_xlim(0, ser.max() * 1.15)
        ax.set_xlabel(f"{unit} (canonical transcript of the panel gene)")
        ax.set_title(title, loc="left", fontweight="bold", fontsize=10.5)
    fig.text(0.01, -0.04, "Molecular consequence only: a frameshift is not evidence of a real variant "
             "(most of these length changes are sequencing noise) and not a clinical classification.",
             fontsize=8, color="#5a6b7a")
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)


def summarise(loci, table, shares, val, vep, info, elapsed, reads_total=0, requested=0) -> pd.DataFrame:
    can = table[table.is_canonical.eq(True) | table.transcript_id.eq("")]
    can_alt = can[can.length_delta != 0]
    compared = len(vep.drop_duplicates(["locus_id", "length_delta"])) if len(vep) else 0
    det = vep[vep.ours_determined] if len(vep) else vep
    s = [
        ("annotation", "source", "Ensembl GRCh37 REST, gene set " + info["genebuild_last_geneset_update"]),
        ("annotation", "assembly", info["assembly_name"]),
        ("units", "unique loci", len(loci)),
        ("units", "candidate lengths (locus x observed length incl. reference)",
         int(table.drop_duplicates(["locus_id", "length_delta"]).shape[0])),
        ("units", "transcript-specific annotations (locus x transcript x candidate)", len(table)),
        ("units", "locus x transcript pairs", len(shares)),
        ("localisation", "loci whose run matches hg19", int(loci.reference_matches_fasta.sum())),
        ("localisation", "loci inside >=1 Ensembl transcript", int((loci.n_transcripts > 0).sum())),
        ("localisation", "intergenic loci", int((loci.n_transcripts == 0).sum())),
        ("localisation", "loci overlapping several genes", int(loci.overlaps_several_genes.sum())),
        ("localisation", "loci whose context differs between transcripts",
         int(loci.context_differs_between_transcripts.sum())),
        ("localisation", "loci with ambiguous 9-bp read flanks (existing pipeline flag)",
         int(loci.read_localisation_ambiguous_9bp.sum())),
        ("localisation", "CHP2 gene label confirmed by Ensembl", int(loci.chp2_gene_confirmed.sum())),
        ("genes", "genes touched", int(table.loc[table.gene_id.ne(""), "gene_id"].nunique())),
        ("genes", "transcripts touched", int(table.loc[table.transcript_id.ne(""), "transcript_id"].nunique())),
        ("cds", "protein-coding transcripts rebuilt", len(val)),
        ("cds", "rebuilt CDS identical to Ensembl", int(val.cds_matches_ensembl.sum()) if len(val) else 0),
        ("cds", "translated protein identical to Ensembl", int(val.protein_matches_ensembl.sum()) if len(val) else 0),
        ("cds", "5'-incomplete CDS (identical after Ensembl's N padding; not interpreted)",
         int(val.matches_after_padding.sum()) if len(val) else 0),
        ("cds", "loci inside a CDS (any transcript)", int(loci.in_cds_any_transcript.sum())),
        ("cds", "loci inside the CDS of the panel gene's canonical transcript", int((loci.canonical_context == "cds").sum())),
        ("cds", "loci inside the CDS of any gene's canonical transcript", int(loci.in_cds_any_canonical.sum())),
        ("cds", "share of loci inside a canonical CDS (any gene)", round(float(loci.in_cds_any_canonical.mean()), 3)),
    ]
    for c, n in loci.canonical_context.value_counts().items():
        s.append(("context (canonical transcript)", c or "no canonical", int(n)))
    for c, n in loci.canonical_status.value_counts().items():
        s.append(("status (canonical transcript)", c or "no canonical", int(n)))
    s.append(("status", "loci where the canonical consequence cannot be determined",
              int(loci.canonical_status.isin(["crosses_exon_boundary", "cds_boundary", "incomplete_cds",
                                              "reference_mismatch"]).sum())))
    s.append(("status", "loci determined but next to a splice site (interpret with care)",
              int((loci.canonical_status == "splice_caveat").sum())))
    for c, n in can_alt.consequence_type.value_counts().items():
        s.append(("candidates: locus x canonical transcript x observed length change", c, int(n)))
    cs = shares[shares.is_canonical.eq(True)]
    s += [
        ("reads", "reads measured across all loci and samples (existing pipeline)", int(reads_total)),
        ("uncertainty", "loci where +-1 base gives a frameshift in a canonical CDS (any gene)",
         int(cs[cs.one_nt_change_is_frameshift & cs.genomic_context.eq("cds")].locus_id.nunique())),
        ("uncertainty", "loci whose plausible altered lengths (>=1% of reads) differ in consequence (canonical)",
         int(cs[cs.plausible_lengths_differ_in_consequence].locus_id.nunique())),
        ("uncertainty", "loci whose observed altered lengths (any read) differ in consequence (canonical)",
         int(cs[cs.observed_lengths_differ_in_consequence].locus_id.nunique())),
        ("vep", "requested locus x length changes", requested),
        ("vep", "locus x length changes with a transcript comparison", compared),
        ("vep", "locus x length changes without a transcript comparison", requested - compared),
        ("vep", "variant x transcript comparisons", len(vep)),
        ("vep", "comparisons where we give a consequence", len(det)),
        ("vep", "agreement on headline consequence", round(float(det.agree.mean()), 4) if len(det) else ""),
        ("runtime", "seconds (with warm cache)", round(elapsed, 1)),
    ]
    return pd.DataFrame(s, columns=["section", "metric", "value"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", default=str(CONFIG))
    ap.add_argument("--offline", action="store_true", help="use the cache only, no network")
    a = ap.parse_args(argv)
    cfg = load_cfg(a.config)
    if not cfg.get("enabled", True):
        print("bio annotation disabled in config; nothing to do", file=sys.stderr)
        return 0
    res = run(cfg, a.offline)
    print(res["summary"].to_string(index=False), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
