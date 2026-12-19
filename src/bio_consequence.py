"""Transcript-aware consequence of a homopolymer length change (pure functions, no I/O).

Coordinates: genomic positions are 1-based inclusive (Ensembl convention); transcript
indices are 0-based into the spliced transcript sequence written 5'->3' in the
direction of transcription. The CDS is rebuilt from the reference genome exon by exon
(intron sequence never enters it), so codons that span an exon junction are handled
by construction; the reading frame comes from the annotated translation start, never
from searching for an ATG.

A homopolymer length change has the same resulting sequence wherever inside the run
the extra or missing base is placed, so the consequence does not depend on indel
placement (left- or right-alignment) as long as the whole run sits in one exon.
"""

from __future__ import annotations

from dataclasses import dataclass, field

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AMINO[16 * i + 4 * j + k]
         for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}

SPLICE_INTRON = 8   # intronic bases next to an exon that count as splice region (SO)
SPLICE_EXON = 3     # exonic bases next to an intron that count as splice region (SO)
ESSENTIAL = 2       # intronic bases 1-2: splice donor / acceptor site


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def translate(seq: str, to_stop: bool = True) -> tuple[str, bool]:
    """Amino acids until the first stop (exclusive). Returns (protein, stop_found)."""
    out = []
    for i in range(0, len(seq) - 2, 3):
        aa = CODON.get(seq[i:i + 3].upper(), "X")
        if aa == "*" and to_stop:
            return "".join(out), True
        out.append(aa)
    return "".join(out), False


@dataclass
class Transcript:
    transcript_id: str
    gene_id: str
    gene_symbol: str
    biotype: str
    chrom: str
    strand: int                               # +1 / -1
    exons: list[tuple[int, int]]              # genomic 1-based inclusive, any order
    coding: tuple[int, int] | None = None     # genomic low/high of the CDS incl. stop
    is_canonical: bool = False
    tags: list[str] = field(default_factory=list)
    # filled by build()
    seq: str = ""
    gpos: list[int] = field(default_factory=list)   # transcript index -> genomic position
    cds_start: int | None = None                    # transcript index of CDS first base
    cds_end: int | None = None                      # transcript index of CDS last base (incl.)
    cds_problems: list[str] = field(default_factory=list)

    def build(self, fetch) -> "Transcript":
        """fetch(chrom, start1, end1) -> genomic + strand sequence."""
        order = sorted(self.exons, key=lambda e: e[0], reverse=self.strand < 0)
        self.exons = order
        parts, gpos = [], []
        for s, e in order:
            seg = fetch(self.chrom, s, e).upper()
            if self.strand > 0:
                parts.append(seg)
                gpos.extend(range(s, e + 1))
            else:
                parts.append(revcomp(seg))
                gpos.extend(range(e, s - 1, -1))
        self.seq, self.gpos = "".join(parts), gpos
        if self.coding:
            idx = {g: i for i, g in enumerate(gpos)}
            lo, hi = self.coding
            a, b = idx.get(lo), idx.get(hi)
            if a is None or b is None:
                self.cds_problems.append("coding bounds not in exons")
            else:
                self.cds_start, self.cds_end = min(a, b), max(a, b)
                cds = self.cds
                if len(cds) % 3:
                    self.cds_problems.append("CDS length not a multiple of 3")
                if not cds.startswith("ATG"):
                    self.cds_problems.append("no ATG at CDS start")
                prot, stop = translate(cds)
                if not stop or len(prot) != len(cds) // 3 - 1:
                    self.cds_problems.append("no stop codon at CDS end / internal stop")
        return self

    @property
    def cds(self) -> str:
        return self.seq[self.cds_start:self.cds_end + 1] if self.cds_start is not None else ""

    @property
    def coding_ok(self) -> bool:
        return self.cds_start is not None and not self.cds_problems


# ---------------------------------------------------------------------------- location
@dataclass
class Location:
    context: str              # cds / 5utr / 3utr / noncoding_exon / intron / exon_intron / outside
    terms: list[str]          # SO terms that hold for ANY length change at this run
    status: str               # annotated / splice_caveat / crosses_exon_boundary / cds_boundary / ...
    a: int | None = None      # transcript index of the run (half-open), if exonic
    b: int | None = None


def _intron_flanks(tx: Transcript):
    """Internal introns as (low, high, donor_side_low) genomic, 1-based inclusive."""
    ex = sorted(tx.exons)
    out = []
    for (s1, e1), (s2, e2) in zip(ex, ex[1:]):
        out.append((e1 + 1, s2 - 1))
    return ex, out


def locate(tx: Transcript, g1: int, g2: int) -> Location:
    """Where the run [g1, g2] (genomic, 1-based inclusive) lies in this transcript."""
    exons, introns = _intron_flanks(tx)
    in_exon = [any(s <= p <= e for s, e in exons) for p in range(g1, g2 + 1)]
    t_lo, t_hi = exons[0][0], exons[-1][1]
    if g2 < t_lo or g1 > t_hi or (g1 < t_lo or g2 > t_hi):
        return Location("outside", [], "partially_outside_transcript")
    terms, status = [], "annotated"
    # splice proximity (internal boundaries only)
    for lo, hi in introns:
        # donor is at the 5' end of the intron in transcription direction
        five, three = (lo, hi) if tx.strand > 0 else (hi, lo)
        for p in range(g1, g2 + 1):
            if lo <= p <= hi:
                d = min(abs(p - five), abs(p - three)) + 1      # 1 = first intronic base
                if d <= ESSENTIAL:
                    terms.append("splice_donor_variant" if abs(p - five) + 1 == d else "splice_acceptor_variant")
                elif d <= SPLICE_INTRON:
                    terms.append("splice_region_variant")
        # exonic bases next to this intron
        for p in range(g1, g2 + 1):
            if (lo - SPLICE_EXON <= p < lo) or (hi < p <= hi + SPLICE_EXON):
                terms.append("splice_region_variant")
    terms = sorted(set(terms))
    if terms:
        status = "splice_caveat"
    if all(in_exon):
        idx = [tx.gpos.index(p) for p in range(g1, g2 + 1)]
        a, b = min(idx), max(idx) + 1
        if b - a != len(idx):
            return Location("exon_intron", terms, "crosses_exon_boundary")
        if not tx.coding:
            return Location("noncoding_exon", terms or [], status, a, b)
        if tx.cds_start is None:
            return Location("cds_unknown", terms, "incomplete_cds", a, b)
        if b <= tx.cds_start:
            ctx = "5utr"
        elif a > tx.cds_end:
            ctx = "3utr"
        elif a >= tx.cds_start and b - 1 <= tx.cds_end:
            ctx = "cds"
        else:
            return Location("cds_boundary", terms, "cds_boundary", a, b)
        if ctx == "cds" and not tx.coding_ok:
            status = "incomplete_cds"
        return Location(ctx, terms, status, a, b)
    if not any(in_exon):
        return Location("intron", terms, status)
    return Location("exon_intron", terms, "crosses_exon_boundary")


# ------------------------------------------------------------------------- consequence
CONTEXT_TERM = {"5utr": "5_prime_UTR_variant", "3utr": "3_prime_UTR_variant",
                "intron": "intron_variant", "noncoding_exon": "non_coding_transcript_exon_variant"}


def consequence(tx: Transcript, loc: Location, base_genomic: str, ref_len: int, delta: int) -> dict:
    """Consequence of changing the run length from ref_len to ref_len + delta."""
    r = {"length_delta": delta, "reference_length": ref_len, "candidate_length": ref_len + delta,
         "is_frameshift": False, "premature_stop": False, "start_lost": False, "stop_lost": False,
         "cds_position": "", "reading_frame": "", "protein_position": "",
         "reference_codon": "", "alternative_codon": "", "reference_amino_acid": "",
         "alternative_amino_acid": "", "first_changed_aa": "", "alt_protein_length": "",
         "ref_protein_length": "", "new_stop_aa_position": "", "aa_to_ref_stop": "",
         "no_stop_in_transcript": False}
    if delta == 0:
        r["consequence_type"] = "no_change"
        return r
    if loc.context == "cds" and loc.status in ("annotated", "splice_caveat"):
        r.update(_coding(tx, loc.a, loc.b, base_genomic, ref_len, delta))
        terms = r.pop("_terms")
    elif loc.context in CONTEXT_TERM:
        terms = [CONTEXT_TERM[loc.context]]
    else:
        terms = []          # exon_intron / cds_boundary / incomplete / outside: no simplified call
    r["consequence_type"] = ",".join(terms + [t for t in loc.terms if t not in terms]) or "not_determined"
    return r


def _coding(tx: Transcript, a: int, b: int, base_genomic: str, ref_len: int, delta: int) -> dict:
    base = base_genomic if tx.strand > 0 else revcomp(base_genomic)
    s = tx.cds_start
    alt_seq = tx.seq[:a] + base * (ref_len + delta) + tx.seq[b:]
    ref_prot, _ = translate(tx.seq[s:])
    alt_prot, alt_stop = translate(alt_seq[s:])
    c0 = s + ((a - s) // 3) * 3                       # first codon touched by the run
    c1 = s + -(-(b - s) // 3) * 3                     # end of last codon touched
    alt_span = (c1 - c0) + delta
    alt_end = c0 + -(-alt_span // 3) * 3 if alt_span > 0 else c0 + 3
    ref_cod, alt_cod = tx.seq[c0:c1], alt_seq[c0:alt_end]
    first = next((i for i, (x, y) in enumerate(zip(ref_prot, alt_prot)) if x != y),
                 min(len(ref_prot), len(alt_prot)))
    out = {
        "cds_position": f"{a - s + 1}-{b - s}",
        "reading_frame": (a - s) % 3,                  # codon position of the run's first base (0-2)
        "protein_position": f"{(c0 - s) // 3 + 1}-{(c1 - s) // 3}",
        "reference_codon": ref_cod, "alternative_codon": alt_cod,
        "reference_amino_acid": translate(ref_cod, False)[0],
        "alternative_amino_acid": translate(alt_cod, False)[0],
        "ref_protein_length": len(ref_prot), "alt_protein_length": len(alt_prot),
        "first_changed_aa": first + 1 if alt_prot != ref_prot else "",
        "no_stop_in_transcript": not alt_stop,
    }
    terms = []
    start_hit = a < s + 3
    stop_hit = b > tx.cds_end - 2
    if delta % 3:
        out["is_frameshift"] = True
        terms.append("frameshift_variant")
    else:
        terms.append("inframe_insertion" if delta > 0 else "inframe_deletion")
    if alt_stop:
        out["new_stop_aa_position"] = len(alt_prot) + 1
        out["aa_to_ref_stop"] = len(ref_prot) - len(alt_prot)    # >0: stops earlier than reference
        out["premature_stop"] = len(alt_prot) < len(ref_prot) + (delta // 3 if not delta % 3 else 0)
        if not delta % 3 and out["premature_stop"]:
            terms.insert(0, "stop_gained")
    if start_hit and not alt_seq[s:s + 3] == "ATG":
        out["start_lost"] = True
        terms.insert(0, "start_lost")
    if stop_hit and (not alt_stop or len(alt_prot) > len(ref_prot) + max(delta // 3, 0)):
        out["stop_lost"] = True
        terms.insert(0, "stop_lost")
    out["_terms"] = terms
    return out
