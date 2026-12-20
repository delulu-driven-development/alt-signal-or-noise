"""Rich, strictly sequence-only feature engineering for Ion Torrent homopolymer noise prediction.

Every feature is computed SOLELY from the reference genome (hg19) and amplicon BED coordinates,
so it is 100% applicable to brand-new sequencing panels before sequencing.
"""

from functools import cache
import math
import re

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from src.ml_v2.protocol import ROOT, load_dataset

BASES = "ACGT"
RC = str.maketrans("ACGTN", "TGCAN")
FLOW_ORDER = "TACGTACGTCTGAGCATCGATCGATGTACAGC"  # standard 32-flow Ion S5/Chef order

# SantaLucia (1998) nearest-neighbor unified DNA duplex deltaG (kcal/mol at 37C)
NN_DG = {
    "AA": -1.00, "TT": -1.00, "AT": -0.88, "TA": -0.58,
    "CA": -1.45, "TG": -1.45, "GT": -1.44, "AC": -1.44,
    "CT": -1.28, "AG": -1.28, "GA": -1.30, "TC": -1.30,
    "CG": -2.17, "GC": -2.24, "GG": -1.84, "CC": -1.84,
}


def revcomp(s: str) -> str:
    return s.translate(RC)[::-1]


def bcode(b: str) -> int:
    i = BASES.find(b)
    return i if i >= 0 else 4


def gc_frac(s: str) -> float:
    s = s.replace("N", "")
    return (s.count("G") + s.count("C")) / len(s) if s else 0.5


def gc_skew(s: str) -> float:
    g, c = s.count("G"), s.count("C")
    return (g - c) / (g + c) if (g + c) > 0 else 0.0


def at_skew(s: str) -> float:
    a, t = s.count("A"), s.count("T")
    return (a - t) / (a + t) if (a + t) > 0 else 0.0


def shannon_entropy(s: str, k: int = 1) -> float:
    if len(s) < k:
        return 0.0
    counts = {}
    for i in range(len(s) - k + 1):
        km = s[i : i + k]
        counts[km] = counts.get(km, 0) + 1
    tot = sum(counts.values())
    return -sum((v / tot) * math.log2(v / tot) for v in counts.values())


def duplex_dg(s: str) -> float:
    if len(s) < 2:
        return 0.0
    vals = [NN_DG.get(s[i : i + 2], -1.3) for i in range(len(s) - 1)]
    return float(np.mean(vals))


def max_hairpin_stem(seq: str, min_loop: int = 3, max_loop: int = 12) -> int:
    """Longest complementary stem (reverse-complement match) inside a local window."""
    n = len(seq)
    best = 0
    for stem in range(4, 10):
        found = False
        for i in range(n - 2 * stem - min_loop + 1):
            sub = seq[i : i + stem]
            rc = revcomp(sub)
            lo = i + stem + min_loop
            hi = min(n, i + stem + max_loop + stem)
            if rc in seq[lo:hi]:
                best = stem
                found = True
                break
        if not found:
            break
    return best


def simulate_flowgram(seq: str, flow_order: str = FLOW_ORDER):
    """Return run_starts, run_lens, run_bases, run_flows for Ion Torrent flow simulation."""
    run_starts, run_lens, run_bases, run_flows = [], [], [], []
    f, n_fo = 0, len(flow_order)
    i, n = 0, len(seq)
    while i < n:
        b = seq[i]
        j = i
        while j < n and seq[j] == b:
            j += 1
        if b in BASES:
            while flow_order[f % n_fo] != b:
                f += 1
            run_starts.append(i)
            run_lens.append(j - i)
            run_bases.append(b)
            run_flows.append(f)
            f += 1
        i = j
    return run_starts, run_lens, run_bases, run_flows


def build_strand_features_for_amplicon(seq: str, amp_start: int, amp_end: int, targets: list[tuple[int, int, str, str]]):
    """Compute read-direction features for fwd and rev strands of target homopolymers in one amplicon.

    targets: list of (rel_s, rel_e, hp_id_ml, base) relative to seq.
    """
    n = len(seq)
    rows = []
    for strand in ("fwd", "rev"):
        if strand == "fwd":
            rseq = seq
            rs_amp, re_amp = amp_start, amp_end
            tlist = [(s, e, hid, b) for s, e, hid, b in targets]
        else:
            rseq = revcomp(seq)
            rs_amp, re_amp = n - amp_end, n - amp_start
            tlist = [(n - e, n - s, hid, b.translate(RC)) for s, e, hid, b in targets]

        amp_seq = rseq[rs_amp:re_amp]
        amp_len = re_amp - rs_amp
        amp_gc = gc_frac(amp_seq)
        amp_gc_skew = gc_skew(amp_seq)

        # Flowgram simulation from amplicon start
        r_starts, r_lens, r_bases, r_flows = simulate_flowgram(amp_seq)
        # Map relative-to-rseq run start -> index in flowgram arrays
        idx_map = {rs_amp + p: k for k, p in enumerate(r_starts)}
        # All homopolymers >= 3 inside amplicon
        hps = [(rs_amp + p, rs_amp + p + l, l, b) for p, l, b in zip(r_starts, r_lens, r_bases) if l >= 3]
        # Cumulative upstream phasing proxy
        cum_hp_bases = np.cumsum([l if l >= 3 else 0 for l in r_lens])
        cum_hp_sq = np.cumsum([l * l if l >= 3 else 0 for l in r_lens])
        cum_hp_cnt = np.cumsum([1 if l >= 3 else 0 for l in r_lens])

        for s, e, hid, b in tlist:
            L = e - s
            # Flanking sequences (read direction: up is 5'->3' before run, dn is 5'->3' after run)
            up15 = rseq[max(0, s - 15) : s].rjust(15, "N")
            dn15 = rseq[e : e + 15].ljust(15, "N")
            up10, dn10 = up15[-10:], dn15[:10]
            up5, dn5 = up15[-5:], dn15[:5]
            up_rev = up15[::-1]  # up_rev[0] = immediate upstream base (up1)

            # Flowgram features
            k = idx_map.get(s, -1)
            f_hp = r_flows[k] if k >= 0 else -1
            f_gap_prev = (f_hp - r_flows[k - 1] - 1) if k > 0 else -1
            f_gap_next = (r_flows[k + 1] - f_hp - 1) if (0 <= k < len(r_flows) - 1) else -1
            prev_run_len = r_lens[k - 1] if k > 0 else 0
            next_run_len = r_lens[k + 1] if (0 <= k < len(r_lens) - 1) else 0
            prev2_run_len = r_lens[k - 2] if k > 1 else 0
            next2_run_len = r_lens[k + 2] if (0 <= k < len(r_lens) - 2) else 0

            # Same-base carry-forward / incomplete-extension distance (bases & flows since last same base!)
            prev_same_dist, prev_same_len, prev_same_flows = 99, 0, 99
            next_same_dist, next_same_len, next_same_flows = 99, 0, 99
            if k >= 0:
                for p in range(k - 1, -1, -1):
                    if r_bases[p] == b:
                        prev_same_dist = r_starts[k] - (r_starts[p] + r_lens[p])
                        prev_same_len = r_lens[p]
                        prev_same_flows = f_hp - r_flows[p]
                        break
                for p in range(k + 1, len(r_bases)):
                    if r_bases[p] == b:
                        next_same_dist = r_starts[p] - (r_starts[k] + r_lens[k])
                        next_same_len = r_lens[p]
                        next_same_flows = r_flows[p] - f_hp
                        break

            # Upstream / downstream homopolymer crowding
            before = [(hs, he, hl) for hs, he, hl, _ in hps if he <= s]
            after = [(hs, he, hl) for hs, he, hl, _ in hps if hs >= e]
            ub = max(before, key=lambda x: x[1]) if before else None
            da = min(after, key=lambda x: x[0]) if after else None

            # Cumulative phasing before this run
            up_phasing_bases = int(cum_hp_bases[k - 1]) if k > 0 else 0
            up_phasing_sq = int(cum_hp_sq[k - 1]) if k > 0 else 0
            up_phasing_cnt = int(cum_hp_cnt[k - 1]) if k > 0 else 0

            # Local base composition, skew, thermodynamics, complexity, hairpin
            win10 = up10 + dn10
            win20 = up15 + dn15
            local_with_hp = up10 + rseq[s:e] + dn10

            # Base fractions in up5, dn5, up10, dn10
            rec = {
                "hp_id_ml": hid,
                "strand": strand,
                "is_rev": int(strand == "rev"),
                "length": L,
                "base": bcode(b),
                "base_str": b,
                "is_C": int(b == "C"),
                "is_G": int(b == "G"),
                "is_T": int(b == "T"),
                "is_A": int(b == "A"),
                "is_gc": int(b in "GC"),
                "is_purine": int(b in "AG"),
                # Position in read / amplicon
                "pos_in_read": s - rs_amp,
                "dist_to_read_end": re_amp - e,
                "rel_pos_read": (s - rs_amp) / max(amp_len, 1),
                "min_edge_dist": min(s - rs_amp, re_amp - e),
                "amp_len": amp_len,
                "amp_gc": amp_gc,
                "amp_gc_skew": amp_gc_skew,
                # Flowgram & CAFIE phasing
                "flow_index": f_hp,
                "flow_phase_mod4": f_hp % 4 if f_hp >= 0 else -1,
                "flow_gap_before": f_gap_prev,
                "flow_gap_after": f_gap_next,
                "prev_run_len": prev_run_len,
                "next_run_len": next_run_len,
                "prev2_run_len": prev2_run_len,
                "next2_run_len": next2_run_len,
                "up_run2": int(prev_run_len >= 2),
                "dn_run2": int(next_run_len >= 2),
                "prev_same_dist": prev_same_dist,
                "prev_same_len": prev_same_len,
                "prev_same_flows": prev_same_flows,
                "next_same_dist": next_same_dist,
                "next_same_len": next_same_len,
                "next_same_flows": next_same_flows,
                "up_phasing_bases": up_phasing_bases,
                "up_phasing_sq": up_phasing_sq,
                "up_phasing_cnt": up_phasing_cnt,
                # Crowding
                "up_hp_dist": (s - ub[1]) if ub else 99,
                "up_hp_len": ub[2] if ub else 0,
                "dn_hp_dist": (da[0] - e) if da else 99,
                "dn_hp_len": da[2] if da else 0,
                "n_hp_up20": sum(1 for hs, he, _, _ in hps if 0 <= s - he <= 20),
                "n_hp_dn20": sum(1 for hs, he, _, _ in hps if 0 <= hs - e <= 20),
                # Local GC, skew, thermodynamics, complexity, hairpin
                "gc_up5": gc_frac(up5),
                "gc_dn5": gc_frac(dn5),
                "gc_up10": gc_frac(up10),
                "gc_dn10": gc_frac(dn10),
                "gc_10": gc_frac(win10),
                "gc_15": gc_frac(win20),
                "gc_diff_dn_up10": gc_frac(dn10) - gc_frac(up10),
                "gc_skew_up10": gc_skew(up10),
                "gc_skew_dn10": gc_skew(dn10),
                "at_skew_up10": at_skew(up10),
                "at_skew_dn10": at_skew(dn10),
                "dg_up10": duplex_dg(up10),
                "dg_dn10": duplex_dg(dn10),
                "dg_local": duplex_dg(local_with_hp),
                "dg_diff": duplex_dg(dn10) - duplex_dg(up10),
                "ent1_up10": shannon_entropy(up10, 1),
                "ent1_dn10": shannon_entropy(dn10, 1),
                "ent2_local": shannon_entropy(local_with_hp, 2),
                "hairpin_local": max_hairpin_stem(local_with_hp),
                # Base counts of same base in flanks (carry-forward / misalignment risk)
                "same_base_up5": up5.count(b),
                "same_base_dn5": dn5.count(b),
                "same_base_up10": up10.count(b),
                "same_base_dn10": dn10.count(b),
                "c_frac_up10": up10.count("C") / 10.0,
                "g_frac_up10": up10.count("G") / 10.0,
                "c_frac_dn10": dn10.count("C") / 10.0,
                "g_frac_dn10": dn10.count("G") / 10.0,
                # Boundary equality & symmetry
                "up1_eq_dn1": int(up_rev[0] == dn15[0]),
                "up1_comp_b": int(up_rev[0] == b.translate(RC)),
                "dn1_comp_b": int(dn15[0] == b.translate(RC)),
                # Exact flanking sequence strings (for k-mer / motif encoders & CatBoost categoricals!)
                "up5_seq": up5,
                "dn5_seq": dn5,
                "up10_seq": up10,
                "dn10_seq": dn10,
                "motif_up1_b_dn1": up_rev[0] + b + dn15[0],
                "motif_b_dn2": b + dn15[:2],
                "motif_up2_b": up5[-2:] + b,
                "motif_b_dn3": b + dn15[:3],
                "motif_up3_b": up5[-3:] + b,
                "motif_up2_b_dn2": up5[-2:] + b + dn15[:2],
            }
            for i in range(6):
                rec[f"up{i+1}"] = bcode(up_rev[i])
                rec[f"dn{i+1}"] = bcode(dn15[i])
            rows.append(rec)
    return rows


@cache
def build_all_strand_features() -> pd.DataFrame:
    """Build the complete (2,784 rows = 1,392 loci x 2 strands) sequence-only feature table."""
    df = load_dataset()
    bed = pd.read_table(
        ROOT / "data/OncoPanel_Hotspot_210_Designed.bed",
        skiprows=1, header=None, names=["chrom", "start", "end", "amplicon_id", "score", "info"],
    )
    amp_map = bed.set_index("amplicon_id")[["chrom", "start", "end"]].to_dict("index")
    PAD = 30
    all_rows = []
    with Fasta(str(ROOT / "data/hg19.fasta"), as_raw=True, sequence_always_upper=True) as fa:
        for amp_id, grp in df.groupby("amplicon_id"):
            a = amp_map[amp_id]
            lo = max(0, a["start"] - PAD)
            seq = fa[a["chrom"]][lo : a["end"] + PAD]
            targets = [(int(r.start) - lo, int(r.end) - lo, r.hp_id_ml, r.base) for r in grp.itertuples()]
            all_rows.extend(build_strand_features_for_amplicon(seq, a["start"] - lo, a["end"] - lo, targets))
    feat = pd.DataFrame(all_rows)
    # Merge amplicon_id for grouping
    feat = feat.merge(df[["hp_id_ml", "amplicon_id", "noise_tumor", "noise_blood", "y"]], on="hp_id_ml", how="left")
    return feat.sort_values(["hp_id_ml", "strand"]).reset_index(drop=True)


if __name__ == "__main__":
    t0 = pd.Timestamp.now()
    f = build_all_strand_features()
    print(f"Built {f.shape} strand feature table in {(pd.Timestamp.now()-t0).total_seconds():.2f}s")
    print("Numeric cols:", len(f.select_dtypes(include=[np.number]).columns))
    print("String/motif cols:", [c for c in f.columns if f[c].dtype == object])
