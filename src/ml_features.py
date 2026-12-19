"""F9 · Ознаки контексту гомополімера — лише з послідовності, щоб модель працювала на новій панелі.

Усі ознаки рахуються однією функцією `features_from_sequence` з послідовності амплікона з запасом
по краях. Тому для навчання (hg19 + BED панелі) і для прогнозу (нова панель або довільна
послідовність) вони однакові за визначенням.

Глибину покриття навмисно не включено: для нової панелі її ще немає, а модель має відповісти
«де буде шум» до секвенування.
"""

import re

import numpy as np
import pandas as pd

BASES = "ACGT"
FLANK = 5  # сусідні бази з кожного боку як окремі категоріальні ознаки
PAD = 30  # скільки референсу брати за межами амплікона

CATEGORICAL = ["base"] + [f"l{i}" for i in range(1, FLANK + 1)] + [f"r{i}" for i in range(1, FLANK + 1)]
NUMERIC = [
    "length",
    "is_gc",
    "gc_10",
    "gc_25",
    "l1_eq_r1",
    "l_run2",
    "r_run2",
    "n_hp_20",
    "nearest_hp_dist",
    "nearest_hp_len",
    "dist_to_edge",
    "rel_pos",
    "amp_len",
    "amp_gc",
]
FEATURES = NUMERIC + CATEGORICAL


def _code(b: str) -> int:
    i = BASES.find(b)
    return i if i >= 0 else 4  # 4 = N / за межами послідовності


def _gc(s: str) -> float:
    s = s.replace("N", "")
    return (s.count("G") + s.count("C")) / len(s) if s else np.nan


def find_runs(seq: str, min_len: int) -> list[tuple[int, int, str]]:
    return [(m.start(), m.end(), m.group(1)) for m in re.finditer(rf"([ACGT])\1{{{min_len - 1},}}", seq)]


def features_from_sequence(seq: str, amp_start: int, amp_end: int, min_length: int = 4) -> pd.DataFrame:
    """Гомополімери (≥ min_length, що перекривають [amp_start, amp_end)) і їх ознаки.

    seq — послідовність амплікона з запасом по краях; amp_start/amp_end — межі вставки в seq.
    Координати start/end у результаті — відносно seq.
    """
    seq = seq.upper()
    short = find_runs(seq, 3)  # сусідні серії ≥ 3 — для ознак «тісноти»
    amp = seq[amp_start:amp_end]
    rows = []
    for s, e, b in find_runs(seq, min_length):
        if e <= amp_start or s >= amp_end:
            continue
        L = e - s
        left = seq[max(0, s - FLANK) : s].rjust(FLANK, "N")[::-1]  # l1 = найближча зліва
        right = seq[e : e + FLANK].ljust(FLANK, "N")
        ctx10 = seq[max(0, s - 10) : s] + seq[e : e + 10]
        ctx25 = seq[max(0, s - 25) : s] + seq[e : e + 25]
        others = [(os_, oe, ob) for os_, oe, ob in short if (os_, oe) != (s, e)]
        dists = [max(os_ - e, s - oe) for os_, oe, _ in others]
        near = [i for i, d in enumerate(dists) if d <= 20]
        j = int(np.argmin(dists)) if dists else None
        center = (s + e) / 2
        rec = {
            "start": s,
            "end": e,
            "base": _code(b),
            "length": L,
            "is_gc": int(b in "GC"),
            "gc_10": _gc(ctx10),
            "gc_25": _gc(ctx25),
            "l1_eq_r1": int(left[0] == right[0]),
            # дві однакові бази одразу за серією (напр. AAAAA|GG) — типовий контекст «carry-forward» Ion
            "l_run2": int(left[0] == left[1] != "N"),
            "r_run2": int(right[0] == right[1] != "N"),
            "n_hp_20": len(near),
            "nearest_hp_dist": dists[j] if j is not None else 99,
            "nearest_hp_len": others[j][1] - others[j][0] if j is not None else 0,
            "dist_to_edge": min(s - amp_start, amp_end - e),
            "rel_pos": (center - amp_start) / max(amp_end - amp_start, 1),
            "amp_len": amp_end - amp_start,
            "amp_gc": _gc(amp),
        }
        for i in range(FLANK):
            rec[f"l{i + 1}"] = _code(left[i])
            rec[f"r{i + 1}"] = _code(right[i])
        rows.append(rec)
    return pd.DataFrame(rows, columns=["start", "end", *FEATURES])


def panel_features(panel: pd.DataFrame, fetch, min_length: int = 4) -> pd.DataFrame:
    """Ознаки для всіх ампліконів панелі. fetch(chrom, start, end) -> послідовність hg19."""
    parts = []
    for a in panel.itertuples():
        lo = max(0, a.start - PAD)
        seq = fetch(a.chrom, lo, a.end + PAD)
        f = features_from_sequence(seq, a.start - lo, a.end - lo, min_length)
        if f.empty:
            continue
        f["start"] += lo
        f["end"] += lo
        f.insert(0, "chrom", a.chrom)
        f.insert(1, "amplicon_id", a.amplicon_id)
        parts.append(f)
    df = pd.concat(parts, ignore_index=True)
    # гомополімер у двох ампліконах, що перекриваються, — лишаємо той, де він далі від краю
    df = df.sort_values("dist_to_edge", ascending=False).drop_duplicates(["chrom", "start", "end"])
    return df.sort_values(["chrom", "start"]).reset_index(drop=True)


# --- ознаки в напрямку читання (окремо для кожного ланцюга) ---------------------------------------
# Помилка Ion Torrent залежить від того, що відбувається з ридом ДО гомополімера в напрямку читання:
# які бази й потоки передували серії і як далеко вона від початку рида (фазування накопичується).
# Прямий рид починається на лівому краю вставки, зворотний — на правому (праймери обрізано).
# Шум на двох ланцюгах того самого 4-мера майже не корелює (Spearman −0.02), тому симетричні ознаки
# принципово не можуть його пояснити.

_RC = str.maketrans("ACGTN", "TGCAN")

STRAND_CATEGORICAL = ["base"] + [f"up{i}" for i in range(1, FLANK + 1)] + [f"dn{i}" for i in range(1, FLANK + 1)]
STRAND_BASE = [
    "length", "is_gc", "gc_10", "gc_25", "up_run2", "dn_run2",
    "up_hp_dist", "up_hp_len", "dn_hp_dist", "dn_hp_len", "amp_len", "amp_gc",
]
STRAND_POSITION = ["pos_in_read", "dist_to_read_end"]
STRAND_FLOW = ["flow_index", "flow_gap_before", "flow_gap_after"]


def revcomp(s: str) -> str:
    return s.translate(_RC)[::-1]


def simulate_flows(seq: str, flow_order: str) -> list[int]:
    """Номер потоку, на якому читається кожна серія послідовності (як у потоковій грамі Ion)."""
    flows, f, n = [], 0, len(flow_order)
    i = 0
    while i < len(seq):
        b = seq[i]
        j = i
        while j < len(seq) and seq[j] == b:
            j += 1
        if b in BASES:
            while flow_order[f % n] != b:
                f += 1
            flows.append(f)
            f += 1
        else:
            flows.append(f)
        i = j
    return flows


def _read_direction_rows(rseq: str, read_start: int, read_end: int, min_length: int, flow_order: str) -> list[dict]:
    short = find_runs(rseq, 3)
    amp = rseq[read_start:read_end]
    # потоки від початку рида: серії послідовності [read_start, кінець)
    tail = rseq[read_start:]
    run_starts = [m.start() + read_start for m in re.finditer(r"(.)\1*", tail)]
    flows = simulate_flows(tail, flow_order)
    flow_at = dict(zip(run_starts, flows))
    rows = []
    for s, e, b in find_runs(rseq, min_length):
        if e <= read_start or s >= read_end:
            continue
        up = rseq[max(0, s - FLANK) : s].rjust(FLANK, "N")[::-1]
        dn = rseq[e : e + FLANK].ljust(FLANK, "N")
        before = [(os_, oe) for os_, oe, _ in short if oe <= s]
        after = [(os_, oe) for os_, oe, _ in short if os_ >= e]
        ub = max(before, key=lambda x: x[1]) if before else None
        da = min(after, key=lambda x: x[0]) if after else None
        rs = max(s, read_start)  # серія, що перетинає край, починається для рида на краю
        f_hp = flow_at.get(rs)
        prev_runs = [p for p in run_starts if p < rs]
        next_runs = [p for p in run_starts if p >= e]
        rec = {
            "s": s, "e": e, "base": _code(b), "length": e - s, "is_gc": int(b in "GC"),
            "gc_10": _gc(rseq[max(0, s - 10) : s] + rseq[e : e + 10]),
            "gc_25": _gc(rseq[max(0, s - 25) : s] + rseq[e : e + 25]),
            "up_run2": int(up[0] == up[1] != "N"), "dn_run2": int(dn[0] == dn[1] != "N"),
            "up_hp_dist": s - ub[1] if ub else 99, "up_hp_len": ub[1] - ub[0] if ub else 0,
            "dn_hp_dist": da[0] - e if da else 99, "dn_hp_len": da[1] - da[0] if da else 0,
            "amp_len": read_end - read_start, "amp_gc": _gc(amp),
            "pos_in_read": s - read_start, "dist_to_read_end": read_end - e,
            "flow_index": f_hp if f_hp is not None else -1,
            "flow_gap_before": f_hp - flow_at[prev_runs[-1]] - 1 if f_hp is not None and prev_runs else -1,
            "flow_gap_after": flow_at[next_runs[0]] - f_hp - 1 if f_hp is not None and next_runs else -1,
        }
        for i in range(FLANK):
            rec[f"up{i + 1}"] = _code(up[i])
            rec[f"dn{i + 1}"] = _code(dn[i])
        rows.append(rec)
    return rows


def strand_features(seq: str, amp_start: int, amp_end: int, min_length: int, flow_order: str) -> pd.DataFrame:
    """Два рядки на гомополімер: strand=fwd (ознаки як є) і strand=rev (обернений комплемент).

    start/end — координати серії в seq (однакові для обох ланцюгів), щоб зіставити з каталогом.
    """
    seq = seq.upper()
    n = len(seq)
    fwd = pd.DataFrame(_read_direction_rows(seq, amp_start, amp_end, min_length, flow_order))
    rev = pd.DataFrame(_read_direction_rows(revcomp(seq), n - amp_end, n - amp_start, min_length, flow_order))
    if fwd.empty:
        return pd.DataFrame()
    fwd["start"], fwd["end"], fwd["strand"] = fwd.s, fwd.e, "fwd"
    rev["start"], rev["end"], rev["strand"] = n - rev.e, n - rev.s, "rev"
    out = pd.concat([fwd, rev], ignore_index=True).drop(columns=["s", "e"])
    out["is_rev"] = (out.strand == "rev").astype(int)
    return out


def panel_strand_features(panel: pd.DataFrame, fetch, min_length: int, flow_order: str) -> pd.DataFrame:
    parts = []
    for a in panel.itertuples():
        lo = max(0, a.start - PAD)
        seq = fetch(a.chrom, lo, a.end + PAD)
        f = strand_features(seq, a.start - lo, a.end - lo, min_length, flow_order)
        if f.empty:
            continue
        f["start"] += lo
        f["end"] += lo
        f.insert(0, "chrom", a.chrom)
        f.insert(1, "amplicon_id", a.amplicon_id)
        parts.append(f)
    df = pd.concat(parts, ignore_index=True)
    df["edge"] = df[["pos_in_read", "dist_to_read_end"]].min(axis=1)
    df = df.sort_values("edge", ascending=False).drop_duplicates(["chrom", "start", "end", "strand"])
    return df.drop(columns="edge").sort_values(["chrom", "start", "strand"]).reset_index(drop=True)
