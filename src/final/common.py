"""Shared loaders and the key-number registry for the final analysis (read-only on existing results).

Every script in src/final/ reads existing tables under results/, writes only to results/final/ and
registers each reported number through `key()` so KEY_NUMBERS.tsv is generated, not typed by hand.
"""

import json
import matplotlib.pyplot as plt
from functools import cache
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"
OUT = RES / "final"
FIG = OUT / "figures"
OUT.mkdir(exist_ok=True, parents=True)
FIG.mkdir(exist_ok=True, parents=True)
KEYFILE = OUT / "key_numbers_parts.jsonl"
UNSTABLE = 0.05  # same threshold as src/ml/baseline.py


def key(kid, section, name, definition, numerator, denominator, value, source, repro, limitation):
    """Register one reported number (appends to a JSON-lines file keyed by id; last write wins)."""
    rec = dict(id=kid, section=section, metric=name, definition=definition, numerator=numerator,
               denominator=denominator, value=value, source=source, reproduce=repro, limitation=limitation)
    rows = {}
    if KEYFILE.exists():
        for line in KEYFILE.read_text().splitlines():
            r = json.loads(line)
            rows[r["id"]] = r
    rows[kid] = rec
    KEYFILE.write_text("\n".join(json.dumps(r, default=float) for r in rows.values()) + "\n")


@cache
def samples():
    """sample x locus (1,393 x 67): exact-flank counts."""
    s = pd.read_table(RES / "main/samples.tsv")
    s["sid"] = s["sample"].str.replace(r"^IonXpress_\d+-", "", regex=True).str.replace(r"_HS_v\d+$", "", regex=True)
    s["locus"] = s.chrom + ":" + s.start.astype(str)
    return s


@cache
def variants():
    """sample x locus x alternative length records with their final classes (158,306)."""
    v = pd.read_table(RES / "main/classification.tsv", low_memory=False)
    v["sid"] = v["sample"].str.replace(r"^IonXpress_\d+-", "", regex=True).str.replace(r"_HS_v\d+$", "", regex=True)
    v["locus"] = v.chrom + ":" + v.start.astype(str)
    return v


@cache
def regions():
    r = pd.read_table(RES / "main/regions.tsv")
    r["locus"] = r.chrom + ":" + r.start.astype(str)
    return r


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)


def savefig(fig, name):
    p = FIG / name
    with plt.rc_context({"svg.hashsalt":"alt"}):
        fig.savefig(p.with_suffix(".svg"), bbox_inches="tight", metadata={"Date":None})
    fig.savefig(p, dpi=300, bbox_inches="tight")
    return p
