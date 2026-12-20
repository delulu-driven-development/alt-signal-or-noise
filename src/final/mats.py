"""Locus x sample matrices built from results/main/samples.tsv (shared by s4-s7)."""

import numpy as np
import pandas as pd

from src.final.common import regions, samples

S, R = samples(), regions()
loci = R[["locus", "length", "gene", "base", "region_category", "amplicon_id", "chrom", "start", "end"]].reset_index(drop=True)
L = {l: i for i, l in enumerate(loci.locus)}
sids = sorted(S.sid.unique())
sidx = {s: i for i, s in enumerate(sids)}
tissue = S.groupby("sid").tissue.first().reindex(sids).values
shape = (len(loci), len(sids))
_li = S.locus.map(L).values
_si = S.sid.map(sidx).values


def mat(col):
    m = np.full(shape, np.nan)
    m[_li, _si] = S[col].values
    return m


depth = mat("depth")
nonref = mat("nonref_fraction")
ins = mat("insertion_fraction")
dele = mat("deletion_fraction")
q20d = mat("q20_depth")
q20n = mat("q20_nonref")
fd, rd_ = mat("forward_depth"), mat("reverse_depth")
fref, rref = mat("forward_ref"), mat("reverse_ref")
ok30 = depth >= 30
tumor_cols = tissue == "tumor"
blood_cols = tissue == "blood"


def med(values, mask, min_n=10):
    v = np.where(mask, values, np.nan)
    n = np.sum(~np.isnan(v), axis=1)
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = np.nanmedian(v, axis=1)
    return np.where(n >= min_n, s, np.nan)
