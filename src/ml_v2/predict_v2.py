"""Standalone research inference for ML v2 (3-family Ion Torrent physics ensemble).

Usage:
    python -m src.ml_v2.predict_v2 --bed data/OncoPanel_Hotspot_210_Designed.bed -o results/ml_v2/panel_predictions_v2.tsv
"""

import argparse
import re

import joblib
import numpy as np
import pandas as pd
from pyfaidx import Fasta
from scipy.special import expit

from src.ml_v2.features_v2 import build_strand_features_for_amplicon
from src.ml_v2.protocol import OUT, ROOT
from src.alignment.coverage import read_panel


def find_runs(seq: str, min_len: int = 3):
    return [(m.start(), m.end(), m.group(1)) for m in re.finditer(rf"([ACGT])\1{{{min_len - 1},}}", seq)]


def predict_strand_df(strand_df: pd.DataFrame, bundle: dict) -> pd.DataFrame:
    coef = bundle["offset_coef"]
    off = coef[0] + coef[1] * strand_df["length"].to_numpy(float)  # tumor (_src = 0)

    # 1. LightGBM
    X_lgb = strand_df[bundle["lgb_cols"]].copy()
    for c in bundle["lgb_cats"]:
        X_lgb[c] = pd.Categorical(X_lgb[c], categories=[0, 1, 2, 3, 4])
    X_lgb["_src"] = 0
    p_lgb = expit(off + bundle["lgb"].predict(X_lgb))

    # 2. SVR-RBF
    X_svr = strand_df[bundle["sk_num"] + bundle["sk_cat"]].copy()
    for c in bundle["sk_cat"]:
        X_svr[c] = X_svr[c].astype(str)
    X_svr["_src"] = 0.0
    p_svr = expit(off + bundle["svr"].predict(X_svr))

    # 3. CatBoost
    X_cb = strand_df[bundle["sk_num"] + bundle["sk_cat"]].copy()
    for c in bundle["sk_cat"]:
        X_cb[c] = X_cb[c].astype(str)
    X_cb["_src"] = "0"
    p_cb = expit(off + bundle["cb"].predict(X_cb))

    out = strand_df[["hp_id_ml", "strand", "length", "base_str"]].copy()
    out["p_lgb"] = p_lgb
    out["p_svr"] = p_svr
    out["p_cb"] = p_cb
    out["p_ens3"] = (p_lgb + p_svr + p_cb) / 3.0
    piv = out.pivot(index=["hp_id_ml", "length"], columns="strand", values=["p_ens3", "p_svr", "p_lgb", "p_cb"])
    piv.columns = [f"{a}_{b}" for a, b in piv.columns]
    piv = piv.reset_index()
    piv["pred_ens3"] = 0.5 * (piv["p_ens3_fwd"] + piv["p_ens3_rev"])
    piv["pred_svr"] = 0.5 * (piv["p_svr_fwd"] + piv["p_svr_rev"])
    piv["strand_asymmetry_pred"] = (piv["p_ens3_fwd"] - piv["p_ens3_rev"]).abs()
    piv["risk_tier"] = pd.cut(
        piv["pred_ens3"], bins=[-1, 0.02, 0.05, 0.15, 2.0],
        labels=["reliable", "moderate", "risky", "unreliable"],
    )
    return piv.sort_values("pred_ens3", ascending=False).reset_index(drop=True)


def predict_bed(bed_path, ref_path, model_path=OUT / "final_model_v2.joblib", min_length=3):
    bundle = joblib.load(model_path)
    bed = read_panel(bed_path)
    if bed.empty or (bed.start < 0).any() or (bed.end <= bed.start).any():
        raise ValueError("Expected nonempty BED with valid half-open coordinates")
    PAD = 30
    rows = []
    with Fasta(str(ref_path), as_raw=True, sequence_always_upper=True) as fa:
        for a in bed.itertuples():
            lo = max(0, a.start - PAD)
            seq = fa[a.chrom][lo : a.end + PAD]
            as_, ae_ = a.start - lo, a.end - lo
            targets = []
            for s, e, b in find_runs(seq, min_length):
                if as_ <= s and e <= ae_:
                    hid = f"{a.chrom}_{lo+s}_{b}{e-s}"
                    targets.append((s, e, hid, b))
            if targets:
                rows.extend(build_strand_features_for_amplicon(seq, as_, ae_, targets))
    if not rows:
        raise ValueError("No complete runs at the requested length")
    sf = pd.DataFrame(rows).drop_duplicates(["hp_id_ml", "strand"]).reset_index(drop=True)
    return predict_strand_df(sf, bundle)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed", default=str(ROOT / "data/OncoPanel_Hotspot_210_Designed.bed"))
    ap.add_argument("--ref", default=str(ROOT / "data/hg19.fasta"))
    ap.add_argument("-o", "--out", default=str(OUT / "panel_predictions_v2.tsv"))
    args = ap.parse_args()
    res = predict_bed(args.bed, args.ref)
    res.to_csv(args.out, sep="\t", index=False)
    print(f"Predicted {len(res)} homopolymers -> {args.out}")
    print(res["risk_tier"].value_counts().to_string())


if __name__ == "__main__":
    main()
