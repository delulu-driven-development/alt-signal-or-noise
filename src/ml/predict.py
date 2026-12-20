"""Predict strand-specific noise from reference sequence or an amplicon BED.

pred_noise_raw is the mean of the two strand predictions (use it for ranking).
pred_noise applies the calibrator from src/ml/calibration.py (results/ml/calibrator.json),
fitted and validated on out-of-fold predictions, so the absolute level and the risk classes
(2% / 5% / 15%) match the observed locus noise. Risk classes are descriptive review aids.
"""

import argparse
import json
from pathlib import Path

import lightgbm as lgb
import pandas as pd
import pysam
from scipy.special import expit

from src.alignment.coverage import read_panel
from src.ml.calibration import apply_calibrator
from src.ml.features import panel_strand_features, strand_features
from src.ml.model import frame
from src.shared.common import data_path, load_config, rel

BASE = "ACGT"


def risk(p: float) -> str:
    return (
        "Low predicted risk"
        if p < 0.02
        else "Moderate predicted risk"
        if p < 0.05
        else "High predicted risk"
        if p < 0.15
        else "Very high predicted risk"
    )


class NoiseModel:
    def __init__(self, booster: lgb.Booster, meta: dict, calibrator: dict | None = None):
        if booster.feature_name() != meta["features"]:
            raise ValueError("Model feature order differs from metadata")
        self.booster, self.meta = booster, meta
        # Models trained before min_length was stored in the metadata fall back to the config.
        self.min_length = meta.get("min_length") or load_config()["homopolymers"]["min_length"]
        self.calibrator = calibrator or {"method": "none"}

    @classmethod
    def load(cls, ml_dir: Path | None = None) -> "NoiseModel":
        ml_dir = ml_dir or rel("results/ml")
        cal = ml_dir / "calibrator.json"
        return cls(
            lgb.Booster(model_file=str(ml_dir / "noise_model.txt")),
            json.loads((ml_dir / "model_meta.json").read_text()),
            json.loads(cal.read_text()) if cal.exists() else None,
        )

    def predict_strands(self, feats: pd.DataFrame) -> pd.DataFrame:
        lin = self.meta["intercept"] + self.meta["slope_per_bp"] * feats[
            "length"
        ].astype(float)
        x = frame(feats.assign(is_blood=0), self.meta["features"])
        return feats.assign(pred=expit(lin + self.booster.predict(x, raw_score=True)))

    def summarize(self, st: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
        """Combine both orientations into one record per run."""
        w = st.pivot_table(index=keys, columns="strand", values="pred").rename(
            columns={"fwd": "pred_fwd", "rev": "pred_rev"}
        )
        info = st[st.strand == "fwd"].set_index(keys)[
            ["base", "length", "pos_in_read", "dist_to_read_end"]
        ]
        out = info.join(w).reset_index()
        out["base"] = out.base.map(lambda i: BASE[i])
        out["dist_to_edge"] = out[["pos_in_read", "dist_to_read_end"]].min(axis=1)
        out["pred_noise_raw"] = out[["pred_fwd", "pred_rev"]].mean(axis=1)
        out["pred_noise"] = apply_calibrator(self.calibrator, out.pred_noise_raw)
        out["strand_asymmetry"] = (out.pred_fwd - out.pred_rev).abs()
        out["risk"] = out.pred_noise.map(risk)
        return out.drop(columns=["pos_in_read", "dist_to_read_end"])

    def predict_sequence(
        self, seq: str, amp_start: int = 0, amp_end: int | None = None
    ) -> pd.DataFrame:
        """Score runs of at least min_length bases in an amplicon."""
        amp_end = len(seq) if amp_end is None else amp_end
        f = strand_features(seq, amp_start, amp_end, self.min_length, self.meta["flow_order"])
        if f.empty:
            return pd.DataFrame(
                columns=["start", "end", "base", "length", "pred_noise", "risk"]
            )
        return self.summarize(self.predict_strands(f), ["start", "end"])

    def predict_bed(
        self, bed: Path, reference: Path, pilot_depths: Path | None = None
    ) -> pd.DataFrame:
        panel = read_panel(bed)
        with pysam.FastaFile(str(reference)) as fa:
            f = panel_strand_features(
                panel, lambda c, s, e: fa.fetch(c, s, e), self.min_length, self.meta["flow_order"]
            )
        keys = ["chrom", "start", "end", "amplicon_id"]
        st = self.predict_strands(f)
        if pilot_depths is not None:
            coord = ["chrom", "start", "end", "strand"]
            cols = ["pilot_depth", "pilot_share"]
            d = pd.read_table(pilot_depths)[coord + cols]
            if (
                d.duplicated(coord).any()
                or not d.strand.isin(["fwd", "rev"]).all()
                or not d.pilot_share.between(0, 1).all()
                or not d.pilot_depth.between(0, float("inf"), inclusive="neither").all()
            ):
                raise ValueError("Invalid or duplicate pilot observations")
            st = st.merge(d, on=coord, how="left", validate="1:1")
            ready = st.groupby(keys).pilot_depth.transform("count").eq(2)
            st["model_used"] = "compact"
            if ready.any():
                pilot = NoiseModel.load(rel("results/ml/pilot"))
                st.loc[ready, "pred"] = pilot.predict_strands(st.loc[ready]).pred
                st.loc[ready, "model_used"] = "depth"
        out = self.summarize(st, keys)
        if pilot_depths is not None:
            out = out.merge(
                st[keys + ["model_used"]].drop_duplicates(), on=keys, validate="1:1"
            )
            # The calibrator belongs to the compact model; the pilot model stays uncalibrated.
            depth = out.model_used.eq("depth")
            out.loc[depth, "pred_noise"] = out.loc[depth, "pred_noise_raw"]
            out["risk"] = out.pred_noise.map(risk)
        return out.sort_values(["pred_noise", "pred_noise_raw"], ascending=False)


def main(argv=None) -> None:
    cfg = load_config()
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--bed", type=Path, help="Amplicon BED (hg19)")
    src.add_argument("--sequence", help="Amplicon sequence")
    ap.add_argument("--ref", type=Path, default=data_path(cfg, "reference"))
    ap.add_argument("-o", "--out", type=Path)
    ap.add_argument(
        "--pilot-depths",
        type=Path,
        help="Independent directional coverage TSV for BED mode",
    )
    a = ap.parse_args(argv)
    if a.pilot_depths and not a.bed:
        ap.error("--pilot-depths requires --bed")

    model = NoiseModel.load()
    df = (
        model.predict_bed(a.bed, a.ref, a.pilot_depths)
        if a.bed
        else model.predict_sequence(a.sequence)
    )
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(a.out, sep="\t", index=False)
        print(f"-> {a.out} ({len(df)} runs)")
    print(
        df.head(20)
        .assign(pred_noise=lambda d: d.pred_noise.map("{:.1%}".format))
        .to_string(index=False)
    )
    if len(df):
        print(
            "\nRisk: "
            + ", ".join(f"{k} {v}" for k, v in df.risk.value_counts().items())
        )


if __name__ == "__main__":
    main()
