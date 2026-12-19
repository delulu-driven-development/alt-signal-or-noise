"""F10 · Прогноз шуму гомополімерів для нової панелі або довільної послідовності.

    python src/ml_predict.py --bed new_panel.bed -o results/ml/new_panel_predictions.tsv
    python src/ml_predict.py --sequence ACGTTTTTTGCA...

З Python:
    from ml_predict import NoiseModel
    NoiseModel.load().predict_sequence("CAGTAAAAAAAGTC")

Прогноз робиться окремо для кожного ланцюга (контекст у напрямку читання), шум гомополімера —
середнє двох ланцюгів; `strand_asymmetry` показує, наскільки ланцюги різняться. Це очікувана частка
ридів із неправильною довжиною гомополімера в тих самих умовах, що й пухлинна когорта. Нижче 2% — надійний, вище 5% — ризиковий для
виклику інделів, вище 15% — інделі в ньому з одних лише ридів не відрізнити від шуму.
"""

import argparse
import json
from pathlib import Path

import lightgbm as lgb
import pandas as pd
import pysam
from scipy.special import expit

from common import data_path, load_config, rel
from coverage import read_panel
from ml_features import panel_strand_features, strand_features
from ml_train import frame

BASE = "ACGT"


def risk(p: float) -> str:
    return "reliable" if p < 0.02 else "moderate" if p < 0.05 else "risky" if p < 0.15 else "unreliable"


class NoiseModel:
    def __init__(self, booster: lgb.Booster, meta: dict):
        self.booster, self.meta = booster, meta

    @classmethod
    def load(cls, ml_dir: Path | None = None) -> "NoiseModel":
        ml_dir = ml_dir or rel("results/ml")
        return cls(lgb.Booster(model_file=str(ml_dir / "noise_model.txt")),
                   json.loads((ml_dir / "model_meta.json").read_text()))

    def predict_strands(self, feats: pd.DataFrame) -> pd.DataFrame:
        lin = self.meta["intercept"] + self.meta["slope_per_bp"] * feats["length"].astype(float)
        x = frame(feats.assign(is_blood=0), self.meta["features"])
        return feats.assign(pred=expit(lin + self.booster.predict(x, raw_score=True)))

    def summarize(self, st: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
        """Два ланцюги -> один рядок на гомополімер."""
        w = st.pivot_table(index=keys, columns="strand", values="pred").rename(
            columns={"fwd": "pred_fwd", "rev": "pred_rev"})
        info = st[st.strand == "fwd"].set_index(keys)[["base", "length", "pos_in_read", "dist_to_read_end"]]
        out = info.join(w).reset_index()
        out["base"] = out.base.map(lambda i: BASE[i])
        out["dist_to_edge"] = out[["pos_in_read", "dist_to_read_end"]].min(axis=1)
        out["pred_noise"] = out[["pred_fwd", "pred_rev"]].mean(axis=1)
        out["strand_asymmetry"] = (out.pred_fwd - out.pred_rev).abs()
        out["risk"] = out.pred_noise.map(risk)
        return out.drop(columns=["pos_in_read", "dist_to_read_end"])

    def predict_sequence(self, seq: str, amp_start: int = 0, amp_end: int | None = None) -> pd.DataFrame:
        """Гомополімери ≥ 4 у послідовності амплікона та їх прогнозований шум."""
        amp_end = len(seq) if amp_end is None else amp_end
        f = strand_features(seq, amp_start, amp_end, 4, self.meta["flow_order"])
        if f.empty:
            return pd.DataFrame(columns=["start", "end", "base", "length", "pred_noise", "risk"])
        return self.summarize(self.predict_strands(f), ["start", "end"])

    def predict_bed(self, bed: Path, reference: Path) -> pd.DataFrame:
        panel = read_panel(bed)
        with pysam.FastaFile(str(reference)) as fa:
            f = panel_strand_features(panel, lambda c, s, e: fa.fetch(c, s, e), 4, self.meta["flow_order"])
        out = self.summarize(self.predict_strands(f), ["chrom", "start", "end", "amplicon_id"])
        return out.sort_values("pred_noise", ascending=False)


def main(argv=None) -> None:
    cfg = load_config()
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--bed", type=Path, help="BED ампліконів нової панелі (hg19)")
    src.add_argument("--sequence", help="послідовність амплікона")
    ap.add_argument("--ref", type=Path, default=data_path(cfg, "reference"))
    ap.add_argument("-o", "--out", type=Path)
    a = ap.parse_args(argv)

    model = NoiseModel.load()
    df = model.predict_bed(a.bed, a.ref) if a.bed else model.predict_sequence(a.sequence)
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(a.out, sep="\t", index=False)
        print(f"-> {a.out} ({len(df)} гомополімерів)")
    print(df.head(20).assign(pred_noise=lambda d: d.pred_noise.map("{:.1%}".format)).to_string(index=False))
    if len(df):
        print("\nРизик: " + ", ".join(f"{k} {v}" for k, v in df.risk.value_counts().items()))


if __name__ == "__main__":
    main()
