"""F6 · Когортна статистика гомополімерів і рейтинг нестабільних регіонів.

    python src/cohort_stats.py

Для кожного зразка частка ридів зі зміненою довжиною: indel_frac = 1 - n_0 / depth
(окремо del = -1/-2, ins = +1/+2). По зразках із depth >= min_depth рахуються
mean, SD, CV, медіана — для всієї когорти та окремо для пухлини і крові.

Рейтинг — за медіаною indel_frac: вона стійка до поодиноких справжніх варіантів
(germline-носій з VAF 50% зсуває середнє, але не медіану).

Виходи (results/alignment/):
  cohort_ranking.tsv           — повна таблиця статистик, відсортована за нестабільністю
  homopolymer_hotspots.bed     — нестабільні гомополімери у форматі Homopolymer_Hotspots_Example.bed
"""

import numpy as np
import pandas as pd
import pysam

from common import data_path, load_catalog, load_config, out_dir, write_tsv

HOTSPOT_MIN_FRAC = 0.01  # у BED іде зсув довжини, якщо його медіанна частка в когорті >= 1%
VARIANT_LIKE_FRAC = 0.25  # зразки з indel_frac вище — ймовірно справжній варіант, не шум


def add_fractions(m: pd.DataFrame) -> pd.DataFrame:
    m = m.copy()
    d = m.depth.replace(0, np.nan)
    m["indel_frac"] = 1 - m.n_0 / d
    m["del_frac"] = (m.n_m1 + m.n_m2) / d
    m["ins_frac"] = (m.n_p1 + m.n_p2) / d
    for b in ("m2", "m1", "p1", "p2"):
        m[f"frac_{b}"] = m[f"n_{b}"] / d
    m["indel_frac_fwd"] = 1 - m.n_0_fwd / m.depth_fwd.replace(0, np.nan)
    m["indel_frac_rev"] = 1 - m.n_0_rev / m.depth_rev.replace(0, np.nan)
    m["other_frac"] = m.n_other / (m.depth + m.n_other).replace(0, np.nan)
    return m


def cohort_table(m: pd.DataFrame, min_depth: int) -> pd.DataFrame:
    ok = m[m.depth >= min_depth]
    g = ok.groupby("hp_id")
    st = pd.DataFrame(
        {
            "n_samples": g.size(),
            "n_tumor": g.group.apply(lambda s: (s == "tumor").sum()),
            "n_blood": g.group.apply(lambda s: (s == "blood").sum()),
            "mean_depth": g.depth.mean().round(0),
            "mean_indel_frac": g.indel_frac.mean(),
            "sd_indel_frac": g.indel_frac.std(),
            "median_indel_frac": g.indel_frac.median(),
            "mean_del_frac": g.del_frac.mean(),
            "mean_ins_frac": g.ins_frac.mean(),
            "median_frac_m2": g.frac_m2.median(),
            "median_frac_m1": g.frac_m1.median(),
            "median_frac_p1": g.frac_p1.median(),
            "median_frac_p2": g.frac_p2.median(),
            "median_indel_frac_fwd": g.indel_frac_fwd.median(),
            "median_indel_frac_rev": g.indel_frac_rev.median(),
            "mean_other_frac": g.other_frac.mean(),
            "n_variant_like": g.indel_frac.apply(lambda s: (s >= VARIANT_LIKE_FRAC).sum()),
        }
    )
    st["cv_indel_frac"] = st.sd_indel_frac / st.mean_indel_frac.replace(0, np.nan)
    # Ion Torrent часто помиляється лише на одному ланцюгу: велика різниця fwd/rev = артефакт.
    st["strand_diff"] = (st.median_indel_frac_fwd - st.median_indel_frac_rev).abs()
    for grp in ("tumor", "blood"):
        sub = ok[ok.group == grp].groupby("hp_id").indel_frac
        st[f"median_indel_frac_{grp}"] = sub.median()
        st[f"mean_indel_frac_{grp}"] = sub.mean()
    return st.reset_index()


def write_hotspots_bed(rank: pd.DataFrame, path, ref_path) -> int:
    """Формат як у Homopolymer_Hotspots_Example.bed: одна лінія на кожен частий зсув довжини."""
    n = 0
    with pysam.FastaFile(str(ref_path)) as fa, open(path, "w") as f:
        f.write('track name="ALT_Homopolymer_Hotspots" description="Unstable homopolymers, cohort" type=bedDetail\n')
        for r in rank.itertuples():
            anchor = fa.fetch(r.chrom, r.start - 1, r.start).upper()
            for b, delta in (("m2", -2), ("m1", -1), ("p1", 1), ("p2", 2)):
                if getattr(r, f"median_frac_{b}") >= HOTSPOT_MIN_FRAC:
                    obs = r.base * (r.length + delta)
                    ref = r.base * r.length
                    f.write(f"{r.chrom}\t{r.start}\t{r.end}\t{r.hp_id}\tREF={ref};OBS={obs};ANCHOR={anchor}\t{r.gene}_{r.amplicon_id}\n")
                    n += 1
    return n


def main() -> None:
    cfg = load_config()
    main_dir = out_dir(cfg, "main_dir")
    cat = load_catalog(cfg)
    m = add_fractions(pd.read_csv(main_dir / "hp_metrics.tsv", sep="\t"))
    st = cohort_table(m, cfg["cohort"]["min_depth"])

    cols = ["hp_id", "chrom", "start", "end", "base", "length", "gene", "amplicon_id", "crosses_edge", "in_primer", "set"]
    rank = cat[cols].merge(st, on="hp_id", how="left")
    rank = rank.sort_values(["median_indel_frac", "mean_indel_frac"], ascending=False, na_position="last")
    rank.insert(0, "rank", np.arange(1, len(rank) + 1))
    rank.loc[rank.median_indel_frac.isna(), "rank"] = pd.NA
    write_tsv(rank.round(5), main_dir / "cohort_ranking.tsv")

    n = write_hotspots_bed(rank.dropna(subset=["median_indel_frac"]), main_dir / "homopolymer_hotspots.bed",
                           data_path(cfg, "reference"))
    print(f"-> {main_dir.name}/homopolymer_hotspots.bed ({n} рядків)")

    show = ["rank", "hp_id", "n_samples", "mean_depth", "median_indel_frac", "mean_indel_frac", "sd_indel_frac",
            "cv_indel_frac", "median_indel_frac_fwd", "median_indel_frac_rev"]
    print("\nТоп-15 найменш стабільних:")
    print(rank[show].head(15).round(3).to_string(index=False))
    by_len = rank.groupby("length").median_indel_frac.agg(["count", "median", "max"]).round(4)
    print("\nМедіанна частка інделів за довжиною гомополімера:\n" + by_len.to_string())


if __name__ == "__main__":
    main()
