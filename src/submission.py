"""Assemble the jury submission in results/submission from the aggregate result tables.

    python -m src.submission

  hotspots.bed             one row per observed non-reference run length (ALT example format)
  regions.tsv              448 loci: cohort statistics, rank, bootstrap CI, region category
  classification.tsv       per allele: final-class counts and the strongest call
  candidate_evidence.tsv   selected candidates with exact-flank, alignment and Q20 evidence
  final_classes.tsv        observation counts by tissue, final class and confidence
  presentation.pdf         slides built from these tables
  README.md                what each file contains

Aggregate tables and abbreviated candidate labels only. The build fails if a file contains FASTQ sample identifiers.
Also refreshes the summary block of README.md (between SUMMARY-START / SUMMARY-END markers),
so the numbers in the README always come from the same tables.
"""

from shutil import copyfile

import pandas as pd

from src.inputs import root
from src.bio_reporting import bio_summary

SUMMARY = root / "results/main_summary"
OUT = root / "results/submission"
FILES = {
    "hotspots.bed": SUMMARY / "hotspots.bed",
    "regions.tsv": SUMMARY / "regions.tsv",
    "classification.tsv": SUMMARY / "allele_classes.tsv",
    "candidate_evidence.tsv": SUMMARY / "candidate_evidence.tsv",
    "final_classes.tsv": SUMMARY / "final_classes.tsv",
}


def check_private(path):
    data = path.read_bytes()
    header = data.split(b"\n", 1)[0].split(b"\t")
    if b"IonXpress_" in data or b"sample" in header:
        raise ValueError(f"Sample-level identifiers in {path.name}")


def readme(regions, classes):
    cats = regions[regions.panel_set == "primary"].region_category.value_counts()
    cls = classes.groupby("final_class").observations.sum()
    evidence = pd.read_table(SUMMARY / "candidate_evidence.tsv")
    tumor = evidence[evidence.final_class == "somatic"]
    linked = tumor.evidence_flags.str.contains("linked_signal_same_amplicon", na=False).sum()
    variants = pd.read_table(SUMMARY / "allele_classes.tsv")
    origin_note = ("Усі соматичні сигнали походять з одного зразка. "
                   if tumor.sample_label.nunique() == 1 else "")
    if linked:
        origin_note += f"Сигналів зі спільного амплікону в одному зразку — {linked}. "
    ranked = regions.dropna(subset=["primary_rank"]).sort_values("primary_rank")
    top = ", ".join(f"{r.gene} {r.base}×{r.length} ({pct(r.median_nonref)})"
                    for r in ranked.head(3).itertuples())
    cv = pd.read_table(root / "results/ml/cv_metrics.tsv").set_index("model").loc["compact"]
    lines = [
        "# ALT submission · Signal or noise?",
        "",
        "## Що показав аналіз панелі ALT",
        "",
        f"У [каталозі](../warmup/homopolymers.tsv) є {int(cats.sum())} основних повторів. "
        f"Для {len(ranked)} вистачило даних щонайменше з 10 зразків. "
        f"У [таблиці ділянок](regions.tsv) також є {len(regions) - int(cats.sum())} повторів на межах ампліконів.",
        "",
        f"Найбільшу частку прочитань із довжиною, відмінною від еталонної, мають {top}. "
        "У дужках наведено медіану за зразками. Високе значення вказує на нестабільність вимірювання. "
        "Саме по собі воно не доводить наявності мутації.",
        "",
        f"Із {int(cls.sum())} спостережень модель віднесла {int(cls.noise)} до шуму. "
        f"Ще {int(cls.unresolved)} залишилися без остаточного висновку. "
        f"Кількість імовірних спадкових варіантів становить {int(cls.germline)}, "
        f"соматичних — {int(cls.somatic)}. "
        f"{origin_note}"
        "Без парних контрольних зразків походження варіантів залишається припущенням. "
        "[Докази та обмеження для кожного кандидата](candidate_evidence.tsv).",
        "",
        f"[Модель для проєктування панелей](../../notebooks/03_ml.ipynb) розрізняє повтори довжиною "
        f"4–5 нуклеотидів за порогом шуму 5 % з AUROC {cv.auroc_unstable_4_5:.2f}. "
        "Це оцінка здатності моделі ранжувати ділянки за ризиком помилки.",
        "",
        "## Як зіставити результати",
        "",
        f"У [BED](hotspots.bed) кожен із {len(variants)} варіантів має окремий рядок. "
        "Зіставте четверту колонку з `allele_id` у [класифікації](classification.tsv). "
        "За полями `chrom`, `start`, `end` знайдіть ділянку в [рейтингу](regions.tsv). "
        "Додатне значення `delta` означає вставку, від’ємне означає делецію. "
        "Один варіант може мати різну класифікацію в різних зразках. "
        "Стовпці `final_*` містять кількість спостережень кожного класу, а `top_call` показує найсильніший сигнал.",
        "",
        f"[Таблиця доказів](candidate_evidence.tsv) містить {len(evidence)} відібраних сигналів. "
        "Статус `unresolved` означає, що даних недостатньо або перевірки суперечать одна одній. "
        "Низьке покриття саме по собі не є доказом шуму.",
        "",
        "## Файли для перевірки",
        "",
        "Координати в BED і таблиці ділянок наведено для hg19. Відлік починається з нуля, права межа не входить до інтервалу. "
        "Таблиця доказів містить скорочені позначення зразків.",

        "",
        "| File | Contents |",
        "|---|---|",
        "| hotspots.bed | One row per observed non-reference run length, `REF=…;OBS=…;ANCHOR=…` as in the ALT example. Join column 4 to `allele_id`. |",
        "| regions.tsv | Per locus: median / mean / SD / CV / MAD / IQR / P90 of the wrong-length read share, tissue and strand medians, rank, bootstrap 95% CI, `region_category`. |",
        "| classification.tsv | Per allele: counts of `final_noise`, `final_germline`, `final_somatic`, `final_unresolved` and the strongest call with its confidence. |",
        "| candidate_evidence.tsv | Selected candidates with exact-flank VAF, alignment VAF, Q20 support, background, q-value, final class, confidence and main limitation. |",
        "| final_classes.tsv | Observation counts by tissue × final class × confidence. |",
        "| presentation.pdf | Slides for the defence. |",
        "",
        "Region categories (primary loci): " + ", ".join(f"{k} {v}" for k, v in cats.items()) + ".",
        "Final classes (observations): " + ", ".join(f"{k} {int(v)}" for k, v in cls.items()) + ".",
        "",
        "Germline and somatic are predicted classes: the cohort has no matched normals.",
        "Rebuild with `make all DATA=data/raw` (needs the private FASTQ files).",
        "",
    ]
    if bio := bio_summary():
        lines.extend(["## Як читати біологічну анотацію", "", *[f"- {line}" for line in bio], "",
                      "Прогноз не змінює клас сигналу. Дивіться слайд 8 та [звіт](../bio_annotation/REPORT.md).", ""])
    return "\n".join(lines)


def pct(x, d=1):
    return "—" if pd.isna(x) else f"{100 * x:.{d}f}%"


def summary_block():
    regions = pd.read_table(SUMMARY / "regions.tsv")
    classes = pd.read_table(SUMMARY / "final_classes.tsv")
    ev = pd.read_table(SUMMARY / "candidate_evidence.tsv")
    nulls = pd.read_table(SUMMARY / "null_calibration.tsv").groupby("method")[["blocks", "blocks_with_hits"]].sum()
    fn = pd.read_table(SUMMARY / "fn_metrics.tsv").set_index("signal")
    ml = root / "results/ml"
    cv = pd.read_table(ml / "cv_metrics.tsv").set_index("model").loc["compact"]
    cal = pd.read_table(ml / "calibration_metrics.tsv").set_index("method")
    chosen = cal.index[cal.chosen.astype(str).str.lower().eq("true")][0]
    prim = regions[regions.panel_set == "primary"]
    ranked = prim[prim.primary_rank.notna()].sort_values("primary_rank")
    cats = prim.region_category.value_counts()
    by_len = ranked.groupby("length").median_nonref.median()
    cls = classes.groupby("final_class").observations.sum()
    calls = ev[ev.final_class.isin(["germline", "somatic"])]
    call_text = "; ".join(
        f"{r.gene} {r.change} in {r.tissue} {r.sample_label} → **{r.final_class}** ({r.confidence}; VAF {pct(r.exact_vaf)})"
        for r in calls.itertuples()
    )
    lines = [
        "## Summary",
        "",
        f"- **Panel:** {len(prim)} homopolymers ≥ 4 bp in 210 amplicons; {len(ranked)} measurable in ≥ 10 of 67 samples.",
        f"- **Noise grows with run length:** median wrong-length reads {pct(by_len.get(4))} at 4 bp, "
        f"{pct(by_len.get(6))} at 6 bp, {pct(by_len.get(8))} at 8 bp, {pct(by_len.get(14))} at 14 bp.",
        f"- **Region reliability:** " + ", ".join(f"{k.replace('_', ' ')} {v}" for k, v in cats.items()) + ".",
        f"- **Classification of {int(cls.sum()):,} observed length changes:** "
        + ", ".join(f"{k} {int(v):,}" for k, v in cls.items())
        + ". Unresolved includes every low-coverage observation: low coverage is never called noise.",
        f"- **Calls:** {call_text}. Origin is predicted: the cohort has no matched normals.",
        f"- **Calibrated statistics (three null scenarios):** blocks with false BH hits "
        f"{int(nulls.loc['Fitted', 'blocks_with_hits'])}/{int(nulls.loc['Fitted', 'blocks'])} with the plug-in "
        f"background → {int(nulls.loc['Calibrated', 'blocks_with_hits'])}/{int(nulls.loc['Calibrated', 'blocks'])} "
        f"with the calibrated one (known parameters: {int(nulls.loc['Known', 'blocks_with_hits'])}/{int(nulls.loc['Known', 'blocks'])}).",
        f"- **Detection limit (synthetic):** {pct(fn.loc[0.05, 'review_retention'], 0)} of 5% and "
        f"{pct(fn.loc[0.10, 'review_retention'], 0)} of 10% VAF signals retained; false calls "
        f"{pct(fn.false_positive_rate_call.iloc[0], 2)}.",
        f"- **ML (bonus):** strand ρ {cv.spearman_strand:.2f} (4-mers {cv.spearman_strand_4mer:.2f}), "
        f"AUROC {cv.auroc_unstable_4_5:.2f} for ≥ 5% noise in 4–5-mers; {chosen.replace('_', ' ')} calibration "
        f"cuts ECE {cal.loc['none', 'ece']:.4f} → {cal.loc[chosen, 'ece']:.4f}.",
        "",
        "### Official results",
        "",
        "| File | Contents |",
        "|---|---|",
        "| [results/submission/hotspots.bed](results/submission/hotspots.bed) | Observed non-reference run lengths in the ALT example format |",
        "| [results/submission/regions.tsv](results/submission/regions.tsv) | Cohort statistics, rank, bootstrap CI and reliability category per locus |",
        "| [results/submission/classification.tsv](results/submission/classification.tsv) | Final-class counts and strongest call per allele |",
        "| [results/submission/candidate_evidence.tsv](results/submission/candidate_evidence.tsv) | Evidence for selected candidates |",
        "| [results/submission/presentation.pdf](results/submission/presentation.pdf) | Slides for the defence |",
        "| [notebooks/](notebooks/) | 01 warm-up · 02 main analysis · 03 machine learning (executed) |",
        "",
        "### Top-10 unstable homopolymers",
        "",
        "| # | Gene | Run | Locus (hg19, 1-based) | Median | 95% CI | Mean ± SD | CV | Category |",
        "|---:|---|---|---|---:|---|---|---:|---|",
    ]
    for r in ranked.head(10).itertuples():
        lines.append(
            f"| {int(r.primary_rank)} | {r.gene} | {r.base}{int(r.length)} | {r.chrom}:{r.start + 1} | "
            f"{pct(r.median_nonref)} | {pct(r.median_lo)}–{pct(r.median_hi)} | "
            f"{pct(r.mean_nonref)} ± {pct(r.sd_nonref)} | {r.cv_nonref:.2f} | {r.region_category.replace('_', ' ')} |"
        )
    return "\n".join(lines) + "\n"


def update_readme():
    path = root / "README.md"
    text = path.read_text()
    start, end = "<!-- SUMMARY-START -->", "<!-- SUMMARY-END -->"
    if start not in text or end not in text:
        raise ValueError("README.md has no summary markers")
    head, rest = text.split(start, 1)
    _, tail = rest.split(end, 1)
    path.write_text(head + start + "\n" + summary_block() + end + tail)


def validate_submission(folder):
    """Cross-check the ALT bedDetail, region and observation units before delivery."""
    variants = pd.read_table(folder / "classification.tsv").set_index("allele_id")
    if not variants.index.is_unique or variants.index.hasnans:
        raise ValueError("Missing or duplicate allele identifier")
    regions = pd.read_table(folder / "regions.tsv")
    keys = ["chrom", "start", "end"]
    if regions.duplicated(keys).any() or not pd.MultiIndex.from_frame(variants[keys]).isin(
            pd.MultiIndex.from_frame(regions[keys])).all():
        raise ValueError("Missing or duplicate region coordinates")
    totals = pd.read_table(folder / "final_classes.tsv").groupby("final_class").observations.sum()
    counts = variants[["final_noise", "final_germline", "final_somatic", "final_unresolved"]]
    if not counts.sum(axis=1).eq(variants.observations).all() or not counts.sum().sort_index().equals(
            totals.add_prefix("final_").reindex(counts.columns, fill_value=0).sort_index()):
        raise ValueError("Inconsistent observation counts")
    expected = {}
    for allele, row in variants.iterrows():
        ref = row.base * row.length
        obs = row.base * (row.length + row.delta)
        if row.end - row.start != len(ref) or row.length + row.delta < 0 or not row.delta:
            raise ValueError(f"Invalid length for {allele}")
        expected[allele] = [row.chrom, str(row.start), str(row.end), allele,
                            f"REF={ref};OBS={obs};ANCHOR={row.anchor}", row.amplicon_id]
    with (folder / "hotspots.bed").open() as bed:
        if "type=bedDetail" not in bed.readline():
            raise ValueError("Missing bedDetail header")
        for n, line in enumerate(bed, 2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 6 or expected.pop(fields[3], None) != fields:
                raise ValueError(f"BED mismatch at line {n}")
    if expected:
        raise ValueError(f"Missing BED alleles: {len(expected)}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for name, src in FILES.items():
        copyfile(src, OUT / name)
    validate_submission(OUT)
    from src.presentation import build

    build()
    regions = pd.read_table(OUT / "regions.tsv")
    classes = pd.read_table(OUT / "final_classes.tsv")
    (OUT / "README.md").write_text(readme(regions, classes))
    for path in OUT.iterdir():
        if path.suffix in (".tsv", ".bed", ".md"):
            check_private(path)
    update_readme()
    print("->", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()
