"""Shared, read-only Ukrainian summary for the notebook and jury materials."""
import os

import pandas as pd
import yaml

from src.inputs import root


def bio_summary():
    if os.getenv("BIO") == "0":
        return None
    cfg = yaml.safe_load((root / "config/bio_annotation.yaml").read_text())
    path = root / cfg["out_dir"] / "summary.tsv"
    if not cfg.get("enabled", True) or not path.exists():
        return None
    data = pd.read_table(path)
    values = data.set_index(["section", "metric"]).value
    contexts = values.loc["context (canonical transcript)"].astype(int)
    total = int(values["units", "unique loci"])
    coding = int(contexts.get("cds", 0))
    shift = int(values["uncertainty", "loci where +-1 base gives a frameshift in a canonical CDS (any gene)"])
    vep = values.loc["vep"]
    requested = int(vep["requested locus x length changes"])
    matched = int(vep["locus x length changes with a transcript comparison"])
    determined = int(vep["comparisons where we give a consequence"])
    comparisons = int(vep["variant x transcript comparisons"])
    lines = [
        f"У {coding} із {total} ділянок ({coding / total:.0%}) повтор лежить у частині транскрипту, яка кодує білок.",
        f"Для {shift} ділянок модель прогнозує зсув рамки зчитування за зміни довжини на один нуклеотид.",
        "Клітина читає код трійками нуклеотидів. Втрата або додавання одного нуклеотиду змінює поділ на трійки. "
        "Через це синтез білка може завершитися раніше.",
    ]
    if requested:
        lines.append(f"Для {matched} із {requested} комбінацій ділянки та зміни довжини вдалося зіставити "
                     "принаймні один транскрипт з Ensembl VEP.")
    if determined:
        agreement = 100 * float(vep["agreement on headline consequence"])
        lines.append(f"Модель визначила наслідок у {determined} із {comparisons} порівнянь транскриптів. "
                     f"Частка збігів за основною категорією становить {agreement:.4g}%.")
    else:
        lines.append("Даних для оцінки збігу з Ensembl VEP немає.")
    return lines
