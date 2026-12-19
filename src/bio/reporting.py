"""Shared, read-only summary of the biological layer for the notebook."""
import os

import pandas as pd
import yaml

from src.shared.inputs import root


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
        f"In {coding} of {total} loci ({coding / total:.0%}) the run lies in the protein-coding part of a transcript.",
        f"For {shift} loci the model predicts a frameshift when the length changes by one nucleotide.",
        "The cell reads the code in nucleotide triplets. Losing or adding one nucleotide shifts the triplets, "
        "so protein synthesis may stop early.",
    ]
    if requested:
        lines.append(f"For {matched} of {requested} locus × length-change combinations at least one transcript "
                     "was matched with Ensembl VEP.")
    if determined:
        agreement = 100 * float(vep["agreement on headline consequence"])
        lines.append(f"The model determined a consequence in {determined} of {comparisons} transcript comparisons. "
                     f"Agreement on the headline category is {agreement:.4g}%.")
    else:
        lines.append("No data to assess agreement with Ensembl VEP.")
    return lines
