"""Run the ALT panel analysis with python src/main.py or python -m src.main."""

import argparse
import multiprocessing
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.annotations import load_annotations
from src.counting import count, panel
from src.inputs import check_inputs, fastq_files, out
from src.report import publish


def main():
    files = fastq_files()
    check_inputs(files)
    tables = load_annotations()
    reference = panel()
    out.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(
        5, mp_context=multiprocessing.get_context("spawn")
    ) as pool:
        samples = list(pool.map(count, files))
    if sum(n for n, _ in samples) != 24936275:
        raise ValueError("Incomplete cohort read count")
    publish(reference, files, samples, tables, out)


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    main()
