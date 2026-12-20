"""Run the ALT panel analysis with python -m src.main.run."""

import argparse
import multiprocessing
from concurrent.futures import ProcessPoolExecutor

from src.main.annotations import load_annotations
from src.main.counting import count, panel
from src.main.report import publish
from src.shared.inputs import check_inputs, fastq_files, out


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
