"""Run with python -m unittest discover -s tests after preparing hg19."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from src import main as m


class Counting(unittest.TestCase):
    def run_reads(self, reads):
        with TemporaryDirectory() as tmp:
            file = Path(tmp) / "synthetic.fastq"
            file.write_text("".join(f"@read\n{seq}\n+\n{q}\n" for seq, q in reads))
            return m.count(file)[1]

    def test_each_direction_and_length(self):
        for options in m.patterns.values():
            for i, d, b, l, r in options:
                if i:
                    continue
                for n in [0, 13, 14, 15]:
                    seq = l + b * n + r
                    counts = self.run_reads([(seq, "I" * len(seq))])
                    self.assertEqual(counts[i, d, n], 1)
                    self.assertEqual(counts[i, 1 - d, n], 0)
                    self.assertEqual(counts[i, d + 4, n], 1)

    def test_quality_and_duplicate_hits(self):
        i, d, b, l, r = next(iter(m.patterns.values()))[0]
        seq = (l + b * 6 + r) * 2
        c = self.run_reads([(seq, "!" * len(seq))])
        self.assertEqual(c[i, d, 6], 1)
        self.assertEqual(c[i, d + 4, 6], 0)
        short = l[-7:] + b * 6 + r[:7]
        c = self.run_reads([(short, "I" * len(short))])
        self.assertEqual(c[i, d, 6], 0)
        self.assertEqual(c[i, d + 2, 6], 1)

    def test_truncated_quality(self):
        with self.assertRaises(ValueError):
            self.run_reads([("ACGT", "II")])


class Statistics(unittest.TestCase):
    def test_leave_one_out_and_minimum(self):
        x = np.r_[np.repeat(0.04, 10), 0.8]
        n = np.full(11, 250)
        k, p, rho = m.background(x, n, np.arange(11) < 10)
        self.assertEqual(k, 10)
        self.assertAlmostEqual(p, 0.04, places=3)
        self.assertGreater(rho, 0)
        self.assertTrue(np.isnan(m.background(x, n, np.arange(11) < 9)[1]))

    def test_qc_and_calls(self):
        base = {
            "depth": 500,
            "bg_n": 25,
            "bg_rate": 0.01,
            "rho": 0.001,
            "forward_depth": 250,
            "reverse_depth": 250,
            "controls": 20,
            "controls_ge20pct": 0,
            "tissue": "tumor",
            "population_af": np.nan,
            "gnomad_af": np.nan,
        }
        cases = [
            (30, 30, {}),
            (125, 125, {"tissue": "blood"}),
            (60, 0, {}),
            (2, 1, {}),
            (30, 30, {"gnomad_af": 0.1}),
            (1, 0, {"depth": 20}),
            (30, 30, {"bg_n": 4}),
        ]
        frame = pd.DataFrame(
            [
                {
                    **base,
                    **kw,
                    "forward": a,
                    "reverse": b,
                    "alt_count": a + b,
                    "vaf": (a + b) / kw.get("depth", 500),
                }
                for a, b, kw in cases
            ]
        )
        m.classify(frame, 100)
        self.assertEqual(
            frame.classification.tolist(),
            [
                "somatic_candidate",
                "germline_het_candidate",
                "uncertain_tumor_signal",
                "noise",
                "uncertain",
                "low_depth",
                "uncertain",
            ],
        )
        self.assertTrue((frame.q_value.dropna() >= frame.p_value.dropna()).all())

    def test_bh_implicit_zero_counts(self):
        row = {
            "depth": 500,
            "bg_n": 25,
            "bg_rate": 0.01,
            "rho": 0.001,
            "forward_depth": 250,
            "reverse_depth": 250,
            "controls": 20,
            "controls_ge20pct": 0,
            "tissue": "tumor",
            "population_af": np.nan,
            "gnomad_af": np.nan,
            "forward": 7,
            "reverse": 7,
            "alt_count": 14,
            "vaf": 0.028,
        }
        frame = pd.DataFrame([row])
        m.classify(frame, 10)
        self.assertAlmostEqual(
            frame.q_value.iloc[0], min(1.0, 10 * frame.p_value.iloc[0])
        )


class Deliverables(unittest.TestCase):
    def test_bed_alleles(self):
        folder = m.root / "results/main_summary"
        alleles = pd.read_table(folder / "alleles.tsv").set_index("allele_id")
        seen = set()
        for line in (folder / "hotspots.bed").read_text().splitlines()[1:]:
            chrom, a, b, key, details, amp = line.split("\t")
            self.assertNotIn(key, seen)
            seen.add(key)
            row = alleles.loc[key]
            self.assertEqual(
                (chrom, int(a), int(b), amp),
                (row.chrom, row.start, row.end, row.amplicon_id),
            )
            self.assertEqual(
                details,
                f"REF={row.base * row.length};OBS={row.base * (row.length + row.delta)};ANCHOR={row.anchor}",
            )
        self.assertEqual(seen, set(alleles.index))
        self.assertEqual(
            alleles.observations.sum(),
            pd.read_table(folder / "classes.tsv")["count"].sum(),
        )

    def test_cohort(self):
        folder = m.root / "results/main_summary"
        r = pd.read_table(folder / "regions.tsv")
        self.assertEqual(len(r), 448)
        self.assertEqual(len(pd.read_table(folder / "amplicons.tsv")), 210)
        self.assertTrue((r["rank"].notna() == (r.callable_samples >= 10)).all())
        self.assertTrue((r.depth50_n <= r.callable_samples).all())
        self.assertTrue((r.without_flags_n <= r.callable_samples).all())
        self.assertTrue(
            r.sort_values("rank")
            .median_nonref[r["rank"].notna()]
            .is_monotonic_decreasing
        )
