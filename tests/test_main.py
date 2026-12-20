"""Run with python -m unittest discover -s tests after preparing hg19."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from src.main import annotations, cohort, counting, screening
from src.shared import inputs


class Counting(unittest.TestCase):
    def run_reads(self, reads):
        with TemporaryDirectory() as tmp:
            file = Path(tmp) / "synthetic.fastq"
            file.write_text("".join(f"@read\n{seq}\n+\n{q}\n" for seq, q in reads))
            return counting.count(file)[1]

    def test_each_direction_and_length(self):
        for options in counting.panel().matcher.values():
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
        i, d, b, l, r = next(iter(counting.panel().matcher.values()))[0]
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
        k, p, rho = screening.background(x, n, np.arange(11) < 10)
        self.assertEqual(k, 10)
        self.assertAlmostEqual(p, 0.04, places=3)
        self.assertGreater(rho, 0)
        self.assertTrue(np.isnan(screening.background(x, n, np.arange(11) < 9)[1]))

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
        screening.classify(frame, 100)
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
        screening.classify(frame, 10)
        self.assertAlmostEqual(
            frame.q_value.iloc[0], min(1.0, 10 * frame.p_value.iloc[0])
        )


class Deliverables(unittest.TestCase):
    def test_bed_alleles(self):
        folder = inputs.root / "results/main_summary"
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
        folder = inputs.root / "results/main_summary"
        r = pd.read_table(folder / "regions.tsv")
        self.assertEqual(len(r), 1393)
        self.assertEqual(len(pd.read_table(folder / "amplicons.tsv")), 210)
        self.assertTrue((r["rank"].notna() == (r.callable_samples >= 10)).all())
        self.assertTrue((r.depth50_n <= r.callable_samples).all())
        self.assertTrue((r.without_flags_n <= r.callable_samples).all())
        self.assertTrue(
            r.sort_values("rank")
            .median_nonref[r["rank"].notna()]
            .is_monotonic_decreasing
        )


class AuditRegression(unittest.TestCase):
    def test_peer_exclusion(self):
        mask = screening.peer_mask(
            np.array([True, True, False, True]), np.array([100, 30, 100, 29]), 0
        )
        np.testing.assert_array_equal(mask, [False, True, False, False])

    def test_denominator(self):
        self.assertEqual(
            counting.primary_depth({(1, d, 5): d + 1 for d in range(6)}, 1), 3
        )

    def test_missing_inputs(self):
        with self.assertRaises(ValueError):
            inputs.check_inputs(inputs.fastq_files()[:-1])

    def test_suppression(self):
        for n in (0, 1, 6, 9, 10):
            frame = pd.DataFrame(
                {"id": [1] * 10, "nonref_fraction": [0.2] * n + [np.nan] * (10 - n)}
            )
            count, value = cohort.tissue_summary(frame, ["id"])
            self.assertEqual(count.iloc[0], n)
            self.assertEqual(pd.isna(value.iloc[0]), n < 10)

    def test_detection_boundaries(self):
        rows = []
        for depth, alt in [(99, 20), (100, 20), (10000, 299), (10000, 300)]:
            rows.append(
                {
                    "depth": depth,
                    "alt_count": alt,
                    "vaf": alt / depth,
                    "bg_n": 20,
                    "bg_rate": 0.001,
                    "rho": 0.0001,
                    "forward_depth": depth // 2,
                    "reverse_depth": depth - depth // 2,
                    "forward": alt // 2,
                    "reverse": alt - alt // 2,
                    "tissue": "tumor",
                    "controls": 29,
                    "controls_ge20pct": 0,
                    "population_af": np.nan,
                    "gnomad_af": np.nan,
                }
            )
        df = pd.DataFrame(rows)
        screening.classify(df, 4)
        self.assertEqual(
            df.classification.tolist(),
            [
                "low_depth",
                "somatic_candidate",
                "below_vaf_threshold",
                "uncertain",  # 3% VAF minus 0.1% background is below the required excess.
            ],
        )

    def test_population(self):
        self.assertEqual(annotations.normalize_alt("-"), "")
        self.assertEqual(annotations.normalize_alt("A"), "A")
        tab = pd.read_table(inputs.root / "results/main_summary/alleles.tsv")
        conflict = tab[(tab.delta == 2) & (tab.population_af > 0.97)]
        self.assertEqual(set(conflict.gene), {"ERBB4", "NPM1"})
        self.assertTrue(conflict.af_conflict.all())
        np.testing.assert_allclose(conflict.combined_af, conflict.ac / conflict.an)

    def test_public_summary(self):
        path = inputs.root / "results/main_summary"
        r = pd.read_table(path / "regions.tsv")
        self.assertEqual(r.ambiguous9.sum(), 360)
        self.assertTrue(r.panel_set.eq("primary").all())
        self.assertTrue(r.length.ge(3).all())
        h = pd.read_table(path / "heat.tsv").merge(r, on=["chrom", "start"])
        for t in ["blood", "tumor"]:
            self.assertTrue(
                h.loc[h[t + "_n"] < 10, [t, t + "50", t + "90"]].isna().all().all()
            )
        self.assertTrue(r.loc[r.q20_n < 10, "q20_median"].isna().all())


class PipelineChecks(unittest.TestCase):
    def test_duplicate_sample_across_tissues(self):
        files = [Path("blood") / f"{i}.fastq" for i in range(29)]
        files.extend(Path("tumor") / f"{i}.fastq" for i in range(28, 66))
        with self.assertRaisesRegex(ValueError, "distinct"):
            inputs.check_inputs(files)

    def test_incomplete_annotation_schema(self):
        from unittest.mock import patch

        with TemporaryDirectory() as tmp, patch.object(annotations, "root", Path(tmp)):
            folder = Path(tmp) / "results/main_summary"
            folder.mkdir(parents=True)
            (folder / "ucsc_panel.tsv").write_text("chrom\nchr1\n")
            with self.assertRaisesRegex(ValueError, "ucsc_panel"):
                annotations.load_annotations()

    def test_failed_export_preserves_previous_report(self):
        from unittest.mock import patch

        from src.main.report import publish

        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "main"
            out.mkdir()
            previous = out / "samples.tsv"
            previous.write_text("previous")

            def fail(*args):
                (args[-1] / "samples.tsv").write_text("partial")
                raise RuntimeError("Excel failed")

            with (
                patch("src.main.report.report", side_effect=fail),
                self.assertRaisesRegex(RuntimeError, "Excel failed"),
            ):
                publish(None, [], [], [], out)
            self.assertEqual(previous.read_text(), "previous")
            self.assertEqual(list(out.parent.iterdir()), [out])


def test_complete_runs_match_all_outputs():
    root = inputs.root / "results"
    catalog = pd.read_table(root / "warmup/homopolymers.tsv")
    assert catalog.length.ge(3).all()
    assert catalog.length.eq(catalog.in_panel_length).all()
    assert not catalog.crosses_edge.any()
    assert catalog.touches_boundary.sum() == 25
    keys = ["chrom", "start", "end"]
    expected = set(catalog.rename(columns={"chromosome": "chrom"})[keys].itertuples(index=False, name=None))
    assert len(expected) == len(catalog) == 1393
    for name in ("main_summary/regions", "alignment/cohort_ranking", "ml/catalog_ml",
                 "ml/panel_predictions", "ml/pilot/predictions", "submission/regions"):
        frame = pd.read_table(root / (name + ".tsv"))
        assert len(frame) == len(expected), name
        assert set(frame[keys].itertuples(index=False, name=None)) == expected, name
    loci = pd.read_table(root / "bio_annotation/loci.tsv")
    assert set(loci.locus_id) == {f"{chrom}:{start + 1}-{end}" for chrom, start, end in expected}
