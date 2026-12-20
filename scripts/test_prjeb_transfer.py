"""Regression tests for the PRJEB20222 transfer summaries."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from prjeb_transfer import read_counts, summarize


SITE = {"gene": "RET", "base": "G"}


class TransferTest(unittest.TestCase):
    def test_directional_median_uses_paired_samples_and_exact_cutoff(self):
        key = ("chr10", 1, 5)
        sites = {key: SITE}
        hits = {key: {"blood": "25", "tumor": "17"}}
        eligible = [(50, 50, 5, 10, 15)] * 9 + [(10000, 10000, 9000, 0, 9000)]
        unbalanced = (24, 500, 24, 0, 24)
        tables = summarize(11, {key: eligible + [unbalanced]}, sites, hits, {})
        row = tables["directional"][0]
        self.assertEqual(row["eligible"], 10)
        self.assertEqual(row["median_delta_pp"], 10)
        self.assertEqual(row["status"], "replicated")

        tables = summarize(9, {key: eligible[:9]}, sites, hits, {})
        self.assertEqual(tables["directional"][0]["status"], "insufficient_samples")
        self.assertIsNone(tables["ranking"][0]["hits_at_20"])

    def test_frozen_ranking_weights_boundary_ties_and_filters_coverage(self):
        keys = [("chr10", i, i + 4) for i in range(22)]
        sites = dict.fromkeys(keys, SITE)
        frozen = {
            key: {"base_rate": "1", "combined": str(-i)} for i, key in enumerate(keys)
        }
        counts = {key: [(50, 50, 0, 0, 0)] * 10 for key in keys}
        counts[keys[20]] = [(50, 50, 0, 0, 10)] * 10
        counts[keys[21]] = [(50, 49, 0, 0, 99)] * 10
        tables = summarize(10, counts, sites, {}, frozen)
        combined, base_rate = tables["ranking"]
        self.assertEqual(combined["eligible_loci"], 21)
        self.assertEqual(combined["positives"], 1)
        self.assertEqual(combined["hits_at_20"], 0)
        self.assertAlmostEqual(base_rate["hits_at_20"], 20 / 21)
        self.assertIsNone(tables["ranking_loci"][-1]["positive"])

    def test_zeroes_are_required_and_duplicate_cells_are_rejected(self):
        first, second = ("chr10", 1, 5), ("chr10", 10, 14)
        sites = dict.fromkeys([first, second], SITE)
        header = "run_accession\tchrom\tstart\tend\tdp_f\tdp_r\tdel_f\tdel_r\tnonref\n"
        one = "ERR1\tchr10\t1\t5\t0\t0\t0\t0\t0\n"
        two = "ERR1\tchr10\t10\t14\t0\t0\t0\t0\t0\n"
        with TemporaryDirectory() as directory:
            path = Path(directory) / "counts.tsv"
            path.write_text(header + one + two)
            total, counts = read_counts(path, sites)
            self.assertEqual(total, 1)
            self.assertEqual(counts[second], [(0, 0, 0, 0, 0)])
            path.write_text(header + one)
            with self.assertRaisesRegex(ValueError, "complete run"):
                read_counts(path, sites)
            path.write_text(header + one + one)
            with self.assertRaisesRegex(ValueError, "duplicate run/locus"):
                read_counts(path, sites)


if __name__ == "__main__":
    unittest.main()
