import unittest

import pandas as pd

from aligner_summary import LOCUS, summarize


def run_rows(rows):
    data = pd.DataFrame(rows, columns=["sample", "strand", "original", "bwa", "n"])
    data = data.assign(group="tumor", chrom="chr1", start=10, end=14, mini=data.original)
    return summarize(data, data[LOCUS].drop_duplicates())


class AlignerSummaryTest(unittest.TestCase):
    def test_selection_and_reclassification(self):
        sites, counts = run_rows([
            ("a", "+", "4", "4", 25), ("a", "-", "3", "4", 5),
            ("a", "-", "0", "0", 20), ("a", "-", "3", "clipped", 25),
            ("a", "-", "flank", "4", 25), ("a", "-", "impure", "flank", 12),
        ])
        self.assertEqual(len(sites), 3)
        row = sites.iloc[0]
        self.assertEqual(row.own_left_pp, 60)
        self.assertEqual(row.own_right_pp, 0)
        self.assertEqual(row.common_shift_pp, -20)
        self.assertEqual(sites.iloc[2].common_shift_pp, 0)
        self.assertTrue(row.common_review)
        self.assertEqual(row.common_sample_large, 1)
        self.assertFalse(row.common_flip)
        rev = counts.iloc[1]
        self.assertEqual((rev.total, rev.lost, rev.gained, rev.neither), (87, 25, 25, 12))
        self.assertEqual((rev.changed_length, rev.changed_del1, rev.lost_del1), (5, 5, 25))

    def test_only_own_supported(self):
        sites, _ = run_rows([("a", "+", "3", "3", 25), ("a", "-", "4", "4", 24),
                             ("a", "-", "4", "flank", 1), ("a", "-", "clip", "4", 1),
                             ("b", "+", "4", "4", 80), ("b", "-", "3", "clip", 80)])
        row = sites.iloc[0]
        self.assertEqual((row.own_samples, row.own_left_pp, row.own_right_pp), (1, -100, -100))
        self.assertEqual(row.common_samples, 0)
        self.assertTrue(pd.isna(row.common_left_pp))

    def test_missing_strand(self):
        sites, counts = run_rows([("a", "-", "3", "3", 100)])
        self.assertTrue(sites.own_left_pp.isna().all())
        self.assertTrue(sites.own_review.isna().all())
        self.assertEqual(counts.iloc[0].total, 0)
        self.assertEqual(sites.own_samples.sum(), 0)

    def test_paired_shift_precedes_median(self):
        sites, _ = run_rows([
            ("a", "+", 4, 4, 1000), ("a", "-", 3, 4, 1000),
            ("b", "+", 4, 4, 100), ("b", "-", 4, 3, 30), ("b", "-", 4, 4, 70),
            ("c", "+", 4, 4, 100), ("c", "-", 3, 3, 50),
            ("c", "-", 4, 3, 30), ("c", "-", 4, 4, 20),
        ])
        row = sites.iloc[0]
        self.assertEqual((row.common_samples, row.common_left_pp, row.common_right_pp), (3, 50, 30))
        self.assertAlmostEqual(row.common_shift_pp, 30)
