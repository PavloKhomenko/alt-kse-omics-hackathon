import unittest

import pandas as pd

from ion_mechanisms import comparisons, summarize


def frame(rows):
    data = pd.DataFrame(rows, columns=["sample", "strand", "offset", "length", "n"])
    return data.assign(group="tumor", chrom="chr1", start=10, end=14)


class MechanismsTest(unittest.TestCase):
    def test_no_overlap(self):
        strands, pairs = comparisons(frame([("a", "+", 1, 4, 30), ("a", "-", 20, 3, 30)]))
        self.assertEqual(pairs.reverse_pp.item(), 100)
        self.assertEqual(pairs.equal_offset_n.item(), 0)
        self.assertTrue(pairs.matched_pp.isna().all())
        self.assertTrue(strands.late_pp.isna().all())

    def test_equal_offset_weights_and_position_gap(self):
        data = frame([("a", "+", 1, 4, 100), ("a", "-", 1, 3, 25),
                      ("a", "+", 11, 3, 50), ("a", "-", 11, 5, 100)])
        strands, pairs = comparisons(data)
        self.assertEqual(pairs.equal_offset_n.item(), 75)
        self.assertAlmostEqual(pairs.matched_pp.item(), -100 / 3)
        self.assertEqual(sorted(strands.late_pp), [-100, 100])
        self.assertAlmostEqual(strands.ins1.sum(), 0.8)

    def test_single_direction_is_not_a_zero_effect(self):
        data = frame([("a", "-", 2, 2, 200), ("b", "-", 2, 4, 25),
                      ("b", "+", 2, 3, 24)])
        sites = data[["chrom", "start", "end"]].drop_duplicates().assign(category="case")
        table, _ = summarize(data, sites)
        self.assertEqual(table.samples.sum(), 2)
        self.assertEqual(table.deletion.sum(), 0.5)
        self.assertEqual(table.del1.sum(), 0)
        self.assertTrue(table.reverse_pp.isna().all())
        self.assertEqual(table.paired.sum(), 0)

    def test_sparse_overlap_below_threshold(self):
        _, pairs = comparisons(frame([("a", "+", 5, 4, 24), ("a", "+", 6, 3, 1),
                                      ("a", "-", 5, 3, 30)]))
        self.assertEqual(pairs.equal_offset_n.item(), 24)
        self.assertTrue(pairs.matched_pp.isna().all())
