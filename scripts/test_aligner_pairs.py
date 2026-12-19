import unittest

import pandas as pd
import pysam

from aligner_pairs import ARCHIVE, ARMS, SITE, evaluate, reconcile, windows


class AlignmentTest(unittest.TestCase):
    target = ("w0", 8, 12, "G", "TAC", "ACT")

    def read(self, flag=0, mapq=60):
        header = pysam.AlignmentHeader.from_references(["w0", "w1"], [100, 100])
        read = pysam.AlignedSegment(header)
        read.flag = flag
        read.reference_id = 0
        read.reference_start = 0
        read.query_sequence = "ATCAATACGGGACTATCGT"
        read.mapping_quality = mapq
        read.cigarstring = "8M1D11M"
        return read

    def test_left_and_right_gap_placement(self):
        read = self.read()
        self.assertEqual(evaluate(read, self.target, "+"), "3")
        read.cigarstring = "11M1D8M"
        self.assertEqual(evaluate(read, self.target, "+"), "3")

    def test_reverse_switch_and_window(self):
        read = self.read(16)
        self.assertEqual(evaluate(read, self.target, "-"), "3")
        self.assertEqual(evaluate(read, self.target, "+"), "switched")
        read.reference_id = 1
        self.assertEqual(evaluate(read, self.target, "-"), "other_window")

    def test_mapq_and_unmapped(self):
        self.assertEqual(evaluate(self.read(4, 0), self.target, "+"), "unmapped")
        self.assertEqual(evaluate(self.read(0, 19), self.target, "+"), "low_mapq")
        self.assertEqual(evaluate(self.read(0, 20), self.target, "+"), "3")

    def test_archive_including_zero_coverage_cells(self):
        data = pd.read_csv(ARCHIVE, sep="\t", dtype={k: str for k in ARMS})
        sites = data[SITE].drop_duplicates()
        self.assertEqual(len(sites), 59)
        self.assertEqual(data.n.sum(), 5357869)
        reconcile(data, sites)

    def test_window_merge(self):
        sites = [("a", 50, 54), ("b", 50, 54), ("a", 30, 34), ("a", 3000, 3004)]
        self.assertEqual(windows(sites), [["a", 0, 1054], ["a", 2000, 4004], ["b", 0, 1054]])
