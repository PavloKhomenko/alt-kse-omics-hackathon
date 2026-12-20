import unittest

import pandas as pd

from summarize_four_mer_phasing import ret_summary, screen


class FourMerPhasingTests(unittest.TestCase):
    def test_missing_genotype_and_absent_deletion(self):
        counts = pd.DataFrame([
            ("a", "+", 4, 100), ("a", "-", 3, 5), ("a", "-", 4, 95),
            ("b", "-", 4, 10), ("c", "-", 3, 10),
        ], columns=["sample", "strand", "length", "n"]).assign(
            group="tumor", chrom="chr10", start=43613771, end=43613775)
        result = ret_summary(counts, {"a": "G/G", "b": "G/G"}).set_index("genotype")
        self.assertEqual(result.loc["unknown", "samples"], 1)
        self.assertEqual(result.loc["G/G", "forward_n"], 1)
        self.assertEqual(result.loc["G/G", "forward_pct"], 0)
        self.assertEqual(result.loc["G/G", "reverse_pct"], 2.5)

    def test_multiple_snps_and_untestable_rows(self):
        hits = pd.DataFrame([dict(chrom="chr1", start=1, end=5, gene="X")])
        ev = pd.DataFrame([
            ("a", -1, "not_associated"), ("a", -1, "haplotype_one_strand"),
            ("b", -1, "untestable"), ("c", 1, "haplotype_specific"),
        ], columns=["sample", "delta", "status"]).assign(
            chrom="chr1", start=1, end=5, group="tumor", hap_strands_checked=2)
        out = screen(hits, ev).set_index("group")
        self.assertEqual(out.loc["tumor", ["observed", "testable", "one_strand", "specific"]].tolist(),
                         [2, 1, 1, 0])
        self.assertEqual(out.loc["blood", "observed"], 0)
