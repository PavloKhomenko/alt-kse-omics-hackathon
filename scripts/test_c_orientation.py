import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pandas as pd

from c_orientation import calculate, decision, match, summarize
from c_orientation_counts import count


def panel():
    return pd.DataFrame([
        dict(donor=donor, run=str(run), chrom="chr1", start=start, end=start+4, base=base,
             genotype="reference", qc="eligible", dp_f=50, dp_r=50, alt_f=10, alt_r=10,
             del_f=5 if base == "C" else 0, del_r=5 if base == "G" else 0)
        for donor in ("HG002", "HG003") for start, base in [(1, "C"), (10, "G")]
        for run in range(4)])


class OrientationTests(unittest.TestCase):
    def test_orientation_and_exact_threshold(self):
        runs, loci = calculate(panel())
        self.assertEqual(set(runs.raw_pp), {-10., 10.})
        self.assertEqual(set(loci.c_pp), {10.})
        stats = summarize(loci, ["donor"])
        self.assertEqual(decision(stats), "consistent")
        self.assertEqual(stats.loc[stats.cutoff == 15, "selected"].sum(), 0)

    def test_incomplete_and_missing_stratum(self):
        rows = panel()
        rows.loc[0, "dp_f"] = 24
        rows.loc[0, "dp_r"] = 80
        rows.loc[4, "genotype"] = "variant"
        _, loci = calculate(rows)
        self.assertEqual(loci.c_pp.isna().sum(), 2)
        stats = summarize(loci, ["donor"])
        self.assertTrue(stats.loc[stats.selected == 0, "fraction_c"].isna().all())
        self.assertEqual(decision(stats), "inconclusive")

    def test_median_before_threshold_and_ties(self):
        rows = panel()
        rows.loc[:1, ["del_f", "del_r"]] = [0, 5]
        _, loci = calculate(rows)
        self.assertEqual(loci.iloc[0].c_pp, 0)
        self.assertEqual(match(loci).iloc[0].sign_relation, 'tie')
        sub = summarize(loci, ["donor"])
        self.assertEqual(sub.loc[(sub.reference == "C") & (sub.cutoff == 0), "ties"].sum(), 1)

    def test_matched_selection(self):
        _, loci = calculate(panel())
        loci.loc[loci.donor == "HG003", "c_pp"] = [-10, -4]
        self.assertEqual(set(match(loci).outcome), {"opposite_strong", "below_HG003"})
        self.assertEqual(decision(summarize(loci, ["donor"])), "inconclusive")
        loci.loc[loci.donor == "HG003", "c_pp"] = [-10, 12]
        self.assertEqual(decision(summarize(loci, ["donor"])), "mixed")
        loci.loc[loci.donor == "HG003", "c_pp"] = float("nan")
        self.assertEqual(set(match(loci).outcome), {"incomplete_HG003"})

    def test_other_lengths_do_not_contribute(self):
        site = SimpleNamespace(chrom="chr1", start=10, end=14, base="C")
        reads = [SimpleNamespace(reference_start=0, reference_end=20, is_reverse=i == 0)
                 for i in range(6)]
        fa = Mock()
        fa.fetch.side_effect = ["AAA", "TTT", "CCCC"]
        calls = [("counted", n) for n in (3, 4, 2, 5, 0)] + [("impure", None)]
        with patch("giab_pilot.classify", side_effect=calls):
            self.assertEqual(count(site, reads, fa),
                             dict(dp_f=4, dp_r=1, alt_f=3, alt_r=1, del_f=0, del_r=1))

    def test_duplicate_and_impossible_count(self):
        rows = panel()
        with self.assertRaises(ValueError):
            calculate(pd.concat([rows, rows.iloc[:1]]))
        rows.loc[0, "del_f"] = 11
        with self.assertRaises(ValueError):
            calculate(rows)
