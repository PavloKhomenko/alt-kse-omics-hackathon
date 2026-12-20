"""Tests for recurrent-locus ranking metrics."""

import unittest

import numpy as np
import pandas as pd

from recurrence_metrics import STRATEGIES, evaluate


class RecurrenceMetricsTests(unittest.TestCase):
    def test_paired_macro_ap_and_empty_base_strata(self):
        frame = pd.DataFrame({
            "chrom": ["chr1"] * 2 + ["chr2"] * 4 + ["chr3"],
            "base": ["A"] * 6 + ["C"],
            "positive": [1, 0, 1, 0, 0, 0, 0],
            "constant": 0.5,
            "base_rate": [0, 0, 1, 0, 0, 0, 0],
            "motif": 0,
            "sequence": 0,
            "combined": [1, 0, 0, 1, 1, 1, 0],
        })
        summary, regional, metrics = evaluate(frame)

        np.testing.assert_allclose(regional["delta"], [0.5, -0.75, np.nan])
        self.assertAlmostEqual(summary["delta"], -0.125)
        self.assertAlmostEqual(summary["combined_vs_sequence"], 0.25)
        self.assertEqual(summary["regions"], 3)
        self.assertEqual(summary["paired_regions"], 2)
        self.assertEqual(summary["omitted_regions"], ["chr3"])
        self.assertEqual(summary["wins"], 1)
        self.assertEqual((summary["ci_low"], summary["ci_high"]), (-0.75, 0.5))
        self.assertAlmostEqual(summary["prevalence"], 2 / 7)

        constant = metrics.loc[metrics["strategy"].eq("constant")].set_index("level")
        self.assertAlmostEqual(constant.loc["all", "ap"], 2 / 7)
        self.assertAlmostEqual(constant.loc["A", "ap"], 2 / 6)
        self.assertEqual(constant.loc["C", "n"], 1)
        self.assertEqual(constant.loc["C", "positives"], 0)
        self.assertTrue(np.isnan(constant.loc["C", "ap"]))
        self.assertEqual(constant.loc["G", "n"], 0)
        self.assertTrue(np.isnan(constant.loc["G", "prevalence"]))
        self.assertTrue(np.isnan(constant.loc["G", "ap"]))
        self.assertTrue(np.isnan(constant.loc["all", "hits20"]))

    def test_pooled_top20_fractional_ties(self):
        frame = pd.DataFrame({
            "chrom": ["chr1"] * 12 + ["chr2"] * 13,
            "base": ["A"] * 25,
            "positive": [1, 0] * 2 + [0] * 15 + [1, 1, 0, 0, 0, 0],
            **dict.fromkeys(STRATEGIES, 0),
        })
        frame["motif"] = [2] * 19 + [1] * 4 + [0] * 2
        _, _, metrics = evaluate(frame)
        pooled = metrics.loc[metrics["stratum"].eq("pooled")].set_index("strategy")
        self.assertAlmostEqual(pooled.loc["constant", "hits20"], 4 * (20 / 25))
        self.assertAlmostEqual(pooled.loc["motif", "hits20"], 2 + 2 * (1 / 4))
        self.assertTrue(metrics.loc[metrics["stratum"].eq("base"), "hits20"].isna().all())

    def test_no_eligible_regions(self):
        frame = pd.DataFrame({
            "chrom": ["chr1"] * 20,
            "base": ["A"] * 20,
            "positive": [0] * 20,
            **dict.fromkeys(STRATEGIES, 0),
        })
        for subset in (frame, frame.iloc[:0]):
            with self.subTest(n=len(subset)):
                summary, regional, metrics = evaluate(subset)
                self.assertEqual(summary["paired_regions"], 0)
                self.assertEqual(summary["wins"], 0)
                self.assertTrue(np.isnan(summary["delta"]))
                self.assertTrue(np.isnan(summary["ci_low"]))
                self.assertTrue(np.isnan(summary["ci_high"]))
                self.assertTrue(regional["delta"].isna().all())
                self.assertTrue(metrics["ap"].isna().all())
        self.assertTrue(evaluate(frame)[2].query("stratum == 'pooled'")["hits20"].eq(0).all())


if __name__ == "__main__":
    unittest.main()
