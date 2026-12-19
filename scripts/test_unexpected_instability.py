import unittest

import numpy as np
import pandas as pd

import unexpected_instability as u


class RankingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.frame = u.training_features(u.RESULTS / "warmup_homopolymers.tsv",
                                        u.RESULTS / "giab/folds.tsv")

    def test_no_leakage(self):
        frame = self.frame.query("ref_length == 4")
        train, test = frame[frame.fold != 2], frame[frame.fold == 2]
        a = u.evaluate_fold(train, test, None)
        b = u.evaluate_fold(train, test.assign(tumor=0.), None)
        self.assertTrue(a.positive.any())
        self.assertFalse(b.positive.any())
        pd.testing.assert_frame_equal(a.loc[:, "constant":], b.loc[:, "constant":])
        with self.assertRaises(ValueError):
            u.evaluate_fold(train, train.head(1), None)

    def test_expected_hits(self):
        df = self.frame.query("ref_length == 4").copy()
        df["positive"] = df.tumor.ge(.10)
        self.assertEqual(df.positive.sum(), 6)
        self.assertEqual(df.loc[df.positive, "amplicon"].nunique(), 5)
        self.assertAlmostEqual(u.summarize(df, np.zeros(len(df)))["hits20"], 20 * 6/295)
        self.assertAlmostEqual(u.summarize(df, df.base.eq("G").astype(int))["hits20"], 20 * 6/59)

    def test_reference_is_fold_local(self):
        for fold, test in self.frame.groupby("fold"):
            train = self.frame[self.frame.fold != fold]
            _, excess, _ = u.labels(train, test, .08)
            np.testing.assert_allclose(excess, test.tumor-test.baseline, atol=1e-10)
