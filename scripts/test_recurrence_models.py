"""Tests for design-only scores and chromosome isolation."""

import unittest

import numpy as np
import pandas as pd

from recurrence_models import STRATEGIES, fit_models, held_out, predict_models


class RecurrenceModelTests(unittest.TestCase):
    def setUp(self):
        starts = np.arange(6) * 100
        self.data = pd.DataFrame({
            "chrom": ["chr1", "chr2", "chr3", "chr1", "chr2", "chr3"],
            "start": starts,
            "end": starts + 4,
            "ref_length": 4,
            "base": ["G", "A", "T", "C", "C", "A"],
            "left_adjacent": ["A", "G", "C", "G", "T", "T"],
            "right_adjacent": ["C", "T", "G", "A", "G", "T"],
            "flank_gc": np.linspace(0.2, 0.8, 6),
            "flank_entropy": np.linspace(1.0, 2.0, 6),
            "same_base_density": np.linspace(0.0, 0.5, 6),
            "longest_neighbor_run": [2, 4, 3, 2, 1, 4],
            "forward": [0, 2, 0, 1, 0, 0],
            "reverse": [1, 1, 2, 0, 0, 0],
        }, index=[9, 6, 0, 1, 12, 5])
        self.target = pd.Series([1.0, 0.0, np.nan, 0.0, 1.0, 1.0], index=self.data.index)

    def test_base_fallback_motif_and_predictions_at_missing_loci(self):
        scores = held_out(self.data, self.target)
        self.assertEqual(tuple(scores), STRATEGIES)
        pd.testing.assert_index_equal(scores.index, self.data.index)
        self.assertTrue(scores.notna().all().all())
        self.assertEqual(scores.loc[9, "base_rate"], 2 / 3)
        self.assertEqual(scores.loc[1, "base_rate"], 1.0)
        self.assertEqual(scores.constant.nunique(), 1)
        np.testing.assert_array_equal(scores.motif, [1, 2, 2, 1, 0, 0])

    def test_held_out_labels_and_outcome_columns_do_not_affect_scores(self):
        test = self.data.chrom.eq("chr1")
        original = held_out(self.data, self.target)
        changed_labels = self.target.mask(test, 1 - self.target)
        changed_data = self.data.assign(outcome=changed_labels, depth=123456)
        altered = held_out(changed_data, changed_labels)
        pd.testing.assert_frame_equal(original.loc[test], altered.loc[test], check_exact=True)

    def test_fit_matches_observed_rows_and_preprocessing_uses_training_chromosomes(self):
        test = self.data.chrom.eq("chr1")
        training = ~test & self.target.notna()
        fitted = fit_models(self.data.loc[~test], self.target.loc[~test])
        observed_fit = fit_models(self.data.loc[training], self.target.loc[training])
        scores = predict_models(fitted, self.data.loc[test])
        pd.testing.assert_frame_equal(scores, predict_models(observed_fit, self.data.loc[test]),
                                      check_exact=True)
        pd.testing.assert_frame_equal(scores, held_out(self.data, self.target).loc[test],
                                      check_dtype=False, check_exact=True)
        preprocess = fitted.combined.named_steps["columntransformer"]
        self.assertEqual(preprocess.named_transformers_["categorical"].categories_[0].tolist(), ["A", "C"])
        self.assertEqual(preprocess.named_transformers_["numeric"].mean_[-2], 2 / 3)

    def test_disordered_labels_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "align"):
            held_out(self.data, self.target.iloc[::-1])


if __name__ == "__main__":
    unittest.main()
