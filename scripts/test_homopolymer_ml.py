"""Tests for design fidelity, grouped fitting, metrics and inference."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import joblib
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from homopolymer_features import (
    GEOMETRY, LENGTH, baseline_prediction, read_design, training_features,
    validate_windows, verify_frozen_baseline,
)
from homopolymer_metrics import scores, top_weights
from homopolymer_ml import DESIGN, FOLDS, score_rows
from homopolymer_models import (
    BASELINE, Candidate, best, fit, fit_outer_fold, inner_scores, inner_splits, predict,
)


class HomopolymerMLTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.frame = training_features(DESIGN, FOLDS)
        cls.limit = threadpool_limits(limits=1)
        cls.addClassCleanup(cls.limit.restore_original_limits)

    def test_inventory_and_frozen_baseline(self):
        self.assertEqual((len(self.frame), self.frame.amplicon.nunique()), (421, 190))
        self.assertAlmostEqual(verify_frozen_baseline(self.frame), 1.6313, places=4)

    def test_malformed_design(self):
        raw = pd.read_csv(DESIGN, sep="\t").head(2)
        variants = [
            raw.assign(left_flank="ACG"),
            raw.assign(base="N"),
            raw.assign(end=raw.end + 1),
            raw.assign(dist_to_edge=-1),
            pd.concat([raw, raw.iloc[[0]]], ignore_index=True),
            raw.drop(columns="right_flank"),
        ]
        with TemporaryDirectory() as folder:
            path = Path(folder) / "malformed.tsv"
            for index, variant in enumerate(variants):
                with self.subTest(index=index):
                    variant.to_csv(path, sep="\t", index=False)
                    with self.assertRaises(ValueError):
                        read_design(path)

    def test_window_conflict(self):
        rows = pd.DataFrame({
            "chrom": ["chr1", "chr1"], "start": [20, 42], "end": [24, 46],
            "amplicon": ["group1", "group2"], "fold": [0, 1],
        })
        with self.assertRaisesRegex(ValueError, "group1 .*group2"):
            validate_windows(rows)
        validate_windows(rows.assign(amplicon="group1"))

    def test_leaked_feature_rejected(self):
        for leak in ("gene", "chrom", "start", "depth", "qc", "tumor", "blood", "strand_bias"):
            with self.subTest(leak=leak), self.assertRaisesRegex(ValueError, "Forbidden"):
                fit(self.frame, Candidate("ridge", "direct", "length", 1), columns=LENGTH + (leak,))

    def test_medians_and_nearest_training_length(self):
        training = pd.DataFrame({"ref_length": [4, 4, 6], "tumor": [.1, .3, .8]})
        model = fit(training, BASELINE)
        self.assertEqual(model["medians"], {4: .2, 6: .8})
        values, fallback = baseline_prediction([2, 4, 5, 6, 7], model["medians"])
        np.testing.assert_allclose(values, [.2, .2, .2, .8, .8])
        np.testing.assert_array_equal(fallback, [True, False, True, False, True])
        residual = fit(training, Candidate("ridge", "residual", "length", 1))
        np.testing.assert_allclose(predict(residual, pd.DataFrame({"ref_length": [4, 5, 6]}))[0],
                                   [.2, .2, .8])

    def test_target_changes_do_not_change_outer_training(self):
        fold = self.frame.fold.eq(0)
        altered = self.frame.assign(tumor=self.frame.tumor.where(~fold, 1 - self.frame.tumor))
        with patch("homopolymer_models.FOREST_TREES", 3), patch("homopolymer_models.BOOSTING_STAGES", 3):
            original, model, provenance = fit_outer_fold(
                self.frame.loc[~fold], self.frame.loc[fold, list(GEOMETRY)],
            )
            modified, altered_model, altered_provenance = fit_outer_fold(
                altered.loc[~fold], altered.loc[fold, list(GEOMETRY)],
            )
        self.assertEqual(provenance, altered_provenance)
        self.assertEqual(model["medians"], altered_model["medians"])
        for strategy in original:
            for left, right in zip(original[strategy], modified[strategy], strict=True):
                np.testing.assert_array_equal(left, right)
        test_groups = set(self.frame.loc[fold, "amplicon"])
        train_groups = set(provenance["outer_training_amplicons"])
        inner_groups = provenance["inner_validation_amplicons"]
        self.assertTrue(test_groups.isdisjoint(train_groups))
        self.assertEqual(sum(map(len, inner_groups)), len(train_groups))
        self.assertEqual(set().union(*map(set, inner_groups)), train_groups)

    def test_ties_and_constant_ranks(self):
        weights = top_weights(np.array([2, 2, 1, 1, 1, 0]), 4)
        np.testing.assert_allclose(weights, [1, 1, 2/3, 2/3, 2/3, 0])
        frame = pd.DataFrame({
            "amplicon": ["a"] * 30, "actual": np.arange(30),
            "estimate": [0] * 8 + [1] * 22,
        })
        result = scores(frame, "actual", "estimate")
        permuted = scores(frame.sample(frac=1, random_state=2026), "actual", "estimate")
        self.assertAlmostEqual(result["recall_at_20"], permuted["recall_at_20"])
        self.assertAlmostEqual(result["recall_at_20"], 20 / 22)
        self.assertTrue(np.isnan(scores(frame.assign(estimate=1), "actual", "estimate")["spearman"]))
        self.assertTrue(np.isnan(scores(frame.head(19), "actual", "estimate")["recall_at_20"]))

    def test_synthetic_controls_preserve_baseline_tie(self):
        training = self.frame.loc[self.frame.ref_length.le(6)].copy()
        for target in (np.zeros(len(training)), training.ref_length / 10):
            training["tumor"] = target
            ridge = Candidate("ridge", "residual", "sequence", 1)
            candidates = [ridge, BASELINE]
            values = inner_scores(training, inner_splits(training), candidates)
            self.assertEqual(values[BASELINE], 0)
            self.assertEqual(best(values, candidates), BASELINE)

    def test_unlabeled_scoring_and_reload(self):
        model = fit(self.frame, Candidate("ridge", "direct", "sequence", 1))
        model.update(schema_version=1, support=dict.fromkeys(self.frame.ref_length.unique()))
        design = read_design(DESIGN)
        self.assertNotIn("tumor", design)
        before = score_rows(model, design)
        with TemporaryDirectory() as folder:
            path = Path(folder) / "test.joblib"
            joblib.dump(model, path)
            after = score_rows(joblib.load(path), design)
        np.testing.assert_allclose(before.prediction, after.prediction, atol=1e-12, rtol=0)
        self.assertTrue(before.loc[design.crosses_edge, "support_status"].eq("crosses_amplicon_edge").all())
        unsupported = before.loc[before.support_status.eq("unsupported_length")]
        self.assertEqual(set(zip(unsupported.base, unsupported.ref_length)), {("A", 14), ("T", 13)})
        self.assertTrue(before.loc[before.support_status.ne("supported"), "prediction"].isna().all())
        self.assertTrue(before.loc[before.support_status.eq("supported"), "prediction"].between(0, 1).all())


if __name__ == "__main__":
    unittest.main()
