import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

from panel_read_data import observations, FIELDS
from panel_read_ml import FULL, folds, fit
from panel_region import oriented
from panel_anomaly import background, features, split
from panel_review import prioritize


class PanelMLTests(unittest.TestCase):
    def test_direction_and_target_leakage(self):
        r = SimpleNamespace(reference_start=1, reference_end=100, mapping_quality=40,
                            is_reverse=True, cigartuples=[(0, 99)])
        def row(x):
            values = next(observations((30, 34, 'G'), (55, 60), [r], [0], [x], [-1], [25]))
            return dict(zip(FIELDS, values, strict=True))
        a, b = row(-1), row(0)
        self.assertEqual([a[c] for c in FULL], [b[c] for c in FULL])
        self.assertNotEqual(a['loss'], b['loss'])
        self.assertEqual((a['offset'], a['read_base'], a['previous_loss']), (66, 1, True))

    def test_whole_chromosomes(self):
        d = pd.DataFrame({'chrom': list(range(1, 11))*2, 'variant': [0]*10+[1]*10})
        seen = []
        for train, test in folds(d, d):
            self.assertTrue(set(d.loc[train,'chrom']).isdisjoint(d.loc[test,'chrom']))
            self.assertFalse(d.loc[train, 'variant'].any())
            seen.extend(test)
        self.assertEqual(sorted(seen), list(d.index))
        with self.assertRaises(ValueError):
            fit(d, FULL)

    def test_orientation(self):
        seq = 'AC'*38+'TTTT'+'CCCC'+'AT'*40
        other = seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
        self.assertEqual(oriented(seq), oriented(other))
        self.assertEqual(oriented(seq)['before_size'], 4)

    def test_control_denominator_and_training_self_exclusion(self):
        d = pd.DataFrame([dict(chrom='chr1', start=10, length=3, dp=100,
                               af=.4, af_f=.3, af_r=.5)])
        ref = background(d, pd.concat([d]*11))
        self.assertAlmostEqual(features(d, ref).total.iat[0], .4/11)
        self.assertEqual(features(d, ref, training=True).total.iat[0], 0)
        x = split(pd.Series(['IonXpress_025-B351_26','IonXpress_026-B351_27']))
        self.assertEqual(x.nunique(), 1)

    def test_read_risk_neutral_if_unsupported(self):
        d = pd.DataFrame(dict(group=['tumor']*3, balanced_rank=[1]*3, z_rank=[1]*3,
                              lof_rank=[2]*3, local_if_rank=[3]*3, ref_length=[4]*3,
                              length=[3, 3, 5], shared_loss=[5, np.nan, 5], alt=[10]*3,
                              support_risk=[.4]*3, risk=[.2]*3))
        a = prioritize(d)
        self.assertAlmostEqual(a.read_adjustment.iat[0], .1)
        self.assertTrue(a.read_adjustment.iloc[1:].isna().all())
        self.assertEqual(a.review_rank.tolist(), [3, 1, 1])
