import unittest

import numpy as np
import pandas as pd

from two_cohort_rules import allele_grid, cohort_verdict, robust_z, selfcheck
from validate_cohorts import compare


class CohortTests(unittest.TestCase):
    def test_rules(self):
        selfcheck()
        for t, b in [(np.nan, .02), (.02, np.nan), (np.nan, .001)]:
            self.assertEqual(cohort_verdict(t, b, 0), 'insufficient_coverage')
        self.assertEqual(cohort_verdict(.02, 0, 0), 'machine_tumor_run')

    def test_observed_zero_and_missing_coverage(self):
        counts = pd.DataFrame(dict(sample=['a', 'a', 'b', 'b'], group=['tumor']*2 + ['blood']*2,
                                   strand=['+', '-', '+', '-'], n=[50]*4, length=[3, 4, 4, 4],
                                   chrom='c', start=1, end=5))
        depth = pd.DataFrame(dict(sample=['a', 'b', 'c'], group=['tumor', 'blood', 'blood'],
                                  chrom='c', start=1, end=5, dp=[100, 100, 99], dp_f=50, dp_r=[50, 50, 49]))
        grid = allele_grid(counts, depth, shared_lengths=True)
        self.assertEqual(grid[grid.length == 3].set_index('sample').af.to_dict(), {'a': .5, 'b': 0})

    def test_peer_median_and_mad(self):
        g = pd.DataFrame(dict(group=['tumor']*3 + ['blood'], sample=list('abcd'),
                              chrom='c', start=1, end=5, length=3, af=[0., .02, .4, .9]))
        r = robust_z(g)
        self.assertAlmostEqual(r.cohort_median[2], .01)
        self.assertAlmostEqual(r.robust_sd[2], 1.4826 * .01)
        self.assertTrue(np.isnan(r.z[3]))
        with self.assertRaises(ValueError):
            robust_z(pd.concat([g, g]))

    def test_match_exact_length_and_keep_missing_calls(self):
        primary = pd.DataFrame(dict(group='tumor', sample='a', chrom='c', start=1, end=5,
                                    gene='X', length=[3, 5], label=['uncertain', 'somatic_candidate']))
        screen = primary.iloc[:1].assign(label='somatic_candidate', confidence='low', reasons='')
        joined = compare(screen, primary).set_index('length')
        self.assertEqual(joined.loc[3, 'label_primary'], 'uncertain')
        self.assertEqual(joined.loc[5, 'label_screen'], 'not_flagged')
