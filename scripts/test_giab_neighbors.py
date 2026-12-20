import unittest

import numpy as np
import pandas as pd

from giab_neighbors import compare, quality_removed
from giab_neighbor_eval import evaluate


class NeighborTests(unittest.TestCase):
    def test_quality_budget_and_ties(self):
        q = np.array([10, 11, 11, 20])
        loss = np.array([True, False, True, False])
        self.assertEqual(quality_removed(q, loss, 0), 0)
        self.assertEqual(quality_removed(q, loss, 2), 1.5)
        self.assertEqual(quality_removed(q, loss, 4), 2)

    def test_primary_excludes_sparse_and_farther_pairs(self):
        x = np.array([-1]*5 + [0]*20)
        y = np.array([-1]*4 + [0]*20 + [-2])
        row = compare(x, y, np.full(25, 20))
        self.assertEqual(row['both'], 4)
        self.assertEqual(row['neighbor_ref'], 20)
        self.assertEqual(row['q_removed'], 0.8)
        row.update(chrom='chr1', start=100, donor='example', truth='reference',
                   strand='+', rank=1, neighbor_length=4)
        frame = pd.DataFrame([row, row | {'rank': 2}, row | {'n': 24}, row | {'truth': 'het'}])
        summary, loci = evaluate(frame)
        self.assertEqual(loci.iloc[0].n, 25)
        self.assertAlmostEqual(loci.iloc[0].neighbor_pct, 100/21)
        self.assertAlmostEqual(loci.iloc[0].quality_pct, 20)
        self.assertEqual(summary.query("subset=='all_pairs'").iloc[0].n, 50)

    def test_zero_events(self):
        row = compare(np.zeros(25), np.zeros(25), np.ones(25))
        self.assertEqual((row['both'], row['q_removed'], row['flagged']), (0, 0, 0))
