import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

import hg002_repeats as h
import ion_motifs as m


class Motifs(unittest.TestCase):
    def read(self, text, checksum=None):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "patterns.txt"
            path.write_text(text)
            return m.patterns(path, checksum or h.pilot.digest(path))

    def test_anchor_and_reverse(self):
        group = self.read("# header\n.GC4.T\n.GC4.T\n.GC14.T\n")
        left, right = "A"*8+"AC", "C"+"A"*9
        self.assertEqual(m.matches(group, left, "G", right), (0, 1))
        self.assertEqual(m.matches(self.read("C14\n"), left, "G", right), (0, 0))
        self.assertEqual(m.matches(self.read("C4\nG4\n"), left, "G", right), (1, 1))

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError, "Malformed"):
            self.read("G4?\n")
        with self.assertRaisesRegex(ValueError, "Changed"):
            self.read("G4", "bad")
        with self.assertRaisesRegex(ValueError, "context"):
            m.matches({}, "A", "G", "C"*10)

    def test_ties_and_order(self):
        d = pd.DataFrame(dict(score=[2]*18+[1]*5+[0]*2, positive=[True]+[False]*17+[True]*7))
        for frame in [d, d.sample(frac=1, random_state=4)]:
            weights = m.top_weights(frame.score.to_numpy(), 20)
            np.testing.assert_allclose(weights[frame.score.eq(1)], .4)
            self.assertAlmostEqual(weights.sum(), 20)
            self.assertAlmostEqual(weights @ frame.positive.to_numpy(), 3)

    def test_held_out(self):
        frame = pd.DataFrame(dict(fold=[0,0,1,1], amplicon=list("abcd"),
                                  tumor=[.2,0,.2,0], af_f_median=[1]*4))
        def check(train, test, y, positive, columns, include):
            self.assertTrue(set(train.index).isdisjoint(test.index))
            self.assertEqual(columns, m.SEQUENCE + ("forward","reverse"))
            np.testing.assert_array_equal(y, train.tumor.to_numpy())
            yield "forest", np.zeros(len(test))
        with patch.object(m.prior, "estimate", check):
            m.forest(frame, ("forward","reverse"))
            with self.assertRaisesRegex(ValueError, "overlap"):
                m.forest(frame.assign(amplicon="same"))

    def test_strand(self):
        d = pd.DataFrame(dict(forward=[0,1,0,1,0,1], reverse=[1,0,0,1,1,0],
                              af_f_median=[0,0,0,0,.1,np.nan], af_r_median=[.1]*6))
        self.assertEqual(m.strand(d).agreement.tolist(),
                         ["agree","disagree","ambiguous","ambiguous","tie","missing"])

    def test_coverage(self):
        d = pd.DataFrame(dict(dp_f=[25,24,25,0], dp_r=[75,76,74,0], alt_f=[10,10,10,0], alt_r=[0]*4))
        data = h.annotate(d, "test")
        self.assertEqual(data.qc.tolist(), ["eligible","low_strand","low_depth","low_depth"])
        self.assertEqual(data.instability.iloc[0], .1)
        self.assertTrue(data.instability.iloc[1:].isna().all())

    def test_recurrence(self):
        x = pd.DataFrame([[.10]*n+[.099]*(4-n) for n in range(5)]+[[.1]*3+[np.nan]])
        got = m.recurrence(x)
        self.assertEqual(got.iloc[:5].tolist(), list(range(5)))
        self.assertTrue(pd.isna(got.iloc[5]))

    def test_cohort(self):
        c = h.cohort()
        self.assertEqual((len(c), c.duplicated(h.KEY).sum()), (964, 0))
        self.assertEqual(h.annotate(c, "first").instability.ge(.1).sum(), 126)
