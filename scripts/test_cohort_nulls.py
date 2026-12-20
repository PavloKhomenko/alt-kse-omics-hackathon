import unittest

import numpy as np
import pandas as pd

from cohort_nulls import screen, simulate


class CohortNullTests(unittest.TestCase):
    def test_uniform_background_and_read_floor(self):
        counts = np.zeros((3, 38), dtype=int)
        counts[0] = 12
        counts[1, :2] = 10
        counts[2, 0] = 9
        self.assertEqual(screen(counts, 100, "tumor"), (2, 1))

    def test_replay_and_denominators(self):
        data = simulate(reps=5)
        pd.testing.assert_frame_equal(data, simulate(reps=5))
        self.assertEqual(len(data), 16)
        self.assertTrue((data.tests == data.samples * data.cohorts).all())
        self.assertTrue((data.false_flags >= data.cohorts_flagged).all())
        self.assertTrue(data.cohort_flag_rate.between(0, 1).all())
        self.assertTrue(data.flag_rate.between(0, 1).all())
