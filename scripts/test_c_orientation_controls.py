import unittest

import numpy as np
import pandas as pd

from c_orientation_controls import aggregate, analyze, bootstrap, decision, run_effects, stats


def example():
    return pd.DataFrame([
        dict(chrom="chr1", start=i*10, end=i*10+4, window=i, base=base, donor="test",
             run=run, genotype="reference", qc="eligible", dp_f=50, dp_r=50,
             alt_f=10, alt_r=10, del_f=5 if base in "CT" else 0,
             del_r=5 if base in "AG" else 0, ins_f=5 if base in "AG" else 0,
             ins_r=5 if base in "CT" else 0, offset_f=50 if base in "CT" else 70,
             offset_r=70 if base in "CT" else 50)
        for run in range(4) for i, base in enumerate("CGAT")])


class ControlTests(unittest.TestCase):
    def test_inversion(self):
        r = run_effects(example())
        self.assertTrue((r.del_pp == 10).all())
        self.assertTrue((r.ins_pp == -10).all())
        self.assertTrue((r.offset == -20).all())

    def test_depth_requires_every_run(self):
        rows = example()
        rows.loc[0, ["dp_f", "dp_r"]] = [40, 100]
        rows.loc[1, "qc"] = "low_depth"
        x = aggregate(run_effects(rows)).set_index("base")
        self.assertNotIn("G", x.index)
        self.assertFalse(x.loc["C", "deep"])
        self.assertFalse(x.loc["C", "balanced"])

    def test_empty_and_ties(self):
        result = stats(pd.Series([-3., 0., 9.]))
        self.assertEqual(result["ties"], 1)
        self.assertTrue(np.isnan(result["fraction"]))
        self.assertEqual(decision([1, result["fraction"]]), "inconclusive")
        self.assertEqual(decision([.8, .5]), "mixed")

    def test_resample_windows(self):
        x = pd.DataFrame(dict(window=[1, 1, 2], del_pp=[10, 10, -10]))
        a = bootstrap(x, [1, 2])
        self.assertEqual(a, bootstrap(x, [1, 2]))
        self.assertEqual((a["lower"], a["upper"]), (0., 1.))

    def test_omissions(self):
        result = analyze(example())
        omissions = result["omissions"]
        self.assertEqual(len(omissions), 8)
        self.assertTrue(omissions.fraction.eq(1).all())
        self.assertEqual(result["decision"].verdict.item(), "advance")

    def test_invalid_counts(self):
        x = example()
        x.loc[0, "ins_f"] = 6
        with self.assertRaises(ValueError):
            run_effects(x)
