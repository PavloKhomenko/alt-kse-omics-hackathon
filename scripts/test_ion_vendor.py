import unittest

import pandas as pd

import ion_vendor as vendor


class VendorScoreTest(unittest.TestCase):
    def test_parse_uses_first_two_counts_and_ignores_later_columns(self):
        groups = vendor.parse_motifs(["# header", "", ".TACC..C2TGT...\t34\t60\t163\t36.58\t0.23346"])
        self.assertAlmostEqual(vendor.score(groups, "TACCGGCCTGT", 6), 34 / 94)
        self.assertEqual(vendor.score(groups, "TACCGGCCCTGT", 6), 0.0)

    def test_overlapping_patterns_keep_min_per_key_then_max_between_keys(self):
        groups = vendor.parse_motifs(["G.G4T\t9\t1", "GCG4T\t2\t8", "CG4\t4\t6"])
        self.assertAlmostEqual(vendor.score(groups, "GCGGGGT", 3), .4)
        self.assertAlmostEqual(vendor.score(groups, "GTGGGGT", 3), .9)

    def test_hash_separator_can_collide_across_flank_splits(self):
        groups = vendor.parse_motifs(["AG4T\t2\t8", "G4AT\t9\t1"])
        self.assertAlmostEqual(vendor.score(groups, "CGGGGAT", 1), .2)
        self.assertAlmostEqual(vendor.score(groups, "AGGGGT", 1), .2)

    def test_zero_denominator_suppresses_same_concrete_key(self):
        groups = vendor.parse_motifs(["CG4T\t10\t0", "CG4T\t0\t0"])
        self.assertEqual(vendor.score(groups, "CGGGGT", 1), 0.0)

    def test_edges_and_strands(self):
        groups = vendor.parse_motifs(["....G4.T...\t4\t1"])
        self.assertAlmostEqual(vendor.score(groups, "GGGGAT", 0), .8)
        self.assertAlmostEqual(vendor.score(groups, "GGGGAT", 3), .8)
        self.assertEqual(vendor.score(groups, "GGGGA", 0), 0.0)
        self.assertEqual(vendor.score(groups, "GGGGAT", -1), 0.0)
        self.assertEqual(vendor.score(groups, "GGGGAT", 6), 0.0)
        forward, reverse = vendor.score_strands(groups, "AT", "C", 4, "")
        self.assertEqual(forward, 0.0)
        self.assertAlmostEqual(reverse, .8)

    def test_counts_are_unsigned_shorts_and_long_runs_are_ignored(self):
        groups = vendor.parse_motifs(["G20\t65537\t3", "G21\t4\t1"])
        self.assertEqual(vendor.score(groups, "G" * 20, 0), .25)
        self.assertEqual(vendor.score(groups, "G" * 21, 0), 0)

    def test_rejects_ambiguous_context_and_bad_rows(self):
        with self.assertRaisesRegex(ValueError, "reference context"):
            vendor.score({}, "NNN", 1)
        with self.assertRaisesRegex(ValueError, "Malformed motif"):
            vendor.parse_motifs(["CAD4\t1\t1"])

    def test_direction_rules_and_agreement(self):
        frame = pd.DataFrame({"f": [1, 2, 2, 0, 1], "r": [2, 0, 2, 0, 0],
                              "af_f_median": [0., 1., 1., 1., float("nan")],
                              "af_r_median": [1., 0., 0., 0., 0.]})
        exclusive = vendor.direction(frame, "f", "r", "one_strand_hit")
        highest = vendor.direction(frame, "f", "r", "higher")
        self.assertEqual(vendor.agreement(frame, exclusive).tolist(),
                         ["ambiguous", "agree", "ambiguous", "ambiguous", "missing"])
        self.assertEqual(vendor.agreement(frame, highest).tolist(),
                         ["agree", "agree", "ambiguous", "ambiguous", "missing"])
