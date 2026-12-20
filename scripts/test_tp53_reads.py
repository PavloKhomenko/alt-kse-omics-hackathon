import unittest

import numpy as np
import pysam

from tp53_extract import observe
from tp53_reads import paired, patterns, position

SITES = {k: (p, p+4, 'G', 'ACA', 'CCA') for k, p in zip('ABC', (20, 40, 60))}
SEQ = 'T'*17 + ('ACAGGGGCCA' + 'T'*10)*3


def alignment(cigar='77M', seq=SEQ, reverse=False, pos=0):
    r = pysam.AlignedSegment()
    r.reference_start = pos
    r.query_sequence = seq
    r.query_qualities = [30]*len(seq)
    r.cigarstring = cigar
    r.is_reverse = reverse
    return observe(r, SITES)


def arrays(rows):
    return {k: np.array([r[k] for r in rows]) for k in rows[0]}


class TP53Tests(unittest.TestCase):
    def test_orientation_clips_and_indels(self):
        self.assertEqual(alignment()['dA'], 20)
        self.assertEqual(alignment(reverse=True)['dA'], 53)
        self.assertEqual(alignment('77M3S', SEQ+'TTT', True)['dA'], 56)
        self.assertEqual(alignment('3H77M')['dA'], -1)
        self.assertEqual(alignment('19M1D57M', SEQ[:19]+SEQ[20:])['A'], -1)
        self.assertEqual(alignment('20M1I57M', SEQ[:20]+'G'+SEQ[20:])['A'], 5)
        row = alignment('40M1D36M', SEQ[:40]+SEQ[41:], True)
        self.assertEqual((row['B'], row['dA'], row['boundary']), (3, 52, 77))

    def test_partial(self):
        d = arrays([alignment('50M', SEQ[:50])])
        self.assertEqual(paired(d, 'AB', 'all')[0]['n'], 1)
        self.assertEqual(paired(d, 'AB', 'triple')[0]['n'], 0)
        self.assertEqual(sum(patterns(d).values()), 0)

    def test_distance(self):
        near = alignment('67M', SEQ[10:], pos=10)
        far = alignment('20M1D56M', SEQ[:20]+SEQ[21:])
        self.assertIsNone(position(arrays([near]*50), 'A', False, False)['delta'])
        self.assertEqual(position(arrays([near]*25+[far]*25), 'A', False, False)['delta'], 100)

    def test_independence_and_clustering(self):
        neither = alignment(reverse=True)
        a = alignment('20M1D56M', SEQ[:20]+SEQ[21:], True)
        b = alignment('40M1D36M', SEQ[:40]+SEQ[41:], True)
        both = alignment('20M1D19M1D36M', SEQ[:20]+SEQ[21:40]+SEQ[41:], True)
        for rows, expected, delta in [([neither], 0, None), ([a, b, neither, both], 10, 0),
                                      ([both, neither], 5, 100)]:
            d = arrays(rows*10)
            result, bins = paired(d, 'BA', 'all')
            self.assertEqual(result['strat_expected'], expected)
            self.assertEqual(result['delta'], delta)
            self.assertEqual(result['within'], delta)
            self.assertEqual(patterns(d)['p110'], result['both'])
        split = arrays([neither]*10+[both | {'boundary': 90}]*10)
        row, bins = paired(split, 'BA', 'all')
        self.assertEqual(row['strat_expected'], 10)
        self.assertEqual(row['varying'], 0)
        self.assertIsNone(row['within'])

    def test_other_lengths_and_quality(self):
        r = alignment()
        d = arrays([r, r | {'B': 2}, r | {'A': 5}, r | {'qB': 19}])
        self.assertEqual(paired(d, 'BA', 'all')[0]['other_earlier'], 1)
        for mode in ('q20', 'strict'):
            self.assertEqual(paired(d, 'BA', mode)[0]['n'], 2)
