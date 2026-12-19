import gzip
import tempfile
import unittest
from pathlib import Path

import pandas as pd
import pysam

import ion_offsets as offsets


class Offsets(unittest.TestCase):
    left = "GGCTGAATCA"
    right = "TCATGAC"
    start = len(left)
    end = start + 4

    def read(self, length, cigar, reverse=False, mapq=60):
        header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chrT", "LN": 100}]})
        read = pysam.AlignedSegment(header)
        read.query_name = "read"
        read.flag = 16 if reverse else 0
        read.reference_id = 0
        read.reference_start = 0
        read.mapping_quality = mapq
        read.query_sequence = "AAA" + self.left + "G" * length + self.right
        read.cigarstring = cigar
        return read

    def test_offset_is_anchored_before_run_in_each_direction(self):
        for cigar, length in [("3S10M1D10M", 3), ("3S21M", 4), ("3S14M1I7M", 5),
                              ("3S10M4D7M", 0)]:
            with self.subTest(cigar=cigar):
                self.assertEqual(offsets.read_offset(self.read(length, cigar), self.start, self.end), 13)
                reverse = self.read(length, cigar, reverse=True)
                self.assertEqual(offsets.read_offset(reverse, self.start, self.end), 7)

    def test_upstream_hard_clip_contributes_to_original_position(self):
        cigar = "2H3S10M1D10M4H"
        forward = self.read(3, cigar)
        reverse = self.read(3, cigar, reverse=True)
        self.assertEqual(offsets.read_offset(forward, self.start, self.end), 15)
        self.assertEqual(offsets.read_offset(reverse, self.start, self.end), 11)

    def test_extracts_and_reconciles_grouped_counts(self):
        header = {"SQ": [{"SN": "chrT", "LN": 100}],
                  "RG": [{"ID": "rg", "SM": "s", "DS": "tumor"}]}
        site = ("chrT", self.start, self.end)
        targets = [(*site, "G", self.left[-3:], self.right[:3])]
        with tempfile.TemporaryDirectory() as directory:
            bam_path = Path(directory) / "sample.bam"
            with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
                bam.write(self.read(3, "3S10M1D10M"))
                bam.write(self.read(3, "3S10M1D10M"))
                bam.write(self.read(4, "3S21M", reverse=True))
                bam.write(self.read(5, "3S14M1I7M", reverse=True, mapq=19))
            pysam.index(str(bam_path))
            rows = offsets.tally_sample(bam_path, targets)

        self.assertCountEqual(rows, [
            ("s", "tumor", *site, "+", 13, 3, 2),
            ("s", "tumor", *site, "-", 7, 4, 1),
        ])
        counts = pd.DataFrame(rows, columns=offsets.COLUMNS)
        archive = counts.drop(columns="offset")
        offsets.require_parity(counts, archive)
        with self.assertRaises(AssertionError):
            offsets.require_parity(counts, archive.iloc[:1])
        with self.assertRaises(AssertionError):
            offsets.require_parity(counts, archive.assign(n=archive.n + 1))
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            offsets.require_parity(counts, pd.concat([archive, archive]))

    def test_parity_sums_over_offset_bins_and_gzip_is_deterministic(self):
        rows = [
            ("s", "blood", "chrT", 10, 14, "+", 13, 3, 3),
            ("s", "blood", "chrT", 10, 14, "+", 14, 3, 1),
        ]
        counts = pd.DataFrame(rows, columns=offsets.COLUMNS)
        archive = counts.iloc[:1].drop(columns="offset").assign(n=4)
        offsets.require_parity(counts, archive)
        with tempfile.TemporaryDirectory() as directory:
            first = Path(directory) / "first.tsv.gz"
            second = Path(directory) / "second.tsv.gz"
            offsets.write_counts(counts, first)
            offsets.write_counts(counts, second)
            self.assertEqual(first.read_bytes(), second.read_bytes())
            with gzip.open(first, "rt") as stream:
                self.assertEqual(stream.readline().strip().split("\t"), offsets.COLUMNS)


if __name__ == "__main__":
    unittest.main()
