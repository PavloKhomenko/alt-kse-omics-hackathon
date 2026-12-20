import tempfile
import unittest
from pathlib import Path

import pysam

from prjeb_counts import RET, Site, count_run, coverage_rows, pilot_gate


class PanelCountsTests(unittest.TestCase):
    def test_indexed_bam_counts_and_ret_span(self):
        chrom, start, end = RET
        ret = Site(chrom, start, end, "RET", "G", "ACA", "TAT")
        absent = Site(chrom, end + 100, end + 104, "RET", "G", "ACA", "TAT")
        reference = "ACA" + "GGGG" + "TAT" + "A" * 75
        header = pysam.AlignmentHeader.from_references([chrom], [50_000_000])

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "run.bam"
            with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
                for i, (sequence, cigar, flag, mapq, quality) in enumerate([
                    (reference, "85M", 0, 60, 30),
                    (reference[:3] + reference[4:], "3M1D81M", 16, 60, 30),
                    (reference[:10], "10M", 16, 60, 30),
                    (reference, "85M", 0, 60, 10),
                    (reference, "85M", 256, 60, 30),
                    (reference, "85M", 0, 19, 30),
                    (reference[:1] + "T" + reference[2:], "85M", 0, 60, 30),
                ]):
                    read = pysam.AlignedSegment(header)
                    read.query_name = f"read-{i}"
                    read.query_sequence = sequence
                    read.query_qualities = [quality] * len(sequence)
                    read.reference_id = 0
                    read.reference_start = start - 3
                    read.flag = flag
                    read.mapping_quality = mapq
                    read.cigarstring = cigar
                    bam.write(read)
            pysam.index(str(path))
            counts, ret_span = count_run((path, [ret, absent], True))

        self.assertEqual(counts, [(2, 2, 0, 1, 1), (0, 0, 0, 0, 0)])
        self.assertEqual(ret_span, [1, 1])

    def test_pilot_gate_thresholds_and_site_summary(self):
        sites = [Site("chr1", i, i + 4, "A", "G", "ACA", "TAT") for i in range(10)]
        hits = {site.key for site in sites[:9]}
        runs = [{"run_accession": f"run{i}", "sample_accession": f"sample{i}"} for i in range(8)]
        zeros = (0, 0, 0, 0, 0)
        enough = (25, 25, 0, 0, 0)
        weak = (30, 24, 0, 0, 0)
        good_sites = [enough] * 5 + [weak] * 4 + [zeros]
        insufficient_sites = [enough] * 4 + [weak] * 5 + [zeros]
        counts = [(good_sites, [0, 0])] * 3 + [(insufficient_sites, [25, 25])] * 3
        counts += [(insufficient_sites, [25, 24])] * 2

        gate = pilot_gate(runs, sites, hits, counts)
        self.assertFalse(gate["expand"])
        self.assertEqual(gate["site_gate_samples"], 3)
        self.assertEqual(gate["ret_gate_samples"], 3)
        coverage = list(coverage_rows(sites, hits, counts))
        self.assertEqual(coverage[4][4:], (225, 195, 8, 3, 1))
        self.assertEqual(coverage[-1][4:], (0, 0, 0, 0, 0))

        self.assertTrue(pilot_gate(runs, sites, hits, [(good_sites, [0, 0])] + counts[1:4]
                                    + [(good_sites, [0, 0])] + counts[5:])["expand"])
        self.assertTrue(pilot_gate(runs, sites, hits, [(insufficient_sites, [25, 25])]
                                    + counts[1:])["expand"])
