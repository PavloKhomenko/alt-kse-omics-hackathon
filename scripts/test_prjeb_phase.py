import tempfile
import unittest
from collections import Counter
from pathlib import Path

import pysam

from prjeb_phase import collect_reads, exploratory_markers, marker_row


class PrjebPhaseTests(unittest.TestCase):
    def test_shared_read_counts_keep_orientation_and_deletion(self):
        repeat = (10, 14)
        marker = 20
        ref = "ACGTACGTAC" + "GGGG" + "TACGTAGTACGT"
        header = pysam.AlignmentHeader.from_references(["chrT"], [len(ref)])

        def read(name, reverse, deleted, marker_base, quality=40, mapq=60, end=None):
            seq = ref[:marker] + marker_base + ref[marker + 1:]
            end = len(seq) if end is None else end
            seq = seq[:end]
            if deleted:
                seq = seq[:10] + seq[11:]
            out = pysam.AlignedSegment(header)
            out.query_name = name
            out.flag = 16 if reverse else 0
            out.reference_id = 0
            out.reference_start = 0
            out.mapping_quality = mapq
            out.cigarstring = f"10M1D{end - 11}M" if deleted else f"{end}M"
            out.query_sequence = seq
            quals = [40] * len(seq)
            if end > marker:
                quals[marker - int(deleted)] = quality
            out.query_qualities = quals
            return out

        reads = [
            read("forward_ref", False, False, "G"),
            read("reverse_alt_del", True, True, "T"),
            read("low_snp_bq", False, False, "T", quality=19),
            read("low_mapq", True, False, "G", mapq=19),
            read("repeat_only", False, False, "G", end=19),
        ]
        with tempfile.TemporaryDirectory() as directory:
            path = str(Path(directory) / "synthetic.bam")
            with pysam.AlignmentFile(path, "wb", header=header) as fixture:
                for record in reads:
                    fixture.write(record)
            pysam.index(path)
            with pysam.AlignmentFile(path, "rb", require_index=True) as bam:
                depths, counts = collect_reads(bam, ("chrT", *repeat), "G", ref[7:10], ref[14:17], 0, len(ref))
        self.assertEqual(depths, {"forward": 3, "reverse": 1})
        self.assertEqual(counts[marker], {("forward", "G", False): 1, ("reverse", "T", True): 1})
        self.assertFalse(set(range(7, 17)) & counts.keys())

    def test_haplotype_depth_and_missingness_are_distinct_from_zero(self):
        shared = Counter({
            ("forward", "G", False): 15,
            ("forward", "T", False): 15,
            ("reverse", "G", False): 18,
            ("reverse", "G", True): 2,
            ("reverse", "T", False): 14,
            ("reverse", "T", True): 6,
        })
        both = marker_row(shared, "G", "T")
        self.assertEqual(both["forward_alt_minus_ref_pp"], 0)
        self.assertEqual(both["reverse_alt_minus_ref_pp"], 20)
        self.assertEqual(both["both_strands_available"], 1)

        shared["forward", "T", False] = 9
        thin = marker_row(shared, "G", "T")
        self.assertEqual(thin["forward_status"], "low_allele_strand_depth")
        self.assertIsNone(thin["forward_alt_minus_ref_pp"])
        self.assertEqual(thin["reverse_alt_minus_ref_pp"], 20)
        self.assertEqual(thin["both_strands_available"], 0)

        shared["reverse", "A", False] = 6
        self.assertIn("other_base_support", marker_row(shared, "G", "T")["reverse_status"])
        empty = marker_row(Counter(), "G", "T")
        self.assertEqual(empty["reverse_status"], "no_shared_reads")
        self.assertIsNone(empty["reverse_alt_minus_ref_pp"])

    def test_exploratory_context_filter_uses_both_alleles(self):
        observations = Counter({(strand, allele, False): 20
                                for strand in ("forward", "reverse") for allele in "GT"})
        context = "ACGTACTACCGTAGTACGATC"
        pos = 10
        self.assertEqual(context[pos], "G")
        self.assertTrue(list(exploratory_markers({pos: observations}, context, 0)))
        alt_run = context[:pos + 1] + "TTT" + context[pos + 4:]
        self.assertEqual(list(exploratory_markers({pos: observations}, alt_run, 0)), [])
