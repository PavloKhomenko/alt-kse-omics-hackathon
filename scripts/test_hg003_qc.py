from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pandas as pd
import pysam

from hg003_qc import BED_NAME, screen


class BenchmarkScreen(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.bed = self.folder / BED_NAME
        self.bed.write_text("1\t90\t110\n")
        self.scores = pd.DataFrame({"chrom": ["chr1"], "start": [100], "end": [104], "score": [.5]})

    def vcf(self, *records, donor="HG003", chrom1_length=249250621):
        path = self.folder / "benchmark.vcf"
        with path.open("w") as out:
            out.write(
                "##fileformat=VCFv4.2\n"
                f"##contig=<ID=1,length={chrom1_length}>\n"
                "##contig=<ID=2,length=243199373>\n"
                '##FILTER=<ID=LowQual,Description="Low quality">\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{donor}\n"
            )
            for pos, ref, alt, filt, gt in records:
                out.write(f"1\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t.\tGT\t{gt}\n")
        return pysam.tabix_index(str(path), preset="vcf", force=True)

    def test_wrong_donor_or_reference(self):
        with self.assertRaisesRegex(ValueError, "only the HG003 sample"):
            screen(self.scores, self.bed, self.vcf(donor="HG002"))
        with self.assertRaisesRegex(ValueError, "reference length for chr1"):
            screen(self.scores, self.bed, self.vcf(chrom1_length=248956422))
        wrong_bed = self.bed.with_name(BED_NAME.replace("HG003", "HG002"))
        wrong_bed.write_bytes(self.bed.read_bytes())
        with self.assertRaisesRegex(ValueError, "HG003 GRCh37 v4.2.1 confidence BED"):
            screen(self.scores, wrong_bed, self.vcf())

    def test_reference_requires_entire_repeat_and_flanks(self):
        self.bed.write_text("1\t103\t107\nchr1\t97\t103\n1\t119\t130\n1\t132\t147\n")
        scores = pd.DataFrame({
            "chrom": ["chr1", "chr1", "chr2", "chr1", "chr1"],
            "start": [100, 100, 100, 123, 2], "end": [104, 105, 104, 140, 6],
            "score": [.5, .7, .9, .6, .2],
        }, index=[9, 6, 9, 2, 7])
        result = screen(scores, self.bed, self.vcf())
        self.assertEqual(result.genotype.tolist(), ["reference"] + ["outside_benchmark"] * 4)
        pd.testing.assert_frame_equal(result.drop(columns="genotype"), scores)

    def test_variant_and_ambiguous_records(self):
        for record, expected in [
            ((100, "A", "T", "PASS", "0/1"), "variant"),
            ((96, "AAA", "A", "PASS", "1|1"), "variant"),
            ((97, "A", "AT", "PASS", "0/1"), "variant"),
            ((97, "A", "T", "PASS", "0/1"), "reference"),
            ((97, "A", "T,AT", "PASS", "0/1"), "reference"),
            ((108, "A", "T", "PASS", "0/1"), "reference"),
            ((100, "A", "T", "PASS", "0|0"), "reference"),
            ((100, "A", "T", "PASS", "./."), "ambiguous"),
            ((100, "A", "T", "PASS", "0/."), "ambiguous"),
            ((100, "A", "T", "PASS", "0"), "ambiguous"),
            ((100, "A", "T", "LowQual", "0/0"), "ambiguous"),
            ((100, "A", "T", ".", "0/1"), "ambiguous"),
        ]:
            with self.subTest(record=record):
                result = screen(self.scores, self.bed, self.vcf(record))
                self.assertEqual(result.genotype.tolist(), [expected])

    def test_full_context_sensitivity(self):
        self.bed.write_text("1\t80\t120\n")
        path = self.vcf((95, "C", "G", "PASS", "0/1"))
        self.assertEqual(screen(self.scores, self.bed, path).genotype.item(), "reference")
        self.assertEqual(screen(self.scores, self.bed, path, flank=10).genotype.item(), "variant")
