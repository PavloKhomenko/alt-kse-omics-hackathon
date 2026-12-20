import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import prjeb_input as source
from prjeb_phase import paired_summary


def run_record(i):
    run = f"ERR{i:07d}"
    return dict(run_accession=run, sample_accession=f"SAMEA{i}", instrument_model="Ion Torrent PGM",
                fastq_bytes=3, fastq_md5=f"{i:032x}",
                fastq_ftp=f"ftp.sra.ebi.ac.uk/vol1/fastq/ERR000/001/{run}/{run}.fastq.gz")


class InputTests(unittest.TestCase):
    def test_fixed_pilot_deduplicates_samples_and_files(self):
        records = [run_record(i) for i in reversed(range(11))]
        records[7]["sample_accession"] = records[8]["sample_accession"]
        records[6]["fastq_md5"] = records[8]["fastq_md5"]
        result = list(source.select(records))
        self.assertEqual([i for i, row in enumerate(result) if row["pilot"]], [0, 1, 2, 5, 6, 7, 8, 9])
        self.assertEqual(sum(r["selected"] for r in result), 9)

    def test_verify_checksum_and_size(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "test"
            row = dict(fastq_md5="900150983cd24fb0d6963f7d28e17f72", fastq_bytes=3)
            for content, expected in [(b"abc", True), (b"ab", False), (b"abd", False)]:
                path.write_bytes(content)
                self.assertEqual(source.verified(path, row), expected)

    def test_reject_failed_or_stale_gate(self):
        with TemporaryDirectory() as tmp:
            manifest = Path(tmp) / "manifest.tsv"
            data = list(source.select(run_record(i) for i in range(9)))
            with manifest.open("w") as out:
                writer = csv.DictWriter(out, fieldnames=data[0], delimiter="\t")
                writer.writeheader()
                writer.writerows(data)
            with patch.object(source, "MANIFEST", manifest), patch.object(source, "OUT", Path(tmp)):
                for expand, samples in [(False, data[:8]), (True, data[1:])]:
                    (Path(tmp) / "gate.json").write_text(json.dumps(dict(expand=expand, per_sample=samples)))
                    with self.assertRaises(ValueError):
                        source.selected("full")

    def test_paired_effects_use_common_samples(self):
        row = dict(chrom="chr10", start=43613771, gene="RET", marker_pos1=43613843,
                   ref="G", alt="T", both_strands_available=0, forward_alt_minus_ref_pp=50)
        empty = next(paired_summary([row]))
        self.assertIsNone(empty["forward_median_pp"])
        paired = dict(row, both_strands_available=1, forward_alt_minus_ref_pp=0, reverse_alt_minus_ref_pp=-2)
        result = next(paired_summary([row, paired]))
        self.assertEqual(result["paired_n"], 1)
        self.assertEqual(result["forward_median_pp"], 0)
        self.assertEqual(result["reverse_median_pp"], -2)
