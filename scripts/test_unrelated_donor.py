import json

import unittest

from unrelated_donor import OUT, qualify


def make_run(number, **overrides):
    return {
        "id": f"RUN{number}",
        "instrument_run": f"INSTRUMENT{number}",
        "md5": f"md5-{number}",
        "bytes": 1000,
        "donor": "HG001",
        "platform": "Ion Torrent Proton",
        "capture": "AmpliSeq Exome",
        "reference": "GRCh37",
        "protocol_group": "protocol-A",
        "protocol_distance": 0,
        "library": "AmpliSeq",
        "study": "study",
        "chemistry": "Hi-Q",
        "available": True,
        "indexed": True,
        **overrides,
    }


def inventory(records):
    return {"donor": "HG001", "benchmark": "GRCh37 benchmark", "records": records}


class QualificationTests(unittest.TestCase):
    def test_incompatible_or_duplicate_fourth_run_withholds_verdict(self):
        cases = [
            {"instrument_run": "INSTRUMENT1"},
            {"duplicate_of": "RUN1"},
            {"md5": "md5-1"},
            {"donor": "HG999"},
            {"capture": "SureSelect Exome"},
            {"instrument_run": None},
            {"chemistry": None},
            {"reference": None},
            {"available": False},
            {"protocol_group": "protocol-B"},
        ]
        for overrides in cases:
            with self.subTest(overrides=overrides):
                runs = [make_run(i) for i in range(1, 4)] + [make_run(4, **overrides)]
                result = qualify(inventory(runs))
                self.assertEqual(result["status"], "no_qualified_quartet")
                self.assertEqual(result["locked_runs"], [])
                self.assertIsNone(result["replication_verdict"])

    def test_prefer_protocol_then_index_then_id_without_verdict(self):
        runs = [make_run(i) for i in range(1, 6)] + [
            make_run(f"B{i}", protocol_group="protocol-B", protocol_distance=1) for i in range(1, 5)
        ]
        runs[0]["indexed"] = False
        result = qualify(inventory(list(reversed(runs))))
        self.assertEqual(result["locked_runs"], ["RUN2", "RUN3", "RUN4", "RUN5"])
        self.assertEqual(result["status"], "eligible_for_measurement")
        self.assertIsNone(result["replication_verdict"])

    def test_without_donor_benchmark_no_quartet(self):
        candidate_inventory = inventory([make_run(i) for i in range(1, 5)])
        del candidate_inventory["benchmark"]
        self.assertEqual(qualify(candidate_inventory)["locked_runs"], [])

    def test_checked_inventory_does_not_offer_recurrence_verdict(self):
        observed = json.loads((OUT / "inventory.json").read_text())
        result = qualify(observed)
        self.assertEqual(result["status"], "no_qualified_quartet")
        self.assertEqual(result["eligible_distinct_runs_by_protocol"], {"giab_psp4": 1})
        self.assertIsNone(result["replication_verdict"])
        self.assertIsNone(result["matched_coverage"])
