import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import hg003 as h
from hg003_qc import GRCH37_LENGTHS


class AcquisitionTests(unittest.TestCase):
    def test_frozen_prediction_integrity(self):
        cohort = h.frozen_scores()
        self.assertEqual((len(cohort), cohort.complete.count()), (964, 902))
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / 'freeze.json').write_bytes((h.FROZEN / 'freeze.json').read_bytes())
            (folder / 'hg_scores.tsv').write_text("changed")
            with self.assertRaisesRegex(ValueError, 'hash changed'):
                h.frozen_scores(folder)

    def test_run_identity(self):
        info = dict(SQ=[dict(SN=c,LN=n) for c,n in GRCH37_LENGTHS.items()],
                    PG=[dict(PN="BaseCaller",VN="4.2-14/88431")],
                    RG=[dict(PL="IONTORRENT",SM="none",ID="T4RAH.IonXpress_022")])
        h.check_header("SRR1767411", info)
        with self.assertRaisesRegex(ValueError, "protocol"):
            h.check_header("SRR1767414", info)
        info["RG"][0]["SM"] = "HG002"
        with self.assertRaisesRegex(ValueError, "protocol"):
            h.check_header("SRR1767411", info)

    def test_missing_cache_offline(self):
        with TemporaryDirectory() as tmp, patch.object(h, "CACHE", Path(tmp)), \
                patch("urllib.request.urlopen") as network:
            with self.assertRaises(FileNotFoundError):
                h.main("replay")
            network.assert_not_called()
            result = json.loads((Path(tmp) / "failure.json").read_text())
            self.assertEqual(result["verdict"], "insufficient_evidence")

    def test_partial_cache_offline(self):
        with TemporaryDirectory() as tmp, patch("urllib.request.urlopen") as network:
            transfer = h.pilot.Transfer(Path(tmp), limit=0)
            with self.assertRaisesRegex(FileNotFoundError, "Missing cached range"):
                h.block(transfer, 0, 2097152)
            network.assert_not_called()
