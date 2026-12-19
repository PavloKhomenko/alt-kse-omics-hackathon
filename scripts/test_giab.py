import unittest

import pandas as pd

import giab_eval as g


class Freeze(unittest.TestCase):
    def test_groups(self):
        base = g.folds(g.inventory())
        self.assertEqual((len(base), base.amplicon.nunique()), (421, 190))
        self.assertEqual(base.groupby("amplicon").fold.nunique().max(), 1)
        pred = base[g.KEY].assign(prediction=.1, model="control", features="sequence_only")
        pred["train_amplicons"] = pred.fold.map({
            f: ",".join(sorted(set(base.loc[base.fold != f, "amplicon"]))) for f in range(5)
        })
        g.validate_predictions(base, pred)
        for bad in (pred.assign(train_amplicons=""), pred.assign(fold=0),
                    pd.concat([pred.iloc[:-1], pred.iloc[[0]]])):
            with self.assertRaises(ValueError):
                g.validate_predictions(base, bad)

    def test_missing_length(self):
        sites = g.inventory().query("status == 'usable'").drop_duplicates("amplicon").head(5).copy()
        sites["ref_length"] = [8, 4, 4, 5, 5]
        sites["tumor"] = [.9, .1, .1, .2, .2]
        row = g.folds(sites).query("ref_length == 8").iloc[0]
        self.assertTrue(row.extrapolated)
        self.assertEqual(row.baseline, .2)

from tempfile import TemporaryDirectory
from pathlib import Path
from unittest.mock import patch, MagicMock

import giab_pilot as p


class Pilot(unittest.TestCase):
    def test_reference(self):
        v = MagicMock()
        r = MagicMock(stop=10, ref="A", alts=("AT",), filter={"PASS": True})
        v.fetch.return_value = [r]
        r.samples = {"HG002": {"GT": (0, 1)}}
        self.assertEqual(p.benchmark_status(v, "chr2", 10, 19), "variant")
        v.fetch.assert_called_with("2", 9, 19)
        r.stop, r.ref, r.alts = 12, "AAA", ("A",)
        self.assertEqual(p.benchmark_status(v, "chr2", 10, 19), "variant")
        r.samples["HG002"]["GT"] = (None, None)
        self.assertEqual(p.benchmark_status(v, "chr2", 10, 19), "ambiguous")
        with self.assertRaises(ValueError):
            p.benchmark_status(None, "chr2", 10, 19)

    def test_transport(self):
        with TemporaryDirectory() as folder, patch("giab_pilot.urllib.request.urlopen") as call:
            t = p.Transfer(Path(folder), limit=4)
            response = call.return_value.__enter__.return_value
            response.headers = {"Content-Length": "4", "Content-Range": f"bytes 0-3/{p.SIZE}", "ETag": "A"}
            response.status = 200
            with self.assertRaisesRegex(ValueError, "range"):
                t.get("bam", 0, 4)
            response.read.assert_not_called()
            response.status = 206
            t.meta["bam_identity"] = "B"
            with self.assertRaisesRegex(ValueError, "changed"):
                t.get("bam", 0, 4)
            with self.assertRaisesRegex(ValueError, "budget"):
                t.get("bam", 0, 5)
            t.meta["bam_identity"] = "A"
            response.read.return_value = b"abcd"
            path = t.get("bam", 0, 4)
            self.assertEqual(t.get("bam", 0, 4), path)
            path.write_bytes(b"bad")
            with self.assertRaisesRegex(ValueError, "cached"):
                t.get("bam", 0, 4)
            with self.assertRaises(TimeoutError):
                p.Transfer(Path(folder), seconds=0).get("run.bai")


    def test_measurements(self):
        self.assertEqual([p.depth_reason(*x) for x in [(75, 25), (76, 24), (74, 25)]],
                         ["eligible", "low_strand", "low_depth"])
        row = MagicMock(start=20, end=24, base="T", ref_length=4, chrom="chr1")
        fa = MagicMock()
        fa.fetch.return_value = "TTTT"
        f = MagicMock(reference_start=0, reference_end=40, is_reverse=False)
        r = MagicMock(reference_start=0, reference_end=40, is_reverse=True)
        with patch("giab_pilot.classify", side_effect=[("counted", 4)]*100 + [("flank", None)]):
            measured = p.measure(row, [f]*75 + [r]*26, fa)
        self.assertEqual(measured["external"], 0)
        self.assertEqual(measured["flank"], 1)
        self.assertIsNone(p.measure(row, [], fa)["external"])



class Evaluation(unittest.TestCase):
    def test_null_ties_and_missing(self):
        # Constant context-free prediction has no rank information.
        df = pd.DataFrame(dict(tumor=[.1, .2, .3], blood=[.2, None, .2],
                               external=[.1, .2, .3], baseline=[.2]*3))
        result = g.scores(df, True)
        self.assertTrue(pd.isna(result.iloc[0].spearman))
        self.assertAlmostEqual(result.iloc[0].mae_pp, 20/3)
        self.assertEqual(result.n.tolist(), [3, 3, 3, 3, 2])
        self.assertEqual(g.scores(df, False).target.tolist(), ["tumor"])
        df["baseline"] = [.1, .1, .3]
        self.assertAlmostEqual(g.metrics(df, "tumor", "baseline")["spearman"], 3**.5/2)

    def test_length_only(self):
        sites = g.inventory().query("status == 'usable'").drop_duplicates("amplicon").head(20).copy()
        sites["ref_length"] = [4, 5]*10
        sites["tumor"] = sites.ref_length / 100
        base = g.folds(sites)
        self.assertEqual(g.metrics(base, "tumor", "baseline")["mae_pp"], 0)
        base["prediction"] = base.baseline + .01
        base["external"] = base.tumor
        result = g.scores(base, True)
        for r in result.query("source == 'prediction'").itertuples():
            self.assertAlmostEqual(r.ci_low_pp, 1)
            self.assertAlmostEqual(r.ci_high_pp, 1)
