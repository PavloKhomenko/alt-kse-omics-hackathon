import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

import recurrence as r


class WorkflowTests(unittest.TestCase):
    def test_identifiable_outcomes(self):
        x = pd.DataFrame([[1,1,1,np.nan], [0,0,1,np.nan], [1,1,0,np.nan], [1,1,1,0]])
        out = r.labels(x)
        self.assertEqual(out["complete"].notna().sum(), 1)
        np.testing.assert_allclose(out["identified"], [1,0,np.nan,1], equal_nan=True)
        self.assertEqual(out["ambiguous_low"].tolist(), [1,0,0,1])
        self.assertEqual(out["ambiguous_high"].tolist(), [1,0,1,1])

    def test_rule_requires_all_omissions(self):
        index = ["complete","identified"] + ["omit_"+run for run in r.RUNS]
        table = pd.DataFrame({"wins":10, "delta":.01}, index=index)
        self.assertTrue(r.eligible_for_transfer_study(table))
        self.assertFalse(r.eligible_for_transfer_study(table.assign(wins=9)))
        table.loc[index[-1],"delta"] = 0
        self.assertFalse(r.eligible_for_transfer_study(table))

    def test_changed_source_blocks_before_transfer(self):
        with TemporaryDirectory(dir=r.ROOT) as tmp, patch.object(r, "INPUT", Path(tmp)):
            for name in ["runs", "recurrence", "cohort"]:
                (Path(tmp) / (name+".tsv")).write_text("original")
            frozen = json.loads(json.dumps(r.provenance()))
            (Path(tmp) / "runs.tsv").write_text("altered")
            with self.assertRaisesRegex(ValueError, "inputs"):
                r.verify(frozen)

    def test_archived_controls_and_transfer_budget(self):
        alt = r.load_alt()
        predicted = alt[r.KEY].assign(**{name: .5 for name in r.MODELS})
        data, metrics = r.compare_alt(predicted)
        for name in metrics.index:
            self.assertAlmostEqual(data[name+"_weight"].sum(), 20)
        self.assertEqual(metrics.loc["M1","hits20"], 3)
        self.assertAlmostEqual(metrics.loc["G","hits20"], 120/59)
        self.assertAlmostEqual(metrics.loc["combined","hits20"], 120/295)
        self.assertEqual(len(data.loc[data.positive]), 6)
