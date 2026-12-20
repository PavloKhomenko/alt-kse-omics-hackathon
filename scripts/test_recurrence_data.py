import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd
from pandas.testing import assert_frame_equal

import recurrence_data as data


class RecurrenceDataTests(unittest.TestCase):
    def test_frozen_hg002(self):
        frame = data.load_hg()
        events = frame[list(data.RUNS)]
        complete = events.notna().all(axis=1)
        self.assertEqual((len(frame), complete.sum()), (964, 902))
        self.assertEqual((complete & events.sum(axis=1).ge(3)).sum(), 111)
        self.assertEqual(frame.loc[complete, "chrom"].nunique(), 19)
        self.assertEqual(events[data.RUNS[0]].sum(), 126)
        self.assertFalse(frame.duplicated(data.SITE).any())
        self.assertEqual(list(frame), data.SITE + list(data.PREDICTORS) + list(data.RUNS))
        self.assertIsInstance(frame.index, pd.RangeIndex)

    def test_alt_design_parity_and_projection(self):
        expected = pd.read_csv(data.MOTIFS / "scores.tsv", sep="\t")
        expected = expected.loc[expected.table.eq("HiQ"), data.SITE + list(data.PREDICTORS)]
        with patch.object(data.pd, "read_csv", wraps=pd.read_csv) as read:
            alt = data.load_alt()
        read.assert_called_once()
        self.assertCountEqual(read.call_args.kwargs["usecols"],
                              data.SITE + data.CONTEXT + list(data.DIRECTIONS) + ["table"])
        assert_frame_equal(alt, expected.reset_index(drop=True), atol=1e-11, rtol=0)
        self.assertEqual(len(alt), 295)
        for outcome_or_coverage in ("tumor", "positive", "dp_f", "instability", data.RUNS[0]):
            with self.subTest(column=outcome_or_coverage):
                with self.assertRaisesRegex(ValueError, "Forbidden recurrence predictors"):
                    data.allowed_predictors(data.PREDICTORS + (outcome_or_coverage,))

    def test_coverage_and_event_boundaries(self):
        rows = pd.DataFrame({
            "chrom": "chr1",
            "start": 10,
            "end": 14,
            "run": data.RUNS,
            "dp_f": [25, 25, 24, 25],
            "dp_r": [75, 76, 76, 74],
            "alt_f": [10, 10, 10, 10],
            "alt_r": 0,
            "qc": ["eligible", "eligible", "low_strand", "low_depth"],
            "instability": [.1, 10 / 101, None, None],
        })
        cohort = rows.loc[[0], data.SITE + data.COUNTS]
        events = data._events(rows, cohort).iloc[0]
        self.assertEqual(events.iloc[:2].tolist(), [1, 0])
        self.assertTrue(events.iloc[2:].isna().all())

    def test_invalid_grid_and_context(self):
        paths = {name: data.MOTIFS / f"{name}.tsv" for name in ("runs", "recurrence", "cohort")}
        runs = pd.read_csv(paths["runs"], sep="\t")
        recurrence = pd.read_csv(paths["recurrence"], sep="\t")
        conflict = recurrence.copy()
        proton_row = conflict.index[conflict.table.eq("ProtonI")][0]
        flank = conflict.loc[proton_row, "left_flank"]
        conflict.loc[proton_row, "left_flank"] = ("A" if flank[0] != "A" else "C") + flank[1:]
        cases = [
            ("runs", pd.concat([runs, runs.iloc[:1]]), "Duplicate HG002 run"),
            ("runs", runs.iloc[1:], "HG002 run grid: missing"),
            ("runs", runs.assign(run=runs.run.replace({data.RUNS[-1]: "unrecognized"})),
             "four HG002 run identifiers"),
            ("recurrence", conflict, "Conflicting HG002 recurrence contexts"),
        ]
        for name, frame, diagnostic in cases:
            with self.subTest(diagnostic=diagnostic), tempfile.TemporaryDirectory() as work:
                directory = Path(work)
                for source, path in paths.items():
                    target = directory / path.name
                    if source == name:
                        frame.to_csv(target, index=False, sep="\t")
                    else:
                        target.symlink_to(path)
                with self.assertRaisesRegex(ValueError, diagnostic):
                    data.load_hg(directory)
