"""Offline tests for complete-case donor transfer and frozen rankings."""

import unittest

import numpy as np
import pandas as pd

from hg002_repeats import COUNTS, KEY, annotate
from hg003_eval import MISSING, RUNS, evaluate_transfer
from recurrence_metrics import STRATEGIES


def fixture():
    scores = pd.DataFrame({
        "chrom": ["chr1"] * 24 + ["chr2", "chr3"],
        "start": np.arange(26) * 10,
        "end": np.arange(26) * 10 + 4,
        "base": "A",
        "complete": [1, 0, 1] + [0] * 23,
        **dict.fromkeys(STRATEGIES, 0.0),
    })
    scores.loc[[0, 1], "combined"] = 1
    runs = scores[KEY].merge(pd.DataFrame({"run": RUNS}), how="cross").assign(
        dp_f=25, dp_r=75, alt_f=0, alt_r=0, genotype="reference",
    )
    positive = runs.start.isin([0, 10]) & runs.run.ne(RUNS[-1])
    runs.loc[positive, "alt_f"] = 10
    return scores, _annotate(runs)


def _annotate(runs):
    runs = runs.copy()
    measured = runs.genotype.eq("reference")
    measurements = annotate(runs.loc[measured, COUNTS], "")
    runs.loc[measured, ["qc", "instability"]] = measurements[["qc", "instability"]]
    return runs


class HG003TransferTests(unittest.TestCase):
    def test_boundaries_complete_cases_and_mismatched_donor_eligibility(self):
        scores, runs = fixture()
        scores.loc[scores.start.eq(10), "complete"] = np.nan
        low_strand = runs.start.eq(20) & runs.run.eq(RUNS[0])
        runs.loc[low_strand, ["dp_f", "dp_r"]] = [24, 76]
        low_depth = runs.start.eq(30) & runs.run.eq(RUNS[0])
        runs.loc[low_depth, ["dp_f", "dp_r"]] = [25, 74]
        excludes = runs.start.eq(40)
        runs.loc[excludes, ["genotype", "qc"]] = "ambiguous_genotype"
        runs.loc[excludes, COUNTS + ["instability"]] = np.nan
        missing = runs.start.eq(0) & runs.run.eq(RUNS[-1])
        result = evaluate_transfer(scores, _annotate(runs.loc[~missing]))

        audit = result["runs"]
        self.assertEqual(len(audit), len(scores) * len(RUNS))
        self.assertEqual(audit.loc[low_strand, "qc"].item(), "low_strand")
        self.assertEqual(audit.loc[low_depth, "qc"].item(), "low_depth")
        self.assertTrue(audit.loc[excludes, "qc"].eq("ambiguous_genotype").all())
        self.assertEqual(audit.loc[missing, "qc"].item(), MISSING)
        self.assertTrue(audit.loc[low_strand | low_depth | excludes | missing, "event"].isna().all())
        self.assertEqual(audit.loc[audit.start.eq(10), "event"].sum(), 3)
        loci = result["loci"].set_index("start")
        self.assertEqual(loci.loc[0, "hg003_high_runs"], 3)
        self.assertTrue(pd.isna(loci.loc[0, "hg003_recurrent"]))
        self.assertEqual(loci.loc[10, "hg003_recurrent"], 1)
        summary = result["summary"].set_index("scenario")
        self.assertEqual(summary.loc["hg003_matched", "positives"], 0)
        self.assertEqual(summary.loc["hg003_eligible", "positives"], 1)
        self.assertEqual(result["paired"].iloc[0].n, 21)

    def test_paired_outcomes_empty_chromosomes_and_ties(self):
        scores, runs = fixture()
        runs = runs.loc[~runs.start.eq(250)]
        tables = evaluate_transfer(scores, runs)
        paired = tables["paired"].iloc[0]
        self.assertEqual(paired[["both_positive", "hg002_only", "hg003_only", "neither_positive"]].tolist(),
                         [1, 1, 1, 22])
        self.assertAlmostEqual(paired.hg003_prevalence, 2 / 25)
        summary = tables["summary"].set_index("scenario").loc["hg003_matched"]
        self.assertEqual(summary.omitted_regions, "chr2,chr3")
        self.assertEqual(summary.paired_regions, 1)
        self.assertEqual(summary.delta, summary.ci_low)
        self.assertEqual(summary.delta, summary.ci_high)
        regions = tables["regions"].query("scenario == 'hg003_matched'").set_index("chrom")
        self.assertEqual(regions.loc["chr2", ["n", "omission_reason"]].tolist(), [1, "no_positives"])
        self.assertEqual(regions.loc["chr3", ["n", "omission_reason"]].tolist(), [0, "no_eligible_loci"])
        metrics = tables["metrics"].query("scenario == 'hg003_matched' and stratum == 'pooled'")
        self.assertAlmostEqual(metrics.set_index("strategy").loc["base_rate", "hits20"], 2 * 20 / 25)
        self.assertEqual(tables["decision"].iloc[0].verdict, "pursue_unrelated_donor")

    def test_missing_expected_run_withholds_decision(self):
        scores, runs = fixture()
        tables = evaluate_transfer(scores, runs.loc[runs.run.ne(RUNS[-1])])
        self.assertEqual(tables["decision"].iloc[0].missing_runs, RUNS[-1])
        self.assertEqual(tables["decision"].iloc[0].verdict, "insufficient_evidence")
        self.assertTrue(tables["loci"].hg003_recurrent.isna().all())
        self.assertTrue(tables["runs"].loc[tables["runs"].run.eq(RUNS[-1]), "qc"].eq(MISSING).all())

    def test_metrics_available_without_improvement(self):
        scores, runs = fixture()
        scores["combined"] = scores["base_rate"]
        tables = evaluate_transfer(scores, runs)
        self.assertEqual(tables["decision"].iloc[0].verdict, "investigate_coverage_and_run_noise")

    def test_rejects_wrong_run_and_inconsistent_qc(self):
        scores, runs = fixture()
        with self.assertRaisesRegex(ValueError, "Unexpected HG003"):
            evaluate_transfer(scores, runs.assign(run=runs.run.replace(RUNS[-1], "SRR1767406")))
        with self.assertRaisesRegex(ValueError, "disagrees"):
            evaluate_transfer(scores, runs.assign(qc="low_depth"))


if __name__ == "__main__":
    unittest.main()
